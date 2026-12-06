#!/usr/bin/env python3
"""
Gradient precision check: whole-model central finite difference + first-order
Taylor remainder, vs the adjoint gradient.

    D_eps = (J(x+eps p) - J(x-eps p)) / (2 eps)   ->  g^T p
    R1(eps) = |J(x+eps p) - J(x) - eps g^T p|     = O(eps^2)

Directions p (unit vectors in the 13 x 91 x 144 = 170352 log-space state):
  1. u_single : activity rate u (energy) at one cell
  2. v_single : NOx EF v (industry) at one cell
  3. block    : 5x5 regional box, all 13 params
  4. random   : full-space random (fixed seed)

--smoke : only u_single x eps=1e-4 (pipeline check).
"""
import numpy as np, os, time, subprocess, sys, json

IIPAR, JJPAR, NNEMS = 144, 91, 13
NTOT = NNEMS * JJPAR * IIPAR
BASE = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25gradcheck"
P_RUN = BASE + "/kernel_P/runs"
C_RUN = BASE + "/kernel_C/runs"
SIGMA = 2.0

def write_state(x, run_dir):
    os.makedirs(run_dir + "/diag_nc", exist_ok=True)
    x.astype('>f8').tofile(run_dir + "/diag_nc/x_state.bin")

def read_cost(run_dir):
    p = run_dir + "/OptData/cfn.01"
    for line in open(p):
        t = line.split()
        if len(t) >= 2:
            try: return float(t[1])
            except: pass
    raise RuntimeError("no cfn.01")

def read_grad(run_dir):
    return np.fromfile(run_dir + "/diag_nc/g_raw.bin", dtype='>f8')

def run_kernel(run_dir, x):
    write_state(x, run_dir)
    os.chdir(run_dir)
    for f in ["OptData/cfn.01", "diag_nc/g_raw.bin"]:
        if os.path.exists(f): os.remove(f)
    subprocess.run(["sbatch", "gc_slurm"], check=True)
    t0 = time.time()
    while not os.path.exists("OptData/cfn.01"):
        time.sleep(30)
        if time.time() - t0 > 86400:
            raise RuntimeError("kernel timed out")
    time.sleep(5)
    return read_cost("."), read_grad(".")

def eval_J(xr):
    JP, _ = run_kernel(P_RUN, xr)
    JC, _ = run_kernel(C_RUN, xr)
    return JP, JC

def make_directions():
    N = (NNEMS, JJPAR, IIPAR)
    def unit(v):
        v = v.astype(np.float64); return v / np.linalg.norm(v)
    # active emission cells over China (non-zero gradient)
    p = np.zeros(N); p[0, 57, 105] = 1.0
    dirs = [("u_single", unit(p))]
    p = np.zeros(N); p[4, 65, 119] = 1.0
    dirs.append(("v_single", unit(p)))
    p = np.zeros(N); p[:, 55:60, 103:108] = 1.0
    dirs.append(("block", unit(p)))
    dirs.append(("random", unit(np.random.RandomState(0).standard_normal(N))))
    return dirs

def main():
    x0 = np.zeros((NNEMS, JJPAR, IIPAR), dtype=np.float64)
    x0f = x0.ravel()
    smoke = "--smoke" in sys.argv
    epsilons = [1e-4] if smoke else [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    dirs = make_directions()[:1] if smoke else make_directions()
    out = {"epsilons": epsilons, "directions": []}

    for name, p in dirs:
        print("=== direction %s ===" % name, flush=True)
        JP0, gP = run_kernel(P_RUN, x0)
        JC0, gC = run_kernel(C_RUN, x0)
        g = gP + gC
        J0 = JP0 + JC0
        gTp = float(np.dot(g, p.ravel()))
        rec = {"name": name, "J0_P": JP0, "J0_C": JC0, "J0": J0, "gTp": gTp, "eps": []}
        print("  J0_P=%.8e J0_C=%.8e gTp=%.8e" % (JP0, JC0, gTp), flush=True)
        for eps in epsilons:
            xp = (x0f + eps * p.ravel()).reshape(NNEMS, JJPAR, IIPAR)
            xm = (x0f - eps * p.ravel()).reshape(NNEMS, JJPAR, IIPAR)
            JPp, JCp = eval_J(xp)
            JPm, JCm = eval_J(xm)
            Jp = JPp + JCp; Jm = JPm + JCm
            D = (Jp - Jm) / (2 * eps)
            R1 = abs(Jp - J0 - eps * gTp)
            rel = abs(D - gTp) / (abs(gTp) + 1e-300)
            print("    eps=%.0e D=%.8e gTp=%.8e rel_err=%.3e R1=%.3e" % (eps, D, gTp, rel, R1), flush=True)
            rec["eps"].append({"eps": eps, "Jp": Jp, "Jm": Jm, "D": D, "R1": R1, "rel_err": rel})
        out["directions"].append(rec)

    with open(BASE + "/gradcheck_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("=== saved gradcheck_results.json ===")

if __name__ == "__main__":
    main()
