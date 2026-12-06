#!/usr/bin/env python3
"""
P-C 13-param joint inversion outer driver (two-kernel architecture).

Freezes x (13 x 91 x 144, log-space). Per iteration:
  1. write x -> diag_nc/x_state.bin in each kernel run dir (raw >f8, order n,j,i)
  2. run P kernel (full-chem + TROPOMI) and C kernel (CO2 + ML_CO2EN)
  3. read J_P (cfn.01), g_P (diag_nc/gradient.nc) and J_C, g_C
  4. merge J = J_P + J_C + J_prior,  g = g_P + g_C + g_prior
  5. L-BFGS-B update x
"""
import numpy as np, os, time, subprocess, sys
import netCDF4 as nc

IIPAR, JJPAR, NNEMS = 144, 91, 13
BASE = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25new"
P_RUN = BASE + "/kernel_P/runs"
C_RUN = BASE + "/kernel_C/runs"

def write_state(x, run_dir):
    os.makedirs(run_dir + "/diag_nc", exist_ok=True)
    x.astype('>f8').tofile(run_dir + "/diag_nc/x_state.bin")   # (n,j,i), i-fastest

def read_gradient(run_dir):
    # raw big-endian f8, order (n,j,i) i-fastest, written after MAKE_GDT_FILE
    g = np.fromfile(run_dir + "/diag_nc/g_raw.bin", dtype='>f8')
    return g.reshape(NNEMS, JJPAR, IIPAR)   # (n,j,i)

def read_cost(run_dir):
    p = run_dir + "/OptData/cfn.01"
    for line in open(p):
        t = line.split()
        if len(t) >= 2:
            try: return float(t[1])
            except: pass
    return None

def run_kernel(run_dir, label):
    os.chdir(run_dir)
    # only clear per-evaluation OUTPUTS; leave diag_nc/*.nc (append) and
    # diag_nc/x_state.bin (the INPUT written by write_state just before).
    for f in ["OptData/cfn.01", "OptData/gctm.gdt.01", "diag_nc/g_raw.bin"]:
        if os.path.exists(f):
            os.remove(f)
    subprocess.run(["sbatch", "gc_slurm"], check=True)
    t0 = time.time()
    while not os.path.exists("OptData/cfn.01"):
        time.sleep(20)
        if time.time() - t0 > 86400:   # 24h: 1-month P kernel ~10.5h
            raise RuntimeError(f"{label} kernel timed out")
    time.sleep(5)
    return read_cost("."), read_gradient(".")

def clean_start():
    """Clear all old results in both kernel run dirs + driver outputs at the
    very start, so a fresh run needs no manual rm -rf beforehand."""
    import glob
    for rd in [P_RUN, C_RUN]:
        for f in glob.glob(rd + "/diag_nc/*"):
            os.remove(f)
        for pat in ["OptData/cfn.*", "OptData/gctm.gdt.*", "OptData/gctm.sf.*"]:
            for f in glob.glob(rd + "/" + pat):
                os.remove(f)
    for f in [BASE + "/optimization_history.csv", BASE + "/x_opt.npy",
              BASE + "/g_merged.npy"]:
        if os.path.exists(f):
            os.remove(f)
    print("[driver] clean_start: old results cleared", flush=True)

def main(maxit=5):
    clean_start()
    x = np.zeros((NNEMS, JJPAR, IIPAR), dtype=np.float64)
    prior_cov = 2.0**2
    hist_file = BASE + "/optimization_history.csv"
    eval_count = [0]

    # fresh history file (one row per model evaluation, incl. line-search probes)
    with open(hist_file, "w") as f:
        f.write("eval,J_P,J_C,J_prior,J_total,|gP|,|gC|,|g_merged|,NaN_gP,NaN_gC\n")

    def obj(x_flat):
        xv = x_flat.reshape(NNEMS, JJPAR, IIPAR)
        write_state(xv, P_RUN)
        write_state(xv, C_RUN)
        JP, gP = run_kernel(P_RUN, "P")
        JC, gC = run_kernel(C_RUN, "C")
        Jprior = 0.5 * np.sum(xv**2) / prior_cov
        J = JP + JC + Jprior
        g = gP + gC + xv / prior_cov
        eval_count[0] += 1
        # persist this evaluation's cost/gradient summary immediately (flush on close)
        with open(hist_file, "a") as f:
            f.write(f"{eval_count[0]},{JP:.10e},{JC:.10e},{Jprior:.10e},{J:.10e},"
                    f"{np.linalg.norm(gP):.6e},{np.linalg.norm(gC):.6e},{np.linalg.norm(g):.6e},"
                    f"{int(np.isnan(gP).sum())},{int(np.isnan(gC).sum())}\n")
        print(f"[eval {eval_count[0]}] J_P={JP:.6e} J_C={JC:.6e} J_prior={Jprior:.6e} "
              f"J_total={J:.6e} |g_P|={np.linalg.norm(gP):.3e} |g_C|={np.linalg.norm(gC):.3e} "
              f"NaN_gP={np.isnan(gP).sum()} NaN_gC={np.isnan(gC).sum()}", flush=True)
        return J, g.ravel()

    NTOT = NNEMS * JJPAR * IIPAR
    BND = 2.0   # log-space scaling bound: exp(-2)~0.135 .. exp(2)~7.39 (physical range)
    bounds = [(-BND, BND)] * NTOT

    try:
        from scipy.optimize import minimize
        res = minimize(obj, x.ravel(), jac=True, method="L-BFGS-B",
                       bounds=bounds,
                       options={"maxiter": maxit, "disp": True, "ftol": 1e-5})
        np.save(BASE + "/x_opt.npy", res.x)
        print("DONE. J_opt =", res.fun, "status =", res.message)
    except ImportError:
        # manual L-BFGS (pure numpy)
        xv = x.ravel().copy()
        m = 8
        sl, yl, rl = [], [], []
        for it in range(maxit):
            J, g = obj(xv)
            if np.linalg.norm(g, ord=np.inf) < 1e-5:
                break
            q = g.copy()
            alphas = []
            for s, y, rho in zip(reversed(sl), reversed(yl), reversed(rl)):
                a = rho * np.dot(s, q); alphas.append(a); q -= a * y
            gam = (np.dot(sl[-1], yl[-1]) / np.dot(yl[-1], yl[-1])) if sl else 1.0
            d = gam * q
            for s, y, rho, a in zip(sl, yl, rl, reversed(alphas)):
                d += s * (a - rho * np.dot(y, d))
            d = -d
            # Armijo backtracking
            step = 1.0
            while step > 1e-8:
                Jn, gn = obj(xv + step * d)
                if Jn <= J + 1e-4 * step * np.dot(g, d):
                    break
                step *= 0.5
            s = step * d
            y = gn - g
            rho = 1.0 / np.dot(s, y) if np.dot(s, y) > 1e-300 else 0.0
            sl.append(s); yl.append(y); rl.append(rho)
            if len(sl) > m:
                sl.pop(0); yl.pop(0); rl.pop(0)
            xv += s
            np.clip(xv, -BND, BND, out=xv)
            print(f"[LBFGS iter {it}] J={J:.6e} |g|={np.linalg.norm(g):.3e} step={step:.2e}", flush=True)
        np.save(BASE + "/x_opt.npy", xv)
        print("DONE (manual L-BFGS). x saved.")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        # single evaluation only (merge check), no optimizer
        clean_start()
        x = np.zeros((NNEMS, JJPAR, IIPAR), dtype=np.float64)
        write_state(x, P_RUN); write_state(x, C_RUN)
        JP, gP = run_kernel(P_RUN, "P")
        JC, gC = run_kernel(C_RUN, "C")
        print(f"J_P={JP:.6e} J_C={JC:.6e} J_total={JP+JC:.6e}")
        print(f"|g_P|={np.linalg.norm(gP):.3e} |g_C|={np.linalg.norm(gC):.3e} "
              f"|g_merged|={np.linalg.norm(gP+gC):.3e}")
        for i in range(13):
            print(f"  #{i+1:2d}: |g_P|={np.abs(gP[i]).max():.4e} |g_C|={np.abs(gC[i]).max():.4e}")
        np.save(BASE + "/g_merged.npy", (gP + gC).ravel())
    else:
        maxit = 5
        if "--maxiter" in sys.argv:
            maxit = int(sys.argv[sys.argv.index("--maxiter") + 1])
        main(maxit=maxit)
