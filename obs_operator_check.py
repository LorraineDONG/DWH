#!/usr/bin/env python3
"""Layer 2: observation-operator / sector-scaling gradient check.

For each of the 13 log-space parameters, do a uniform +-log(1.01) shift of that
parameter across all grid cells (transport OFF, prior OFF in input.gcadj), run
the P and C kernels, and compare the central-difference of the total cost J with
the adjoint gradient summed over cells:
    FD_n  = (J(+log1.01) - J(-log1.01)) / (2*log1.01)
    adj_n = sum over cells of g[n]
Output: obs_operator_check.csv + obs_operator_check.png (1:1).
"""
import numpy as np, os, time, subprocess, json, csv

IIPAR, JJPAR, NNEMS = 144, 91, 13
BASE = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25gradcheck"
P_RUN = BASE + "/kernel_P/runs"
C_RUN = BASE + "/kernel_C/runs"
DELTA = np.log(1.01)

PARAM_NAMES = ["u_pow", "u_ind", "u_tra", "u_res",
               "v_N_ind", "v_N_tra", "v_N_res",
               "v_S_ind", "v_S_tra", "v_S_res",
               "v_O_ind", "v_O_tra", "v_O_res"]

def write_state(x, run_dir):
    os.makedirs(run_dir + "/diag_nc", exist_ok=True)
    x.astype('>f8').tofile(run_dir + "/diag_nc/x_state.bin")

def read_cost(run_dir):
    for line in open(run_dir + "/OptData/cfn.01"):
        t = line.split()
        if len(t) >= 2:
            try: return float(t[1])
            except: pass
    raise RuntimeError("no cfn.01 in " + run_dir)

def read_grad(run_dir):
    return np.fromfile(run_dir + "/diag_nc/g_raw.bin", dtype='>f8')

def run_eval(xr):
    """Run P and C at state xr, return (J_P+J_C, g_P+g_C)."""
    JP, gP = run_kernel(P_RUN, xr)
    JC, gC = run_kernel(C_RUN, xr)
    return JP + JC, gP + gC

def run_kernel(run_dir, xr):
    write_state(xr, run_dir)
    os.chdir(run_dir)
    for f in ["OptData/cfn.01", "diag_nc/g_raw.bin"]:
        if os.path.exists(f): os.remove(f)
    subprocess.run(["sbatch", "gc_slurm"], check=True)
    t0 = time.time()
    while not os.path.exists("OptData/cfn.01"):
        time.sleep(30)
        if time.time() - t0 > 86400:
            raise RuntimeError("kernel timed out: " + run_dir)
    time.sleep(5)
    return read_cost("."), read_grad(".")

def main():
    x0 = np.zeros((NNEMS, JJPAR, IIPAR), dtype=np.float64)
    J0, g = run_eval(x0)   # baseline: g has all 13 params
    g = g.reshape(NNEMS, JJPAR, IIPAR)
    rows = []
    for n in range(NNEMS):
        p = np.zeros((NNEMS, JJPAR, IIPAR), dtype=np.float64)
        p[n] = 1.0
        Jp, _ = run_eval(x0 + DELTA * p)
        Jm, _ = run_eval(x0 - DELTA * p)
        FD = (Jp - Jm) / (2.0 * DELTA)
        adj = float(g[n].sum())
        rel = abs(FD - adj) / (abs(adj) + 1e-300)
        rows.append((PARAM_NAMES[n], FD, adj, rel))
        print("%-10s FD=% .6e adj=% .6e rel=%.3e" % (PARAM_NAMES[n], FD, adj, rel), flush=True)

    # save CSV
    csvf = BASE + "/obs_operator_check.csv"
    with open(csvf, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["param", "FD", "adjoint_sum", "rel_err"])
        w.writerows(rows)
    # save JSON
    with open(BASE + "/obs_operator_check.json", "w") as f:
        json.dump({"J0": J0, "rows": [{"param": r[0], "FD": r[1], "adj": r[2], "rel": r[3]} for r in rows]}, f, indent=2)
    # save 1:1 plot (avoid matplotlib dependency at runtime; optional)
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        adj = [r[2] for r in rows]; fd = [r[1] for r in rows]
        names = [r[0] for r in rows]
        plt.figure(figsize=(7,7))
        vmin = min(min(adj), min(fd)); vmax = max(max(adj), max(fd))
        plt.plot([vmin, vmax], [vmin, vmax], 'k--', lw=1)
        plt.scatter(adj, fd, s=40)
        for i, nm in enumerate(names):
            plt.annotate(nm, (adj[i], fd[i]), fontsize=8, xytext=(4,4), textcoords='offset points')
        plt.xlabel('adjoint sum(g[n])'); plt.ylabel('FD (central diff of J)')
        plt.title('Layer 2: FD vs adjoint (13 params), 1:1 line')
        plt.tight_layout()
        plt.savefig(BASE + "/obs_operator_check.png", dpi=110)
        plt.close()
    except Exception as e:
        print("plot skipped:", e)
    print("saved", csvf)

if __name__ == "__main__":
    main()
