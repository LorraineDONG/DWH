#!/usr/bin/env python3
"""Re-check only v_N/v_S (6 params) after the EXP fix. Saves to a NEW path."""
import numpy as np, os, time, subprocess, csv, json

IIPAR, JJPAR, NNEMS = 144, 91, 13
BASE = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25gradcheck"
P_RUN = BASE + "/kernel_P/runs"
C_RUN = BASE + "/kernel_C/runs"
DELTA = np.log(1.01)
PARAM_NAMES = ["u_pow","u_ind","u_tra","u_res",
               "v_N_ind","v_N_tra","v_N_res",
               "v_S_ind","v_S_tra","v_S_res",
               "v_O_ind","v_O_tra","v_O_res"]
PARAMS = [4, 5, 6, 7, 8, 9]   # v_N_ind/tra/res + v_S_ind/tra/res
OUT = BASE + "/obs_operator_check_vNS"

def write_state(x, rd):
    os.makedirs(rd + "/diag_nc", exist_ok=True)
    x.astype('>f8').tofile(rd + "/diag_nc/x_state.bin")

def read_cost(rd):
    for line in open(rd + "/OptData/cfn.01"):
        t = line.split()
        if len(t) >= 2:
            try: return float(t[1])
            except: pass
    raise RuntimeError("no cfn.01 " + rd)

def read_grad(rd):
    return np.fromfile(rd + "/diag_nc/g_raw.bin", dtype='>f8')

def run_kernel(rd, xr):
    write_state(xr, rd)
    os.chdir(rd)
    for f in ["OptData/cfn.01", "diag_nc/g_raw.bin"]:
        if os.path.exists(f): os.remove(f)
    subprocess.run(["sbatch", "gc_slurm"], check=True)
    t0 = time.time()
    while not os.path.exists("OptData/cfn.01"):
        time.sleep(30)
        if time.time() - t0 > 86400:
            raise RuntimeError("timeout " + rd)
    time.sleep(5)
    return read_cost("."), read_grad(".")

def run_eval(xr):
    JP, gP = run_kernel(P_RUN, xr)
    JC, gC = run_kernel(C_RUN, xr)
    return JP + JC, gP + gC

def main():
    x0 = np.zeros((NNEMS, JJPAR, IIPAR))
    J0, g = run_eval(x0)
    g = g.reshape(NNEMS, JJPAR, IIPAR)
    rows = []
    for n in PARAMS:
        p = np.zeros((NNEMS, JJPAR, IIPAR)); p[n] = 1.0
        Jp, _ = run_eval(x0 + DELTA * p)
        Jm, _ = run_eval(x0 - DELTA * p)
        FD = (Jp - Jm) / (2.0 * DELTA)
        adj = float(g[n].sum())
        rel = abs(FD - adj) / (abs(adj) + 1e-300)
        rows.append((PARAM_NAMES[n], FD, adj, rel))
        print("%-10s FD=% .6e adj=% .6e rel=%.3e" % (PARAM_NAMES[n], FD, adj, rel), flush=True)

    with open(OUT + ".csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["param","FD","adjoint_sum","rel_err"]); w.writerows(rows)
    with open(OUT + ".json", "w") as f:
        json.dump({"J0": J0, "rows": [{"param":r[0],"FD":r[1],"adj":r[2],"rel":r[3]} for r in rows]}, f, indent=2)
    try:
        import matplotlib; matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        adj=[r[2] for r in rows]; fd=[r[1] for r in rows]; nm=[r[0] for r in rows]
        plt.figure(figsize=(7,7))
        vmin=min(min(adj),min(fd)); vmax=max(max(adj),max(fd))
        plt.plot([vmin,vmax],[vmin,vmax],'k--',lw=1)
        plt.scatter(adj,fd,s=40)
        for i,n in enumerate(nm):
            plt.annotate(n,(adj[i],fd[i]),fontsize=8,xytext=(4,4),textcoords='offset points')
        plt.xlabel('adjoint sum'); plt.ylabel('FD'); plt.title('v_N/v_S after EXP fix (1:1)')
        plt.tight_layout(); plt.savefig(OUT + ".png", dpi=110); plt.close()
        print("saved plot")
    except Exception as e:
        print("plot skipped:", e)
    print("saved", OUT + ".csv")

if __name__ == "__main__":
    main()
