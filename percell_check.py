#!/usr/bin/env python3
"""Per-cell gradient check: uniform +-ln(1.01) perturbation of each of the 13
params (transport OFF), read the per-cell cost from the obs .nc diagnostics,
and plot per-cell FD vs per-cell adjoint gradient (1:1, 13104 points/param)."""
import numpy as np, os, time, subprocess, csv, json, glob

IIPAR, JJPAR, NNEMS = 144, 91, 13
BASE = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25percell"
P_RUN = BASE + "/kernel_P/runs"
C_RUN = BASE + "/kernel_C/runs"
DELTA = np.log(1.01)
PARAM_NAMES = ["u_pow","u_ind","u_tra","u_res",
               "v_N_ind","v_N_tra","v_N_res",
               "v_S_ind","v_S_tra","v_S_res",
               "v_O_ind","v_O_tra","v_O_res"]
OUT = BASE + "/percell_check"

def write_state(x, rd):
    os.makedirs(rd + "/diag_nc", exist_ok=True)
    x.astype('>f8').tofile(rd + "/diag_nc/x_state.bin")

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

def read_percell_cost():
    """Read per-cell cost: P (co+so2+no2 .nc 'cost') + C (cost_grid.nc)."""
    import netCDF4 as nc
    total = np.zeros((IIPAR, JJPAR))  # (lon=i, lat=j)
    # P kernel obs .nc (daily, NN=1)
    for sp in ["co", "so2", "no2"]:
        for f in glob.glob(P_RUN + "/diagadj/gctm.tropomi.%s.20230101.*.nc" % sp):
            d = nc.Dataset(f)
            if "cost" in d.variables:
                total += np.asarray(d["cost"][:], dtype=float)  # (lon,lat)
            d.close()
    # C kernel cost grid (per-cell CO2 obs cost)
    for f in glob.glob(C_RUN + "/diag_nc/cost_grid.nc") + glob.glob(C_RUN + "/diagadj/*.nc"):
        try:
            d = nc.Dataset(f)
            if "cost" in d.variables:
                arr = np.asarray(d["cost"][:], dtype=float)
                if arr.shape == (IIPAR, JJPAR) or arr.shape == (JJPAR, IIPAR):
                    total += arr if arr.shape == (IIPAR, JJPAR) else arr.T
            d.close()
        except Exception:
            pass
    return total  # (lon=i, lat=j)

def main():
    x0 = np.zeros((NNEMS, JJPAR, IIPAR))
    run_kernel(P_RUN, x0); gP = read_grad(P_RUN)
    run_kernel(C_RUN, x0); gC = read_grad(C_RUN)
    g = (gP + gC).reshape(NNEMS, JJPAR, IIPAR)  # (n, j, i)

    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows = []
    for n in range(NNEMS):
        p = np.zeros((NNEMS, JJPAR, IIPAR)); p[n] = 1.0
        run_kernel(P_RUN, x0 + DELTA * p); run_kernel(C_RUN, x0 + DELTA * p)
        cp = read_percell_cost()
        run_kernel(P_RUN, x0 - DELTA * p); run_kernel(C_RUN, x0 - DELTA * p)
        cm = read_percell_cost()
        FD = (cp - cm) / (2.0 * DELTA)         # (lon=i, lat=j)
        adj = g[n].T                            # (i, j) to match (lon,lat)
        # flatten in matching order
        FDf = FD.ravel(); adjf = adj.ravel()
        rel = np.mean(np.abs(FDf - adjf) / (np.abs(adjf) + 1e-30))
        rows.append((PARAM_NAMES[n], float(np.mean(FDf)), float(np.mean(adjf)), float(rel)))
        print("%-10s mean_FD=% .4e mean_adj=% .4e rel=%.3e" % rows[-1], flush=True)
        # 1:1 scatter
        plt.figure(figsize=(7,7))
        vmin = min(FDf.min(), adjf.min()); vmax = max(FDf.max(), adjf.max())
        plt.plot([vmin,vmax],[vmin,vmax],'k--',lw=1)
        plt.scatter(adjf, FDf, s=4, alpha=0.5)
        plt.xlabel('adjoint g[n] per cell'); plt.ylabel('FD per cell')
        plt.title('%s (13104 cells)' % PARAM_NAMES[n])
        plt.tight_layout(); plt.savefig(OUT + "_%s.png" % PARAM_NAMES[n], dpi=110); plt.close()

    with open(OUT + ".csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["param","mean_FD","mean_adj","mean_rel_err"]); w.writerows(rows)
    with open(OUT + ".json", "w") as f:
        json.dump({"rows":[{"param":r[0],"mean_FD":r[1],"mean_adj":r[2],"rel":r[3]} for r in rows]}, f, indent=2)
    print("saved", OUT + ".csv")

if __name__ == "__main__":
    main()
