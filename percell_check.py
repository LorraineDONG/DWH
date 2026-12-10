#!/usr/bin/env python3
"""Per-cell gradient check (single-EXP, transport OFF, 1-day):
uniform +-ln(1.01) perturbation, read per-cell obs cost, plot FD vs adjoint.
Metric: correlation + regression slope + R2 (not the broken mean_rel_err)."""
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
    import netCDF4 as nc
    total = np.zeros((IIPAR, JJPAR))
    # P 核：每个物种只读时段汇总 .01.nc（不读逐时 .HHMM，避免重复计数）
    for sp in ("co", "so2", "no2"):
        path = f"{P_RUN}/diagadj/gctm.tropomi.{sp}.20230101.01.nc"
        with nc.Dataset(path) as ds:
            arr = np.asarray(ds["cost"][:], dtype=np.float64)
            if arr.shape == (JJPAR, IIPAR):
                arr = arr.T
            if arr.shape != total.shape:
                raise ValueError(f"{path}: unexpected cost shape {arr.shape}")
            total += arr
    # C 核：读 cost_grid.nc 的 cost_grid 变量，cat=3=XCO2EN，最后 iter
    try:
        with nc.Dataset(f"{C_RUN}/diag_nc/cost_grid.nc") as ds:
            cg = ds["cost_grid"][:]           # (lat, lon, cat, iter)
            arr = np.asarray(cg[:, :, 3, -1], dtype=np.float64)  # (lat, lon)
            if arr.shape == (JJPAR, IIPAR):
                arr = arr.T                    # (lon, lat) 与 total 对齐
            if arr.shape == total.shape:
                total += arr
    except Exception as e:
        print("  [warn] C 核 cost_grid 读取失败:", e, flush=True)
    return total  # (lon=i, lat=j) = (144, 91)

def main():
    x0 = np.zeros((NNEMS, JJPAR, IIPAR))
    run_kernel(P_RUN, x0); gP = read_grad(P_RUN)
    run_kernel(C_RUN, x0); gC = read_grad(C_RUN)
    g = (gP + gC).reshape(NNEMS, JJPAR, IIPAR)

    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows = []
    for n in range(NNEMS):
        is_u = n < 4
        p = np.zeros((NNEMS, JJPAR, IIPAR)); p[n] = 1.0
        run_kernel(P_RUN, x0 + DELTA * p)
        if is_u: run_kernel(C_RUN, x0 + DELTA * p)
        cp = read_percell_cost()
        run_kernel(P_RUN, x0 - DELTA * p)
        if is_u: run_kernel(C_RUN, x0 - DELTA * p)
        cm = read_percell_cost()
        FD = (cp - cm) / (2.0 * DELTA)
        adj = g[n].T
        FDf = FD.ravel(); adjf = adj.ravel()
        corr = float(np.corrcoef(FDf, adjf)[0, 1])
        slope = float(np.sum(FDf * adjf) / (np.sum(adjf * adjf) + 1e-30))
        ss_res = float(np.sum((FDf - slope * adjf) ** 2))
        ss_tot = float(np.sum((FDf - FDf.mean()) ** 2))
        r2 = float(1.0 - ss_res / (ss_tot + 1e-30))
        rows.append((PARAM_NAMES[n], float(np.mean(FDf)), float(np.mean(adjf)), corr, slope, r2))
        print("%-10s mean_FD=% .4e mean_adj=% .4e corr=%.4f slope=%.4f R2=%.4f"
              % (PARAM_NAMES[n], np.mean(FDf), np.mean(adjf), corr, slope, r2), flush=True)
        plt.figure(figsize=(7,7))
        vmin = min(FDf.min(), adjf.min()); vmax = max(FDf.max(), adjf.max())
        plt.plot([vmin,vmax],[vmin,vmax],'k--',lw=1)
        plt.scatter(adjf, FDf, s=4, alpha=0.5)
        plt.xlabel('adjoint g[n] per cell'); plt.ylabel('FD per cell')
        plt.title('%s (corr=%.3f slope=%.3f)' % (PARAM_NAMES[n], corr, slope))
        plt.tight_layout(); plt.savefig(OUT + "_%s.png" % PARAM_NAMES[n], dpi=110); plt.close()

    with open(OUT + ".csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["param","mean_FD","mean_adj","corr","slope","R2"]); w.writerows(rows)
    with open(OUT + ".json", "w") as f:
        json.dump({"rows":[{"param":r[0],"mean_FD":r[1],"mean_adj":r[2],"corr":r[3],"slope":r[4],"R2":r[5]} for r in rows]}, f, indent=2)
    print("saved", OUT + ".csv")

if __name__ == "__main__":
    main()
