#!/usr/bin/env python3
"""Plot gradient-check results (Layer 1 / 1A): Taylor-remainder convergence
(log-log, expect slope 2) and FD-vs-adjoint consistency (y=x)."""
import json, numpy as np, os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25gradcheck"
JFILE = BASE + "/gradcheck_results.json"
OUTDIR = BASE

def main():
    if not os.path.exists(JFILE):
        print("no gradcheck_results.json yet")
        return
    data = json.load(open(JFILE))
    epsilons = np.array(data["epsilons"], dtype=float)
    for d in data["directions"]:
        name = d["name"]
        gTp = d["gTp"]
        eps = np.array([e["eps"] for e in d["eps"]], dtype=float)
        R1 = np.array([e["R1"] for e in d["eps"]], dtype=float)
        D = np.array([e["D"] for e in d["eps"]], dtype=float)

        # (1) convergence: R1(eps) vs eps, log-log, reference slope 2
        plt.figure(figsize=(6,5))
        plt.loglog(eps, R1, 'o-', label='R1(eps)')
        if R1[0] > 0:
            ref = R1[0] * (eps/eps[0])**2
            plt.loglog(eps, ref, '--', label='slope 2 (O(eps^2))')
        plt.xlabel('eps'); plt.ylabel('R1(eps) = |J(x+eps p)-J(x)-eps gTp|')
        plt.title('%s : Taylor remainder (expect slope 2)' % name)
        plt.grid(True, which='both', ls=':')
        plt.legend()
        plt.tight_layout()
        plt.savefig(OUTDIR + '/gradcheck_convergence_%s.png' % name, dpi=110)
        plt.close()

        # (2) consistency: D_eps vs gTp
        plt.figure(figsize=(6,5))
        plt.axhline(gTp, color='r', ls='--', label='gTp = %.6e' % gTp)
        plt.plot(eps, D, 'o-', label='D_eps')
        plt.xscale('log')
        plt.xlabel('eps'); plt.ylabel('directional derivative')
        plt.title('%s : FD vs adjoint (converge to gTp)' % name)
        plt.grid(True, which='both', ls=':')
        plt.legend()
        plt.tight_layout()
        plt.savefig(OUTDIR + '/gradcheck_consistency_%s.png' % name, dpi=110)
        plt.close()
        print('saved plots for %s' % name)

if __name__ == '__main__':
    main()
