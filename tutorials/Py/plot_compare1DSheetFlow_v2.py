"""
Compare the 1DSheetFlow tutorial run with sedFoam_rbgh (standard) and
1DSheetFlow_v2 run with sedFoam_rbgh and fluidIsotropicTurbStress on
(constant/forceProperties), which adds the isotropic fluid
Reynolds stress -2/3 rhob beta k delta_ij in RAS.

Run both cases first (Allrun in tutorials/RAS/1DSheetFlow and
tutorials/RAS/1DSheetFlow_v2), then run this script from tutorials/Py.
The profiles at the latest time are saved in Figures/compare1DSheetFlow_v2.png
and the time series of the sediment flux q_s(t) in
Figures/compare1DSheetFlow_v2_qs.png, to check that both runs are converged
before comparing the profiles.
"""
import os
import subprocess
import sys
import numpy as np
import fluidfoam
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec


def readOpenFoam(sol):
    """Read the latest time of a 1D sedFoam case."""
    try:
        proc = subprocess.Popen(
            ["foamListTimes", "-latestTime", "-case", sol], stdout=subprocess.PIPE
        )
    except FileNotFoundError:
        print("foamListTimes : command not found")
        print("Do you have load OpenFoam environement?")
        sys.exit(1)
    output = proc.stdout.read()
    tread = output.decode().rstrip().split("\n")[0]
    print("Reading " + sol + " at t = " + tread + " s")
    X, Y, Z = fluidfoam.readmesh(sol)
    res = {
        "t": tread,
        "y": Y,
        "alpha": fluidfoam.readscalar(sol, tread, "alpha.a"),
        "ua": fluidfoam.readvector(sol, tread, "U.a")[0, :],
        "ub": fluidfoam.readvector(sol, tread, "U.b")[0, :],
        "tauf": fluidfoam.readtensor(sol, tread, "Taub")[3, :],
        "taus": fluidfoam.readtensor(sol, tread, "Taua")[3, :],
        "k": fluidfoam.readscalar(sol, tread, "k.b"),
        "theta": fluidfoam.readscalar(sol, tread, "Theta"),
    }
    return res


def sedimentFlux(r):
    """Depth-integrated sediment flux q_s = int alpha u_a dy (m^2/s)."""
    return np.trapezoid(r["alpha"] * r["ua"], r["y"])


def listTimes(sol):
    """Sorted list of the written time directories of a case (0 excluded)."""
    times = []
    for d in os.listdir(sol):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0 and os.path.isfile(os.path.join(sol, d, "U.a")):
            times.append((t, d))
    return sorted(times)


def sedimentFluxHistory(sol):
    """Time series of q_s from all the written time directories."""
    X, Y, Z = fluidfoam.readmesh(sol)
    tt, qs = [], []
    for t, d in listTimes(sol):
        alpha = fluidfoam.readscalar(sol, d, "alpha.a", verbose=False)
        ua = fluidfoam.readvector(sol, d, "U.a", verbose=False)[0, :]
        tt.append(t)
        qs.append(np.trapezoid(alpha * ua, Y))
    return np.array(tt), np.array(qs)


#
# Parameters (same as plot_tuto1DSheetFlow.py)
#
rs = 1.5e-3
alphasmax = 0.65
Z0num = -0.01 - rs
zmin = -2
zmax = 25

basepath = "../RAS/"
cases = [
    ("1DSheetFlow/", "sedFoam_rbgh", "-"),
    ("1DSheetFlow_v2/", r"sedFoam_rbgh, fluidIsotropicTurbStress on ($-2/3\,\rho^b\beta k\,\delta_{ij}$)", "--"),
]

#
# Experimental data (Revil-Baudard et al., 2015)
#
[Zexpp, Phiexp] = np.loadtxt("DATA/Revil-Baudard2015_phi.txt", skiprows=1, unpack=True)
[Zexp, Uexp, uwexp] = np.loadtxt(
    "DATA/Revil-Baudard2015_uRxz.txt", skiprows=1, unpack=True
)

results = [readOpenFoam(basepath + c[0]) for c in cases]

#
# Summary of the differences
#
q0 = sedimentFlux(results[0])
q1 = sedimentFlux(results[1])
print("Sediment flux q_s, standard : %.4e m^2/s" % q0)
print("Sediment flux q_s, v2       : %.4e m^2/s" % q1)
print("Relative difference         : %.2f %%" % (100.0 * (q1 - q0) / q0))
for name in ["ub", "ua", "alpha", "k"]:
    diff = np.max(np.abs(results[1][name] - results[0][name]))
    ref = np.max(np.abs(results[0][name]))
    print("max |%s_v2 - %s| / max|%s| = %.2f %%" % (name, name, name, 100.0 * diff / ref))

#
# Figure
#
plt.rcParams.update({"font.size": 14, "lines.linewidth": 2})
fig = plt.figure(figsize=(16, 6))
gs = gridspec.GridSpec(1, 5)
gs.update(left=0.05, right=0.98, top=0.92, bottom=0.13, wspace=0.15)
axes = [fig.add_subplot(gs[0, i]) for i in range(5)]

for (casedir, label, ls), r in zip(cases, results):
    zz = (r["y"] + Z0num) / (2.0 * rs)
    axes[0].plot(r["ub"], zz, "b" + ls, label="fluid, " + label)
    axes[0].plot(r["ua"], zz, "r" + ls, label="particles, " + label)
    axes[1].plot(r["alpha"], zz, "r" + ls, label=label)
    axes[2].plot(r["tauf"], zz, "b" + ls)
    axes[2].plot(r["taus"], zz, "r" + ls)
    axes[3].plot(r["k"], zz, "b" + ls)
    axes[3].plot(1.5 * r["theta"], zz, "r" + ls)
    # isotropic fluid stress 2/3 rhob beta k added in v2 (Pa)
    axes[4].plot(2.0 / 3.0 * 1000.0 * (1.0 - r["alpha"]) * r["k"], zz, "k" + ls, label=label)

zz_exp = Zexp / (2.0 * rs)
axes[0].plot(Uexp, zz_exp, "ok", label="experiment")
axes[1].plot(Phiexp, Zexpp / (2.0 * rs), "ok", label="experiment")
axes[2].plot(1000.0 * uwexp, zz_exp, "ok")

axes[0].set_xlabel(r"$U$ (m/s)")
axes[0].set_ylabel(r"$y/d_p$")
axes[0].axis([0, 1.0, zmin, zmax])
axes[1].set_xscale("log")
axes[1].set_xlabel(r"$\alpha$")
axes[1].axis([1e-6, alphasmax, zmin, zmax])
axes[1].legend(loc=1, fontsize=9)
axes[2].set_xlabel(r"$\tau_{xz}$ (Pa)")
axes[2].axis([0, 3.5, zmin, zmax])
axes[3].set_xlabel(r"$k,\ 3/2\,\theta$ (m$^2$/s$^2$)")
axes[3].axis([0, 7.5e-3, zmin, zmax])
axes[4].set_xlabel(r"$2/3\,\rho^b\beta k$ (Pa)")
axes[4].set_ylim(zmin, zmax)
for ax in axes:
    ax.grid()
for ax in axes[1:]:
    ax.set_yticklabels([])
axes[0].legend(loc=2, fontsize=8)
fig.suptitle(
    "1DSheetFlow: standard vs v2, t = %s s, q_s difference = %.1f %%"
    % (results[1]["t"], 100.0 * (q1 - q0) / q0)
)

plt.savefig("Figures/compare1DSheetFlow_v2.png", facecolor="w", edgecolor="w", format="png")

#
# Time series of q_s, to check the convergence of both runs
#
fig2, ax2 = plt.subplots(figsize=(9, 5))
for casedir, label, ls in cases:
    tt, qs = sedimentFluxHistory(basepath + casedir)
    ax2.plot(tt, qs, "k" + ls, marker="o", markersize=4, label=label)
    if len(qs) > 1:
        print(
            "%s: q_s(t_end) = %.4e m^2/s, change over the last write interval = %.2f %%"
            % (casedir, qs[-1], 100.0 * (qs[-1] - qs[-2]) / qs[-1])
        )
ax2.set_xlabel(r"$t$ (s)")
ax2.set_ylabel(r"$q_s$ (m$^2$/s)")
ax2.set_title("1DSheetFlow: sediment flux history, standard vs v2")
ax2.grid()
ax2.legend(loc="best", fontsize=10)
fig2.tight_layout()
fig2.savefig("Figures/compare1DSheetFlow_v2_qs.png", facecolor="w", edgecolor="w", format="png")

plt.show()
