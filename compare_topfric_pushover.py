# -*- coding: utf-8 -*-
"""compare_topfric_pushover.py -- the friction-only top joint (loading beam on the wall: mohr, no tension, no cohesion)
against the glued top joint of the zup_pk2_ft0p05 build (rigid blocks, large strain, glued pockets), pushovers to
80 mm against the tests and the rigid three-hinge model; plus the shear carried through the top joint against its
friction capacity. Linear axes. 7 Dec 2026; 8 Dec: + the near-frictionless top joint (topfr1, friction 1 deg).

Run from the Hanze_SAFEGO root:  python compare_topfric_pushover.py
Reads   pushover_results_v5zup_pk2_ft0p05{,_topfric,_topfr1}_TopMason/pushover_{pos,neg}.csv (missing cases are skipped)
        pushover_pocket_compare/test_envelope_wall_only.csv, pushover_pocket_compare/mech_curves.csv
Uses read() and metrics() of compare_unclamp_pushover.py (must sit next to this file). Force = |a| x m_tot.
Output: pushover_topfric_compare/fig_topfric_pushover.png, topfric_pushover_metrics.csv
"""
import os, sys, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_unclamp_pushover as U     # noqa: E402

CASES = [("glued top joint", "pushover_results_v5zup_pk2_ft0p05_TopMason", "#0F766E"),
         ("friction-only top joint (36 deg)", "pushover_results_v5zup_pk2_ft0p05_topfric_TopMason", "#C2410C"),
         ("near-frictionless top joint (1 deg)", "pushover_results_v5zup_pk2_ft0p05_topfr1_TopMason", "#1D4ED8")]
OUT = os.environ.get("SAFEGO_OUT", "pushover_topfric_compare")
N_TOP_KN = 10.35 + 213.0 * 9.81 / 1e3    # spring load + loading beam weight (approx.; the build prints the real sum)
MU = np.tan(np.radians(36.0))            # friction of the joints (mat_case.dat)
MU1 = np.tan(np.radians(1.0))            # topfr1


def f_top(path):
    lines = open(path).read().splitlines()
    rows = list(csv.DictReader(l for l in lines[1:] if l.strip()))
    return np.abs([float(r["d_ctrl_mm"]) for r in rows]), np.abs([float(r["F_top_kN"]) for r in rows])


def main():
    os.makedirs(OUT, exist_ok=True)
    data, top, rows = {}, {}, []
    for lab, fo, col in CASES:
        for side in ("pos", "neg"):
            p = U.P(os.path.join(fo, "pushover_{}.csv".format(side)))
            if os.path.isfile(p):
                data[(lab, side)] = U.read(p)
                top[(lab, side)] = f_top(p)
                m = U.metrics(data[(lab, side)])
                m["F_top_max_kN"] = round(float(np.max(top[(lab, side)][1])), 2)
                rows.append(dict(case=lab, side=side, **m))
            else:
                print("missing: " + p)
    if not rows:
        sys.exit("no pushover CSVs found")
    with open(os.path.join(OUT, "topfric_pushover_metrics.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r)
    for side in ("pos", "neg"):
        g = [r for r in rows if r["side"] == side]
        for r in g[1:]:
            print("{}: {} / glued  K_init {:.2f}  F_peak {:.2f}  F_10mm {:.2f}  F_20mm {:.2f}".format(
                side, r["case"], *(r[k] / g[0][k] for k in ("K_init_kN_per_mm", "F_peak_kN", "F_10mm", "F_20mm"))))
    print("top-joint friction capacity ~ {:.1f} kN (tan 36 deg x {:.1f} kN)".format(MU * N_TOP_KN, N_TOP_KN))

    env = list(csv.DictReader(open(U.P(U.ENV))))
    mech = list(csv.DictReader(open(U.P(U.MECH))))
    MECH_MODEL = "rigid, floors NOT pushed, top-beam corner, weakest hinge"
    fig, ax = plt.subplots(3, 2, figsize=(15, 14))
    tst = {"US-1": dict(marker="o", color="#111827", ms=7), "US-2": dict(marker="^", color="#1D4ED8", ms=7)}
    for j, (side, sgn) in enumerate((("pos", 1), ("neg", -1))):
        for k, xmax in enumerate((80.0, 5.0)):
            a = ax[k, j]
            for key, _, col in CASES:
                c = data.get((key, side))
                if c is not None:
                    a.plot(c["d"], c["Fa"], color=col, lw=2.6, label="DEM, " + key)
            pts = sorted((float(m["d_mm"]), float(m["F_kN"])) for m in mech if m["side"] == side and m["model"] == MECH_MODEL)
            if pts:
                a.plot(*zip(*pts), color="#6B7280", lw=1.6, ls=(0, (6, 3)), label="three-hinge model (rigid, weakest hinge)")
            for tname, st in tst.items():
                E = [r for r in env if r["test"] == tname and int(r["sign"]) == sgn and float(r["d_mm"]) <= xmax
                     and not (float(r["d_mm"]) > 1.0 and float(r["F_wall_kN"]) < 0.5)]
                if E:
                    a.plot([float(r["d_mm"]) for r in E], [float(r["F_wall_kN"]) for r in E], ls="none",
                           label=tname + " (wall-only base shear at each run's peak d)", **st)
            a.set_xlim(0, xmax); a.set_ylim(0, 16)
            a.set_xlabel("|d| at 2.06 m (mm)", color=U.MUT); a.set_ylabel("|F| (kN)", color=U.MUT)
            a.set_title("{} push ({} the joists){}".format("Positive" if sgn > 0 else "Negative",
                                                         "towards" if sgn > 0 else "away from",
                                                         "" if k == 0 else ", first 5 mm"), loc="left", color=U.INK, fontsize=13)
        a = ax[2, j]
        for key, _, col in CASES:
            t = top.get((key, side))
            if t is not None:
                a.plot(t[0], t[1], color=col, lw=2.6, label=key)
        a.axhline(MU * N_TOP_KN, color="#6B7280", lw=1.4, ls=(0, (6, 3)), label="friction capacity, 36 deg (approx.)")
        a.axhline(MU1 * N_TOP_KN, color="#1D4ED8", lw=1.2, ls=":", label="friction capacity, 1 deg (approx.)")
        a.set_xlim(0, 80); a.set_ylim(0, 12)
        a.set_xlabel("|d| at 2.06 m (mm)", color=U.MUT); a.set_ylabel("|F_top| (kN)", color=U.MUT)
        a.set_title("Shear through the top joint ({} push)".format("positive" if sgn > 0 else "negative"),
                    loc="left", color=U.INK, fontsize=13)
    ax[0, 0].legend(fontsize=10, loc="upper right", frameon=False)
    ax[2, 0].legend(fontsize=10, loc="upper right", frameon=False)
    for a in ax.flat:
        a.grid(color=U.GRID, lw=0.7); a.set_axisbelow(True)
        for sp in ("top", "right"): a.spines[sp].set_visible(False)
    fig.suptitle("pk2 f_t 0.05, rigid blocks, large strain: top joint glued / friction 36 deg / friction 1 deg against US-1, US-2 and the "
                 "three-hinge model (force = |a| m_tot)", color=U.INK)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_topfric_pushover.png"), dpi=130)
    print("-> " + OUT)


if __name__ == "__main__":
    main()
