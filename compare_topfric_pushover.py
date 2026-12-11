# -*- coding: utf-8 -*-
"""compare_topfric_pushover.py -- the friction-only top joint (loading beam on the wall: mohr, no tension, no cohesion)
against the glued top joint of the zup_pk2_ft0p05 build (rigid blocks, large strain, glued pockets), pushovers to
80 mm against the tests and the rigid three-hinge model; plus the shear carried through the top joint against its
friction capacity. Linear axes. 7 Dec 2026; 8 Dec: + the near-frictionless top joint (topfr1, friction 1 deg).
11 Dec: + friction 10 and 20 deg (topfr10, topfr20; same mohr joint, kn/ks unchanged, no tension, no cohesion), and a
second figure: peak force against top-joint friction, with the tests' peak wall-only base shear as a band.
An empty CSV (a run that wrote nothing) is skipped like a missing one.

Run from the Hanze_SAFEGO root:  python compare_topfric_pushover.py
Reads   pushover_results_v5zup_pk2_ft0p05{,_topfric,_topfr20,_topfr10,_topfr1}_TopMason/pushover_{pos,neg}.csv
        (missing or empty files are skipped)
        pushover_pocket_compare/test_envelope_wall_only.csv, pushover_pocket_compare/mech_curves.csv
Uses read() and metrics() of compare_unclamp_pushover.py (must sit next to this file). Force = |a| x m_tot.
Output: pushover_topfric_compare/fig_topfric_pushover.png, fig_topfric_peak_vs_friction.png, topfric_pushover_metrics.csv
"""
import os, sys, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_unclamp_pushover as U     # noqa: E402

# (label, folder, colour, top-joint friction in deg; None = glued). Friction cases ordered strong to weak, colours dark to light.
CASES = [("glued top joint", "pushover_results_v5zup_pk2_ft0p05_TopMason", "#0F766E", None),
         ("friction-only top joint (36 deg)", "pushover_results_v5zup_pk2_ft0p05_topfric_TopMason", "#7C2D12", 36.0),
         ("friction 20 deg", "pushover_results_v5zup_pk2_ft0p05_topfr20_TopMason", "#C2410C", 20.0),
         ("friction 10 deg", "pushover_results_v5zup_pk2_ft0p05_topfr10_TopMason", "#F59E0B", 10.0),
         ("near-frictionless top joint (1 deg)", "pushover_results_v5zup_pk2_ft0p05_topfr1_TopMason", "#1D4ED8", 1.0)]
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
    for lab, fo, col, _ in CASES:
        for side in ("pos", "neg"):
            p = U.P(os.path.join(fo, "pushover_{}.csv".format(side)))
            if os.path.isfile(p) and os.path.getsize(p) > 0:
                data[(lab, side)] = U.read(p)
                top[(lab, side)] = f_top(p)
                m = U.metrics(data[(lab, side)])
                m["F_top_max_kN"] = round(float(np.max(top[(lab, side)][1])), 2)
                rows.append(dict(case=lab, side=side, **m))
            else:
                print("missing or empty: " + p)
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
            for key, _, col, _ in CASES:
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
        for key, _, col, _ in CASES:
            t = top.get((key, side))
            if t is not None:
                a.plot(t[0], t[1], color=col, lw=2.6, label=key)
        a.axhline(MU * N_TOP_KN, color="#6B7280", lw=1.4, ls=(0, (6, 3)), label="friction capacity, 36 deg (approx.)")
        for fdeg, col in ((20.0, "#C2410C"), (10.0, "#F59E0B"), (1.0, "#1D4ED8")):
            a.axhline(np.tan(np.radians(fdeg)) * N_TOP_KN, color=col, lw=1.2, ls=":",
                      label="friction capacity, {:g} deg (approx.)".format(fdeg))
        a.set_xlim(0, 80); a.set_ylim(0, 12)
        a.set_xlabel("|d| at 2.06 m (mm)", color=U.MUT); a.set_ylabel("|F_top| (kN)", color=U.MUT)
        a.set_title("Shear through the top joint ({} push)".format("positive" if sgn > 0 else "negative"),
                    loc="left", color=U.INK, fontsize=13)
    def merged(a1, a2):                                # one entry per label from both columns (a case may lack one side)
        hl = {}
        for a in (a1, a2):
            for h, l in zip(*a.get_legend_handles_labels()):
                hl.setdefault(l, h)
        order = ["DEM, " + c[0] for c in CASES]          # DEM cases in CASES order, then the rest as drawn
        keys = sorted(hl, key=lambda k: order.index(k) if k in order else len(order) + list(hl).index(k))
        return [hl[k] for k in keys], keys
    h, l = merged(ax[0, 0], ax[0, 1])                  # one legend for the curves, below the figure, off the data
    fig.legend(h, l, fontsize=10, loc="lower center", ncol=3, frameon=False)
    h, l = merged(ax[2, 0], ax[2, 1])                  # bottom panels: only the capacity lines (cases as above)
    keep = [i for i, k in enumerate(l) if k.startswith("friction capacity")]
    ax[2, 0].legend([h[i] for i in keep], [l[i] for i in keep], fontsize=9.5, loc="center right", bbox_to_anchor=(1.0, 0.6), frameon=False)
    for a in ax.flat:
        a.grid(color=U.GRID, lw=0.7); a.set_axisbelow(True)
        for sp in ("top", "right"): a.spines[sp].set_visible(False)
    fig.suptitle("pk2 f_t 0.05, rigid blocks, large strain: top joint glued / friction 36, 20, 10, 1 deg against US-1, US-2 and "
                 "the three-hinge model (force = |a| m_tot)", color=U.INK)
    fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(os.path.join(OUT, "fig_topfric_pushover.png"), dpi=130)
    plt.close(fig)
    peak_vs_friction(rows, env)
    print("-> " + OUT)


def peak_vs_friction(rows, env):
    """Peak pushover force against the top joint's friction angle, one marker per push direction; the glued top joint
    drawn as a line (it has no friction angle). Tests: the peak wall-only base shear of US-1 and US-2 (largest over the
    runs, per direction, from test_envelope_wall_only.csv) drawn as a band from the lower to the higher test."""
    fric = {lab: f for lab, _, _, f in CASES}
    sty = {"pos": dict(marker="o", color="#111827", label="DEM, positive push"),
           "neg": dict(marker="s", color="#6B7280", label="DEM, negative push")}
    tpk = {}
    for tname in ("US-1", "US-2"):
        for sgn in (1, -1):
            v = [float(r["F_wall_kN"]) for r in env if r["test"] == tname and int(r["sign"]) == sgn]
            if v:
                tpk[(tname, sgn)] = max(v)
    out = []
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    if tpk:
        lo, hi = min(tpk.values()), max(tpk.values())
        ax.axhspan(lo, hi, color="#9CA3AF", alpha=0.35, lw=0,
                   label="tests: peak wall-only base shear, US-1/US-2, both directions ({:.1f}-{:.1f} kN)".format(lo, hi))
    for side in ("pos", "neg"):
        pts = sorted((fric[r["case"]], r["F_peak_kN"]) for r in rows if r["side"] == side and fric[r["case"]] is not None)
        if pts:
            ax.plot(*zip(*pts), ls="-", lw=1.4, ms=7, **sty[side])
        g = [r["F_peak_kN"] for r in rows if r["side"] == side and fric[r["case"]] is None]
        if g:
            ax.axhline(g[0], color=sty[side]["color"], lw=1.0, ls=(0, (6, 3)),
                       label="glued top joint, {} push ({:.1f} kN)".format("positive" if side == "pos" else "negative", g[0]))
        for f, F in pts:
            out.append(dict(side=side, friction_deg=f, F_peak_kN=F))
    ax.set_xlim(0, 40); ax.set_ylim(0, 16); ax.set_xticks([0, 1, 10, 20, 30, 36, 40])
    ax.set_xlabel("top-joint friction angle (deg)", color=U.MUT); ax.set_ylabel("peak pushover force |F| (kN)", color=U.MUT)
    ax.set_title("Peak force against top-joint friction (no tension, no cohesion)", loc="left", color=U.INK, fontsize=13)
    ax.grid(color=U.GRID, lw=0.7); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.legend(fontsize=8.5, loc="lower right", frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_topfric_peak_vs_friction.png"), dpi=150)
    plt.close(fig)
    for k, v in sorted(tpk.items()):
        print("test peak wall-only base shear {} sign {:+d}: {:.2f} kN".format(k[0], k[1], v))


if __name__ == "__main__":
    main()
