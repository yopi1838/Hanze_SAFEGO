# -*- coding: ascii -*-
"""
run_r2_TpTm_bil_zup.py -- Route 2, two waves (T_p / T_m, amplitudes fitted JOINTLY), wave B sized at T_bil, the period
of the EC8 Annex B (N2) bilinear idealisation of the pushover (T_EFF_DEF "bilinear", 9 Dec 2026).
    wave A : one cycle of table velocity at the record's T_p, sized to Sd(T1)    = s x Sd_record(T1)
    wave B : one cycle at the record's T_m,                   sized to Sd(T_bil) = s x Sd_record(T_bil)
    T_bil  : elastic-perfectly plastic idealisation of the mean +/- glued pushover up to d_m = d_u = 30 mm, equal energy:
             F_y* = peak force, d_y* = 2 (d_m - E_m / F_y*), T_bil = 2 pi sqrt(L d_y* / F_y*), L = 1200 kg (~0.172 s).
WHY: the secant period at d_u (0.360 s) belongs to the substitute-structure method, which needs a heavily damped spectrum;
read off the 5 % spectrum it over-drove HU12 runs 17-21 (1.9-2.5 x the tests) and FR76. N2 pairs the 5 % spectrum
with the period of the bilinear idealisation (equal-displacement rule). One fixed period from the pushover, no per-run
iteration (the per-run T* run was right for HU12 but not general). T_p / T_m, Sd(T1) unchanged.
Everything else as r2sep_TpTm_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05: glued pockets (zup_pk2_ft0p05), large strain,
1.5 % Maxwell, GATE "flag", target spectra at 5 %. FIT_MODE "joint" (9 Dec 2026): both amplitudes solved on the joined
signal so it meets Sd(T1) AND Sd(T_bil); one wave is dropped when the other already covers its target. With T_bil
next to T_p the separate fit overshot Sd(T_bil) by 28-50 % on every run (wave A adds to wave B); preflight band check:
HU12 input/record Sd 0.28-1.08 over 0.12-0.40 s (separate 0.40-1.40, secant T_eff 0.64-1.98); EC40 and FR76 become
wave A only, below the record beyond 0.25 s (FR76 0.91 at 0.30 s, was 1.77).

Runs route2_Tm_ihsan_full25_3dec_zup.py (needs its T_EFF_DEF option, 9 Dec 2026), patched in memory.
OUT_DIR (named by the driver): r2_TpTm_bil_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05   (joint fit: no 'sep')   (a stopped run resumes)

USAGE (Hanze_SAFEGO folder)
    check first, plain python:  PREFLIGHT_ONLY = True,  python run_r2_TpTm_bil_zup.py  -> OUT_DIR/r2tm_targets.csv
    3DEC 9:                     PREFLIGHT_ONLY = False, program call 'run_r2_TpTm_bil_zup.py'
"""
import os, re

# ============================ CONFIG =================================
PREFLIGHT_ONLY = False
BUILD       = "zup_pk2_ft0p05"
DAMP_PCT    = 1.5
PERIOD_A    = "Tp"
PERIOD_B    = "Tm"
FIT_MODE    = "joint"
GATE        = "flag"
DU_FIXED_MM = 30.0
T_EFF_DEF   = "bilinear"
# ======================================================================
DRIVER = "route2_Tm_ihsan_full25_3dec_zup.py"
TAG = "# [run_r2_TpTm_bil_zup]"


def set_last(src, name, val):
    hits = list(re.finditer(r"^{}[ \t]*=.*$".format(re.escape(name)), src, re.M))
    if not hits:
        raise RuntimeError("{}: no config line '{} = ...' (old driver? it needs T_EFF_DEF, 9 Dec 2026)".format(DRIVER, name))
    m = hits[-1]
    return src[:m.start()] + "{} = {!r}   {}".format(name, val, TAG) + src[m.end():]


with open(DRIVER) as f:
    _src = f.read()
for _k, _v in (("PREFLIGHT_ONLY", PREFLIGHT_ONLY), ("BUILD", BUILD), ("DAMP_PCT", DAMP_PCT), ("PERIOD_A", PERIOD_A),
               ("PERIOD_B", PERIOD_B), ("FIT_MODE", FIT_MODE), ("GATE", GATE), ("DU_FIXED_MM", DU_FIXED_MM),
               ("T_EFF_DEF", T_EFF_DEF)):
    _src = set_last(_src, _k, _v)
print("[run_r2_TpTm_bil_zup] {}: BUILD {}, {} % Maxwell, waves {} / {}, fit {}, d_u {} mm, T_eff {}, preflight {}".format(
    DRIVER, BUILD, DAMP_PCT, PERIOD_A, PERIOD_B, FIT_MODE, DU_FIXED_MM, T_EFF_DEF, PREFLIGHT_ONLY))
exec(compile(_src, "{} [TpTm T_bil]".format(DRIVER), "exec"), {"__name__": "__main__", "__file__": os.path.abspath(DRIVER)})
