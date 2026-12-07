# -*- coding: ascii -*-
"""
run_r2sep_TpTm_dstar_zup.py -- Route 2, two waves (T_p / T_m, each fitted on its own), wave B sized at the period that
FOLLOWS EACH RUN'S DEMAND (TSTAR_RULE "demand_secant", 7 Dec 2026), capped at d_u = 30 mm.
    wave A : one cycle of table velocity at the record's T_p, sized to Sd(T1)  = s x Sd_record(T1)
    wave B : one cycle at the record's T_m,                   sized to Sd(T*)  = s x Sd_record(T*)
    T*     : per run, where s x Sd_record(T) = d on the pushover's secant period T_sec(d) = 2 pi sqrt(L d / F(d))
             (mean +/- glued pushover, L = 1200 kg); T* <= T_eff = 0.3596 s (d_u 30 mm); T* <= 1.10 T1 -> wave A only.
WHY: with the fixed T_eff every run was sized as if it reached d_u = 30 mm. Under the record the wall stays at 0.10-0.20 s
until run 21 (fig_period_elongation.py); the fixed anchor over-drove HU12 runs 17-21 (2.4 x Strategy F) and FR76 runs
22-24 (4.8 x). The periods of the waves still follow the record (T_p, T_m); only the amplitude anchor of wave B moves.
Everything else as r2sep_TpTm_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05: glued pockets (zup_pk2_ft0p05), large strain,
1.5 % Maxwell, T1 from the same pushover, FIT_MODE "separate", GATE "flag", target spectra at 5 %.

Runs route2_Tm_ihsan_full25_3dec_zup.py (needs its TSTAR_RULE option, 7 Dec 2026), patched in memory.
OUT_DIR (named by the driver): r2sep_TpTm_dstar_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05   (a stopped run resumes)

USAGE (Hanze_SAFEGO folder)
    check first, plain python:  PREFLIGHT_ONLY = True,  python run_r2sep_TpTm_dstar_zup.py  -> OUT_DIR/r2tm_targets.csv
    3DEC 9:                     PREFLIGHT_ONLY = False, program call 'run_r2sep_TpTm_dstar_zup.py'
Post-processing: postprocess_r2_full25.py --runs "TpTm T*=r2sep_TpTm_dstar_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05"
"""
import os, re

# ============================ CONFIG =================================
PREFLIGHT_ONLY = False
BUILD       = "zup_pk2_ft0p05"
DAMP_PCT    = 1.5
PERIOD_A    = "Tp"
PERIOD_B    = "Tm"
FIT_MODE    = "separate"
GATE        = "flag"
DU_FIXED_MM = 30.0
TSTAR_RULE  = "demand_secant"
# ======================================================================
DRIVER = "route2_Tm_ihsan_full25_3dec_zup.py"
TAG = "# [run_r2sep_TpTm_dstar_zup]"


def set_last(src, name, val):
    hits = list(re.finditer(r"^{}[ \t]*=.*$".format(re.escape(name)), src, re.M))
    if not hits:
        raise RuntimeError("{}: no config line '{} = ...' (old driver? it needs TSTAR_RULE, 7 Dec 2026)".format(DRIVER, name))
    m = hits[-1]
    return src[:m.start()] + "{} = {!r}   {}".format(name, val, TAG) + src[m.end():]


with open(DRIVER) as f:
    _src = f.read()
for _k, _v in (("PREFLIGHT_ONLY", PREFLIGHT_ONLY), ("BUILD", BUILD), ("DAMP_PCT", DAMP_PCT), ("PERIOD_A", PERIOD_A),
               ("PERIOD_B", PERIOD_B), ("FIT_MODE", FIT_MODE), ("GATE", GATE), ("DU_FIXED_MM", DU_FIXED_MM),
               ("TSTAR_RULE", TSTAR_RULE)):
    _src = set_last(_src, _k, _v)
print("[run_r2sep_TpTm_dstar_zup] {}: BUILD {}, {} % Maxwell, waves {} / {}, fit {}, d_u {} mm, T* {}, preflight {}".format(
    DRIVER, BUILD, DAMP_PCT, PERIOD_A, PERIOD_B, FIT_MODE, DU_FIXED_MM, TSTAR_RULE, PREFLIGHT_ONLY))
exec(compile(_src, "{} [TpTm T*]".format(DRIVER), "exec"), {"__name__": "__main__", "__file__": os.path.abspath(DRIVER)})
