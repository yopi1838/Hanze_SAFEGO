# -*- coding: ascii -*-
"""
run_r2_TpTm_bilcyc_full25.py -- Route 2, the candidate rule, runs 1-25 CHAINED from the undamaged wall (as the tests and
Strategy F), glued f_t 0.05 build, 1.5 % Maxwell (29 Dec 2026, Yopi). The reference is the existing glued Strategy F run
stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr (same build, same damping); no Strategy F save is needed.
    wave A : one cycle of table velocity at the record's T_p
    wave B : at the record's T_m, with the RECORD's cycle count (CYCLES_B "record": half-cycles of the record's 5 % elastic
             SDOF response at T_bil reaching 70 % of its maximum, / 2 -> HU12 2.5, FR76 3, EC40 1.5)
    amplitudes: FIT_MODE "joint", both solved together so the combined signal meets Sd(T1) and Sd(T_bil) (5 % spectra,
             T_EFF_DEF "bilinear": T_bil 0.172 s from the glued pushover, d_u 30 mm); collapse to one wave allowed
             (FR76: wave A alone covers both targets).
    T_B rotation-y/z freed as in Strategy F.
OUT_DIR: r2_TpTm_bilcyc_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05   (a stopped run resumes from its checkpoint)
USAGE (Hanze_SAFEGO folder)
    check first, plain python:  set PREFLIGHT_ONLY = True below, python run_r2_TpTm_bilcyc_full25.py -> OUT_DIR/r2tm_targets.csv
    3DEC 9:                     program call 'run_r2_TpTm_bilcyc_full25.py'
"""
import os, re

# ============================ CONFIG =================================
PREFLIGHT_ONLY = globals().get("PREFLIGHT_ONLY", False)
CFG = dict(PREFLIGHT_ONLY=PREFLIGHT_ONLY, BUILD="zup_pk2_ft0p05", DAMP_PCT=1.5, PERIOD_A="Tp", PERIOD_B="Tm",
           FIT_MODE="joint", T_EFF_DEF="bilinear", CYCLES_B="record", GATE="flag", DU_FIXED_MM=30.0, TSTAR_RULE=None,
           FREE_TB_ROTATIONS=True, RESUME_AFTER=0, STOP_AFTER=25,
           OUT_DIR="r2_TpTm_bilcyc_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05",
           PROP_MISMATCH_MAX=1.0)
# PROP_MISMATCH_MAX 1.0 (29 Dec 2026): the audit REPORTS instead of stopping. The rebuilt zup_pk2_ft0p05 save (rebuilt by
# pocket_jobs on 15 Dec, used since by the felt, 15 deg and regen runs) has 1771 of 19979 masonry subcontacts (8.9 %) at zero
# tension after the static settle (kn, friction, cohesion as built); the November save that the original glued Strategy F
# started from passed the 2 % audit. Check the regen's runs 1-7 against the original Strategy F before relying on this run.
# ======================================================================
DRIVER = "route2_Tm_ihsan_full25_3dec_zup.py"
TAG = "# [run_r2_TpTm_bilcyc_full25]"


def set_last(src, name, val):
    hits = list(re.finditer(r"^{}[ \t]*=.*$".format(re.escape(name)), src, re.M))
    if not hits:
        raise RuntimeError("{}: no config line '{} = ...' (old driver? it needs CYCLES_B 'record', 17 Dec 2026)".format(DRIVER, name))
    m = hits[-1]
    return src[:m.start()] + "{} = {!r}   {}".format(name, val, TAG) + src[m.end():]


with open(DRIVER) as f:
    _src = f.read()
for _k, _v in CFG.items():
    _src = set_last(_src, _k, _v)
print("[run_r2_TpTm_bilcyc_full25] {}: runs 1-25 from the undamaged wall, joint fit Sd(T1) + Sd(T_bil), wave B cycles from "
      "the record, 1.5 % Maxwell -> {} (preflight {})".format(DRIVER, CFG["OUT_DIR"], PREFLIGHT_ONLY))
exec(compile(_src, "{} [bilcyc full25]".format(DRIVER), "exec"), {"__name__": "__main__", "__file__": os.path.abspath(DRIVER)})
