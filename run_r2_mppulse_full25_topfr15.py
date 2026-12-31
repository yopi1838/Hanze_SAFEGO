# -*- coding: ascii -*-
"""
run_r2_mppulse_full25_topfr15.py -- Route 2 with ONE pulse per run (31 Dec 2026, Yopi): a Mavroeidis-Papageorgiou
velocity pulse whose period T_p, oscillation gamma, phase nu and amplitude A were fitted ONCE per record, offline, to the
record's 5 % displacement spectrum over 0.05-0.8 s (r2sens_postproc/mp_pulse_fit.csv, set "wide"); each run uses its
record's pulse times the run's scale. No wall period enters the signal (T1 / T_bil are only logged).
Model: the 15 deg friction top joint build (zup_pk2_ft0p05_topfr15), large strain, 1.5 % Maxwell, runs 1-25 CHAINED from
the undamaged wall; reference = stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_topfr15_tr (same build, same damping).
T_B rotation-y/z freed as in Strategy F. The masonry-joint audit reports instead of stopping (the rebuilt saves carry
8.9 % zero-tension joints after their static settle; the regen showed this changes nothing).
OUT_DIR: r2_mppulse_full25_LS_MAXWELL15_zup_pk2_ft0p05_topfr15   (a stopped run resumes from its checkpoint)
USAGE (Hanze_SAFEGO folder)
    check first, plain python:  set PREFLIGHT_ONLY = True below, python run_r2_mppulse_full25_topfr15.py
    3DEC 9:                     program call 'run_r2_mppulse_full25_topfr15.py'
"""
import os, re

PREFLIGHT_ONLY = globals().get("PREFLIGHT_ONLY", False)
MP_PARAMS = {   # (T_p s, gamma, nu rad, A m/s per unit scale), fit "wide" of 31 Dec 2026
    "HU12": (0.249114, 1.050000, 0.147001, 0.054552),
    "EC40": (0.641447, 1.050000, 1.066589, 0.481513),
    "FR76": (0.500097, 1.050000, 1.164046, 0.351513),
}
CFG = dict(PREFLIGHT_ONLY=PREFLIGHT_ONLY, BUILD="zup_pk2_ft0p05_topfr15", DAMP_PCT=1.5, SIGNAL="mp_pulse", MP_PARAMS=MP_PARAMS,
           T_EFF_DEF="bilinear", GATE="flag", DU_FIXED_MM=30.0, TSTAR_RULE=None, FREE_TB_ROTATIONS=True,
           RESUME_AFTER=0, STOP_AFTER=25, PROP_MISMATCH_MAX=1.0,
           OUT_DIR="r2_mppulse_full25_LS_MAXWELL15_zup_pk2_ft0p05_topfr15")
DRIVER = "route2_Tm_ihsan_full25_3dec_zup.py"
TAG = "# [run_r2_mppulse_full25_topfr15]"
SAVE = "Part_I_MASON_v8_LargeStrain_springforce_zup_pk2_ft0p05_topfr15.sav"
if not PREFLIGHT_ONLY and not os.path.isfile(SAVE):
    raise RuntimeError("{} not found: run run_topfr15_stratF.py first (it builds the 15 deg save)".format(SAVE))


def set_last(src, name, val):
    hits = list(re.finditer(r"^{}[ \t]*=.*$".format(re.escape(name)), src, re.M))
    if not hits:
        raise RuntimeError("{}: no config line '{} = ...' (old driver? it needs SIGNAL 'mp_pulse', 31 Dec 2026)".format(DRIVER, name))
    m = hits[-1]
    return src[:m.start()] + "{} = {!r}   {}".format(name, val, TAG) + src[m.end():]


with open(DRIVER) as f:
    _src = f.read()
for _k, _v in CFG.items():
    _src = set_last(_src, _k, _v)
print("[run_r2_mppulse_full25_topfr15] {}: one MP pulse per run, 15 deg top joint, 1.5 % Maxwell, runs 1-25 -> {} (preflight {})".format(
    DRIVER, CFG["OUT_DIR"], PREFLIGHT_ONLY))
exec(compile(_src, "{} [mp pulse full25 topfr15]".format(DRIVER), "exec"), {"__name__": "__main__", "__file__": os.path.abspath(DRIVER)})
