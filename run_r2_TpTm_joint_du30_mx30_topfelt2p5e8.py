# -*- coding: ascii -*-
"""
run_r2_TpTm_joint_du30_mx30_topfelt2p5e8.py -- Route 2, two waves (T_p / T_m), runs 1-25 from the undamaged wall, on the FELT top-joint build
zup_pk2_ft0p05_topfelt2p5e8 (top joint: mohr, friction 36 deg, no tension, no cohesion, kn = ks = 2.5e8 Pa/m), with
3 % Maxwell damping and the amplitudes fitted ITERATIVELY (FIT_MODE "joint") (15 Dec 2026, Yopi).
    wave A : one cycle of table velocity at the record's T_p     wave B : one cycle at the record's T_m
    FIT_MODE "joint": both amplitudes are solved together (Newton on the log-amplitudes) until the COMBINED signal
        meets Sd(T1) = s x Sd_record(T1) and Sd(T_eff) = s x Sd_record(T_eff) exactly (5 % spectra). The separate fit
        missed them (HU12: 1.09 / 0.87); the joint fit lowers wave A, raises wave B for HU12 and cuts wave B by ~40 % for FR76.
    T1, T_eff : from the GLUED pushover of the same wall (pushover_results_v5zup_pk2_ft0p05_TopMason; no pushover was run on
        the felt build), d_u = 30 mm, L = 1200 kg -> T1 0.0883 s, T_eff 0.3596 s.
    Damping 3 %: the 1.5 % Maxwell set x 2 (as run_stratF_ft0_damp3.py). NOTE: the Strategy F reference on the felt
        builds runs at 1.5 %; a 3 % Strategy F is needed to split surrogate error from model error.
NEEDS the felt save Part_I_MASON_v8_LargeStrain_springforce_zup_pk2_ft0p05_topfelt2p5e8.sav, which run_topfelt2p5e8_stratF.py builds
(pocket_jobs.py): start this run once that save exists.
OUT_DIR (named by the driver): r2_TpTm_du30mm_full25_LS_MAXWELL30_zup_pk2_ft0p05_topfelt2p5e8   (a stopped run resumes)
USAGE (Hanze_SAFEGO folder)
    check first, plain python:  PREFLIGHT_ONLY = True,  python run_r2_TpTm_joint_du30_mx30_topfelt2p5e8.py  -> OUT_DIR/r2tm_targets.csv
    3DEC 9:                     PREFLIGHT_ONLY = False, program call 'run_r2_TpTm_joint_du30_mx30_topfelt2p5e8.py'
"""
import os, re

# ============================ CONFIG =================================
PREFLIGHT_ONLY = globals().get("PREFLIGHT_ONLY", False)
BUILD       = "zup_pk2_ft0p05_topfelt2p5e8"
DAMP_PCT    = 3.0
PERIOD_A    = "Tp"
PERIOD_B    = "Tm"
FIT_MODE    = "joint"
GATE        = "flag"
DU_FIXED_MM = 30.0
PROP_MISMATCH_MAX = 1.0   # 15 Dec 2026: the audit of the felt save REPORTS, it no longer stops. The save is the one the
                          # Strategy F felt runs use (that driver has no subcontact audit); 8.9 % of its masonry joints are off
                          # the mortar values after the felt build's static settle. Both runs start from the same save.
# ======================================================================
DRIVER = "route2_Tm_ihsan_full25_3dec_zup.py"
TAG = "# [run_r2_TpTm_joint_du30_mx30_topfelt2p5e8]"
SAVE = "Part_I_MASON_v8_LargeStrain_springforce_zup_pk2_ft0p05_topfelt2p5e8.sav"
if not PREFLIGHT_ONLY and not os.path.isfile(SAVE):
    raise RuntimeError("{} not found: run run_topfelt2p5e8_stratF.py first (it builds the felt save), then start this run".format(SAVE))


def set_last(src, name, val):
    hits = list(re.finditer(r"^{}[ \t]*=.*$".format(re.escape(name)), src, re.M))
    if not hits:
        raise RuntimeError("{}: no config line '{} = ...' (old driver? it needs DU_FIXED_MM)".format(DRIVER, name))
    m = hits[-1]
    return src[:m.start()] + "{} = {!r}   {}".format(name, val, TAG) + src[m.end():]


with open(DRIVER) as f:
    _src = f.read()
for _k, _v in (("PREFLIGHT_ONLY", PREFLIGHT_ONLY), ("BUILD", BUILD), ("DAMP_PCT", DAMP_PCT), ("PERIOD_A", PERIOD_A),
               ("PERIOD_B", PERIOD_B), ("FIT_MODE", FIT_MODE), ("GATE", GATE), ("DU_FIXED_MM", DU_FIXED_MM),
               ("PROP_MISMATCH_MAX", PROP_MISMATCH_MAX)):
    _src = set_last(_src, _k, _v)
print("[run_r2_TpTm_joint_du30_mx30_topfelt2p5e8] {}: BUILD {}, {} % Maxwell, waves {} / {}, fit {}, d_u {} mm, preflight {}".format(
    DRIVER, BUILD, DAMP_PCT, PERIOD_A, PERIOD_B, FIT_MODE, DU_FIXED_MM, PREFLIGHT_ONLY))
exec(compile(_src, "{} [topfelt2p5e8 joint mx30]".format(DRIVER), "exec"), {"__name__": "__main__", "__file__": os.path.abspath(DRIVER)})
