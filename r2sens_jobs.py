# -*- coding: ascii -*-
"""
r2sens_jobs.py -- sensitivity of Route 2 (T_p / T_m, d_u 30 mm, 1.5 % Maxwell) to wave B's PERIOD and AMPLITUDE, on a
single record: HU12 runs 17-21, where the surrogate departs from the record (7 Dec 2026, meeting with Ihsan and Eleni).
Not called directly: the wrappers set VARIANT and exec this file; each variant runs in its own 3DEC session.

    run_r2sens_base.py     wave B as the baseline (T_m, Sd(T_eff)): the reference from the same start state
    run_r2sens_Tm070.py    wave B period  = 0.7 x T_m   (0.146 s for HU12), sized to Sd(T_eff) as before
    run_r2sens_Tm130.py    wave B period  = 1.3 x T_m   (0.271 s)
    run_r2sens_SdB070.py   wave B target  = 0.7 x s x Sd_record(T_eff), period T_m
    run_r2sens_SdB130.py   wave B target  = 1.3 x s x Sd_record(T_eff), period T_m
    run_r2sens_bil.py      wave B target  = Sd(T_bil) (EC8 N2 bilinear, 0.172 s), JOINT fit, runs 17-25 (10 Dec 2026)
    run_r2sens_cycHU.py    as "bil" (joint fit, Sd(T1) + Sd(T_bil)) but wave B has the RECORD's cycle count (2.5 for HU12),
                           both waves kept; runs 17-21 from Strategy F run 16 (17 Dec 2026)
    run_r2sens_cycFR1.py   FR76 runs 22-25 from Strategy F run 21: joint fit, wave A -> Sd(T_bil), wave B -> Sd(T_eff secant),
                           wave B 1 cycle, both waves kept (17 Dec 2026)
    run_r2sens_cycFR3.py   as cycFR1 with the record's cycle count for wave B (3 for FR76)
Everything else as the baseline r2sep_TpTm_du30mm_full25_LS_MAXWELL15_zup_pk2_ft0p05 (glued f_t 0.05 build, large strain,
1.5 % Maxwell, wave A at T_p sized to Sd(T1), FIT_MODE "separate", GATE "flag", d_u 30 mm -> T_eff 0.3596 s).
START STATE (changed 7 Dec 2026): STRATEGY F's save after run 16 on the same build (f_t 0.05 MPa, glued, 1.5 % Maxwell,
stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr/stratC_run_16.sav), so every variant and the record (Strategy F runs 17-21)
start from the SAME wall: the comparison is surrogate vs record, run by run. T_B's rotation-y/z are freed as in
Strategy F (FREE_TB_ROTATIONS True). runs 17-21 (HU12 x 4.0 ... 6.0) are computed. Changing T_m by 30 % changes the amplitude wave B needs to
keep its Sd(T_eff) target; changing the target changes only the amplitude.
OUT_DIR: r2sens_TpTm_du30mm_<variant>_fromSF16_r17to21_LS_MAXWELL15_zup_pk2_ft0p05   (resumes from its own checkpoint)
Needs route2_Tm_ihsan_full25_3dec_zup.py with PERIOD_B_FACTOR / TARGET_B_FACTOR (7 Dec 2026) and the Strategy F save
stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr/stratC_run_16.sav (on the workstation).
"""
import os, re

SF_DIRS = ["stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr",         # the original Strategy F run (its saves were deleted 17 Dec)
           "stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr_regen"]   # the same case rerun to run 21 (run_stratF_zup_ft0p05_mx15_regen.py)
def sf_save(n):
    """Strategy F's save after run n: the first folder of SF_DIRS that holds it (the original's path if none does)"""
    for d in SF_DIRS:
        p = "{}/stratC_run_{:02d}.sav".format(d, n)
        if os.path.isfile(p):
            return p
    return "{}/stratC_run_{:02d}.sav".format(SF_DIRS[0], n)

VARIANTS = {"base": (1.0, 1.0), "Tm070": (0.7, 1.0), "Tm130": (1.3, 1.0), "SdB070": (1.0, 0.7), "SdB130": (1.0, 1.3),
            "bil": (1.0, 1.0), "damp5": (1.0, 1.0), "band": (1.0, 1.0),
            "cycHU": (1.0, 1.0), "cycFR1": (1.0, 1.0), "cycFR3": (1.0, 1.0)}
# "bil" (10 Dec 2026): wave B at T_m sized to Sd(T_bil), the EC8 N2 equal-energy bilinear period of the mean glued
# pushover (0.172 s), both waves fitted JOINTLY (run_r2_TpTm_bil_zup.py, preflight r2bil_preflight/), and continued to
# run 25 so FR76 (runs 22-25, where the joint fit drops wave B) is tested from the same Strategy F state.
# "damp5" (14 Dec 2026): DIAGNOSTIC. The baseline wave pair (no factor), but the 3DEC model carries the 5 % Maxwell set
# instead of 1.5 %, i.e. the damping of the 5 % SDOF that sized the signals (XI 0.05). Tests whether the baseline's
# overshoot (displacement ~1.5 x tests, runs 17-21) is a damping mismatch SDOF(5 %) vs 3DEC(1.5 %) amplified by the narrowband sine.
# Not a Strategy F-consistent model (Strategy F is 1.5 %): compare with "base" from the same start state.
EXTRA = {"bil": dict(T_EFF_DEF="bilinear", FIT_MODE="joint", STOP_AFTER=25),
         "damp5": dict(DAMP_PCT=5.0),
         "band": dict(SIZE_MODE="band", STOP_AFTER=25),
         "cycHU": dict(T_EFF_DEF="bilinear", FIT_MODE="joint", CYCLES_B="record", STOP_AFTER=21),   # collapse allowed (as "bil")
         "cycFR1": dict(T_EFF_DEF="bilinear", FIT_MODE="joint", SIZE_AT="TB_Tsec", CYCLES_B=1, FORCE_TWO_WAVES=True,
                        RESUME_AFTER=21, RESUME_SAVE=sf_save(21), STOP_AFTER=25),
         "cycFR3": dict(T_EFF_DEF="bilinear", FIT_MODE="joint", SIZE_AT="TB_Tsec", CYCLES_B="record", FORCE_TWO_WAVES=True,
                        RESUME_AFTER=21, RESUME_SAVE=sf_save(21), STOP_AFTER=25)}
# "cyc*" (17 Dec 2026): does wave B's CYCLE COUNT close the gap at equal elastic demand? Each pair has the same Sd targets and
# differs only in wave B's cycles: cycHU vs "bil" (HU12, Sd(T1) + Sd(T_bil)); cycFR3 vs cycFR1 (FR76, Sd(T_bil) + Sd(T_eff):
# FR76 cannot meet Sd(T1) + Sd(T_bil) with two positive waves at T_p / T_m). FR76 starts from Strategy F's save after run 21,
# so it does not inherit the HU12 surrogate runs' damage. Cycle count: half-cycles of the record's 5 % SDOF response at T_bil
# reaching 70 % of its maximum, / 2 (driver CYCLES_B "record").
# "band" (14 Dec 2026): the baseline pair (T_p / T_m, separate fit to Sd(T1), Sd(T_eff)), then the whole signal scaled
# by one factor so its log-mean 5 % Sd over T1..T_eff equals the record's (driver SIZE_MODE "band"); runs 17-25 (HU12 + FR76).
VARIANT = globals().get("VARIANT")
PREFLIGHT_ONLY = globals().get("PREFLIGHT_ONLY", False)
if VARIANT not in VARIANTS:
    raise RuntimeError("r2sens_jobs.py: VARIANT must be one of {} (got {!r})".format(sorted(VARIANTS), VARIANT))
START_SAVE = sf_save(16)
CFG = dict(PREFLIGHT_ONLY=PREFLIGHT_ONLY, BUILD="zup_pk2_ft0p05", DAMP_PCT=1.5, PERIOD_A="Tp", PERIOD_B="Tm",
           FIT_MODE="separate", GATE="flag", DU_FIXED_MM=30.0, TSTAR_RULE=None,
           PERIOD_B_FACTOR=VARIANTS[VARIANT][0], TARGET_B_FACTOR=VARIANTS[VARIANT][1],
           RESUME_AFTER=16, RESUME_SAVE=START_SAVE, STOP_AFTER=21, FREE_TB_ROTATIONS=True)
CFG.update(EXTRA.get(VARIANT, {}))
CFG["OUT_DIR"] = "r2sens_TpTm_du30mm_{}_fromSF{}_r{}to{}_LS_MAXWELL{:02d}_zup_pk2_ft0p05".format(
    VARIANT, CFG["RESUME_AFTER"], CFG["RESUME_AFTER"] + 1, CFG["STOP_AFTER"], int(round(10 * CFG["DAMP_PCT"])))
DRIVER = "route2_Tm_ihsan_full25_3dec_zup.py"
TAG = "# [r2sens {}]".format(VARIANT)


def set_last(src, name, val):
    hits = list(re.finditer(r"^{}[ \t]*=.*$".format(re.escape(name)), src, re.M))
    if not hits:
        raise RuntimeError("{}: no config line '{} = ...' (old driver? it needs PERIOD_B_FACTOR / TARGET_B_FACTOR)".format(DRIVER, name))
    m = hits[-1]
    return src[:m.start()] + "{} = {!r}   {}".format(name, val, TAG) + src[m.end():]


if not PREFLIGHT_ONLY and not os.path.isfile(CFG["RESUME_SAVE"]):
    raise RuntimeError("Strategy F save not found: {} (run on the workstation that holds the Strategy F run)".format(CFG["RESUME_SAVE"]))
with open(DRIVER) as f:
    _src = f.read()
for _k, _v in CFG.items():
    _src = set_last(_src, _k, _v)
print("[r2sens {}] wave B period x{}, target x{}, T_eff {}, fit {}; runs 17-{} from {} -> {}".format(
    VARIANT, CFG["PERIOD_B_FACTOR"], CFG["TARGET_B_FACTOR"], CFG.get("T_EFF_DEF", "secant"), CFG["FIT_MODE"],
    CFG["STOP_AFTER"], CFG["RESUME_SAVE"], CFG["OUT_DIR"]))
exec(compile(_src, "{} [sens {}]".format(DRIVER, VARIANT), "exec"), {"__name__": "__main__", "__file__": os.path.abspath(DRIVER)})
