# -*- coding: ascii -*-
"""
run_stratF_zup_ft0p05_mx15_regen.py -- Strategy F, runs 1-21, glued f_t 0.05 build, 1.5 % Maxwell: the SAME case as
run_stratF_zup_ft0p05_mx15.py, rerun only to regenerate the per-run saves stratC_run_16.sav and stratC_run_21.sav that
the Route 2 sensitivity variants start from (r2sens_jobs.py), after the original saves were deleted (17 Dec 2026).
OUT_DIR: stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr_regen (a NEW folder; the original results folder is not touched).
The explicit solution is deterministic, so runs 1-21 should repeat the original peaks: compare strategy_C_log.csv of the
two folders before using the saves. Saves of runs 1-15 and 17-20 may be deleted afterwards (keep 16 and 21).

USAGE (3DEC 9, Hanze_SAFEGO folder):  program call 'run_stratF_zup_ft0p05_mx15_regen.py'
"""
import os, re

BASE = "run_stratF_zup.py"
TAG = "# [run_stratF_zup_ft0p05_mx15_regen]"


def set_last(src, name, val):
    hits = list(re.finditer(r"^{}[ \t]*=.*$".format(re.escape(name)), src, re.M))
    if not hits:
        raise RuntimeError("{}: no config line '{} = ...'".format(BASE, name))
    m = hits[-1]
    return src[:m.start()] + "{} = {!r}   {}".format(name, val, TAG) + src[m.end():]


def rep(src, old, new):
    if src.count(old) != 1:
        raise RuntimeError("{}: expected one '{}' (found {}) -- update this wrapper".format(BASE, old, src.count(old)))
    return src.replace(old, new)


with open(BASE) as f:
    _src = f.read()
for _k, _v in (("BUILD", "zup_pk2_ft0p05"), ("DAMP_PCT", 1.5), ("DRY_RUN", False)):
    _src = set_last(_src, _k, _v)
_src = rep(_src, 'OUT_DIR="stratF_full_LS_{}_{}_tr".format(_TAGR, BUILD),', 'OUT_DIR="stratF_full_LS_{}_{}_tr_regen".format(_TAGR, BUILD),')
_src = rep(_src, 'CASE_ID="F_LS_{}_{}_tr".format(_TAGR, BUILD),', 'CASE_ID="F_LS_{}_{}_tr_regen".format(_TAGR, BUILD),')
_src = rep(_src, '    RUN_TO=25,\n', '    RUN_TO=21,\n')
print("[run_stratF_zup_ft0p05_mx15_regen] Strategy F runs 1-21, glued f_t 0.05, 1.5 % -> stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr_regen")
exec(compile(_src, "{} [regen 1-21]".format(BASE), "exec"), {"__name__": "__main__", "__file__": os.path.abspath(BASE)})
