# -*- coding: ascii -*-
# run_topfr10_stratF.py -- pk2 f_t 0.05 rigid build, large strain, glued joist pockets, FELT-LIKE top joint
# (loading beam on the wall: mohr, friction 10 deg, no tension, no cohesion; 11 Dec 2026): JOB "stratF",
# Strategy F runs 1-25 (truncated records, 4 s tail) at 1.5 % Maxwell. Everything else as
# stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr (joist density unchanged), so the two runs differ only in the top joint.
# Why: the 10 deg pushover peaks at 10.1 / 8.4 kN (glued 13.1 / 14.4 kN; tests 6.7-8.0 kN). Sensitivity, not a
# calibration: the felt between beam and wall is not characterised.
# Uses the save the topfr10 pushovers built (Part_I_MASON_v8_LargeStrain_springforce_zup_pk2_ft0p05_topfr10.sav);
# builds it from ANALYSIS_PART_I_MASON_zup_pk2_ft0p05_topfr10.dat first if it is missing (pocket_jobs.py).
# Output: stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_topfr10_tr/ (resumes from its own checkpoint if stopped).
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_topfr10_stratF.py'
POCKET = "topfr10"
JOB = "stratF"
DAMP_PCT = 1.5
exec(compile(open("pocket_jobs.py").read(), "pocket_jobs.py", "exec"))
