# -*- coding: ascii -*-
# run_topfelt2p5e7_stratF.py -- pk2 f_t 0.05 rigid build, large strain, glued joist pockets, COMPLIANT ("felt") top joint
# (loading beam on the wall: mohr, friction 36 deg, no tension, no cohesion, kn = ks = 2.5e7 Pa/m; 15 Dec 2026):
# JOB "stratF", Strategy F runs 1-25 (truncated records, 4 s tail) at 1.5 % Maxwell. Everything else as
# stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr (glued) and _topfr10_tr, so the runs differ only in the top joint.
# Why: Ihsan's rotation incompatibility between beam and wall -- the top joint should give elastically (felt), not glue
# (glued: force overpredicted) nor slide (10 deg: drift). Sensitivity, not a calibration: the felt is not characterised.
# No pushover (15 Dec 2026, Yopi): Strategy F directly. Builds the save from ANALYSIS_PART_I_MASON_zup_pk2_ft0p05_topfelt2p5e7.dat
# first if it is missing (pocket_jobs.py). Output: stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_topfelt2p5e7_tr/ (resumes from its checkpoint).
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_topfelt2p5e7_stratF.py'
POCKET = "topfelt2p5e7"
JOB = "stratF"
DAMP_PCT = 1.5
exec(compile(open("pocket_jobs.py").read(), "pocket_jobs.py", "exec"))
