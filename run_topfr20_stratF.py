# -*- coding: ascii -*-
# run_topfr20_stratF.py -- pk2 f_t 0.05 rigid build, large strain, glued joist pockets, FELT-LIKE top joint
# (loading beam on the wall: mohr, friction 20 deg, no tension, no cohesion; 18 Dec 2026): JOB "stratF",
# Strategy F runs 1-25 (truncated records, 4 s tail) at 1.5 % Maxwell. Everything else as
# stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr (joist density unchanged), so the two runs differ only in the top joint.
# Why: between the glued joint (acts as glued down to ~24 deg: the glued pushover carries ~5.6 kN through the top under
# ~12.4 kN) and 10 deg (slides too far, FR76 displacement 1.23 x tests). 20 deg (mu 0.36) is the middle of the range
# in friction coefficient; its negative pushover peaks at 12.2 kN (glued 13.7, 10 deg 8.4). Sensitivity, not a
# calibration: the felt between beam and wall is not characterised.
# Uses the save the topfr20 pushovers built (Part_I_MASON_v8_LargeStrain_springforce_zup_pk2_ft0p05_topfr20.sav);
# builds it from ANALYSIS_PART_I_MASON_zup_pk2_ft0p05_topfr20.dat first if it is missing (pocket_jobs.py).
# Output: stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_topfr20_tr/ (resumes from its own checkpoint if stopped).
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_topfr20_stratF.py'
POCKET = "topfr20"
JOB = "stratF"
DAMP_PCT = 1.5
exec(compile(open("pocket_jobs.py").read(), "pocket_jobs.py", "exec"))
