# -*- coding: ascii -*-
# run_topfr15_stratF.py -- pk2 f_t 0.05 rigid build, large strain, glued joist pockets, FELT-LIKE top joint
# (loading beam on the wall: mohr, friction 15 deg, no tension, no cohesion; 18 Dec 2026): JOB "stratF",
# Strategy F runs 1-25 (truncated records, 4 s tail) at 1.5 % Maxwell. Everything else as
# stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_tr (joist density unchanged), so the two runs differ only in the top joint.
# Why: between the glued joint (acts as glued down to ~24 deg: the glued pushover carries ~5.6 kN through the top under
# ~12.4 kN) and 10 deg (slides too far, FR76 displacement 1.23 x tests). 20 deg stayed near glued in the pushover
# (negative peak 12.2 kN; glued 13.7, 10 deg 8.4), so 15 deg (mu 0.27) is the in-between case. No pushover was run
# on it. Sensitivity, not a calibration: the felt between beam and wall is not characterised.
# Builds Part_I_MASON_v8_LargeStrain_springforce_zup_pk2_ft0p05_topfr15.sav from ANALYSIS_PART_I_MASON_zup_pk2_ft0p05_topfr15.dat
# on first use (pocket_jobs.py; it also rebuilds the zup_pk2_ft0p05 base save first if that is missing).
# Output: stratF_full_LS_MAXWELL15_zup_pk2_ft0p05_topfr15_tr/ (resumes from its own checkpoint if stopped).
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_topfr15_stratF.py'
POCKET = "topfr15"
JOB = "stratF"
DAMP_PCT = 1.5
exec(compile(open("pocket_jobs.py").read(), "pocket_jobs.py", "exec"))
