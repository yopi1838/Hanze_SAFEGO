# -*- coding: ascii -*-
# run_topfric_push_neg.py -- pk2 f_t 0.05 rigid build, large strain, glued joist pockets, FRICTION-ONLY top joint
# (loading beam on the wall: mohr, no tension, no cohesion; 7 Dec 2026): JOB "push-".
# One 3DEC session per direction; both can run at the same time (pocket_jobs.py: the first builds the save from
# ANALYSIS_PART_I_MASON_zup_pk2_ft0p05_topfric.dat, the other waits).
# Output: pushover_results_v5zup_pk2_ft0p05_topfric_TopMason/pushover_neg.csv
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_topfric_push_neg.py'
POCKET = "topfric"
JOB = "push-"
exec(compile(open("pocket_jobs.py").read(), "pocket_jobs.py", "exec"))
