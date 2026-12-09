# -*- coding: ascii -*-
# run_topfr20_push_pos.py -- pk2 f_t 0.05 rigid build, large strain, glued joist pockets, FELT-LIKE top joint
# (loading beam on the wall: mohr, friction 20 deg, no tension, no cohesion; 9 Dec 2026): JOB "push+".
# One 3DEC session per direction; both can run at the same time (pocket_jobs.py: the first builds the save from
# ANALYSIS_PART_I_MASON_zup_pk2_ft0p05_topfr20.dat, the other waits).
# Output: pushover_results_v5zup_pk2_ft0p05_topfr20_TopMason/pushover_pos.csv
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_topfr20_push_pos.py'
POCKET = "topfr20"
JOB = "push+"
exec(compile(open("pocket_jobs.py").read(), "pocket_jobs.py", "exec"))
