# -*- coding: ascii -*-
# run_r2sens_bil.py -- Route 2 sensitivity, runs 17-25 (HU12 + FR76) from Strategy F's save after run 16 (f_t 0.05): variant "bil"
# (see r2sens_jobs.py). One 3DEC session per variant; the variants can run at the same time.
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_r2sens_bil.py'
VARIANT = "bil"
exec(compile(open("r2sens_jobs.py").read(), "r2sens_jobs.py", "exec"))
