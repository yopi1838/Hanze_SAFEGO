# -*- coding: ascii -*-
# run_r2sens_SdB070.py -- Route 2 sensitivity, HU12 runs 17-21 from Strategy F's save after run 16 (f_t 0.05): variant "SdB070"
# (see r2sens_jobs.py). One 3DEC session per variant; the four can run at the same time.
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_r2sens_SdB070.py'
VARIANT = "SdB070"
exec(compile(open("r2sens_jobs.py").read(), "r2sens_jobs.py", "exec"))
