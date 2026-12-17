# -*- coding: ascii -*-
# run_r2sens_cycHU.py -- Route 2 sensitivity, runs 17-21 (HU12) from Strategy F's save after run 16: joint Sd(T1) + Sd(T_bil), wave B with the record's cycles
# (see r2sens_jobs.py). One 3DEC session per variant; the variants can run at the same time.
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_r2sens_cycHU.py'
VARIANT = "cycHU"
exec(compile(open("r2sens_jobs.py").read(), "r2sens_jobs.py", "exec"))
