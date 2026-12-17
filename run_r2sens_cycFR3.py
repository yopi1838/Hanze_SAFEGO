# -*- coding: ascii -*-
# run_r2sens_cycFR3.py -- Route 2 sensitivity, runs 22-25 (FR76) from Strategy F's save after run 21: joint Sd(T_bil) + Sd(T_eff), wave B with the record's cycles
# (see r2sens_jobs.py). One 3DEC session per variant; the variants can run at the same time.
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_r2sens_cycFR3.py'
VARIANT = "cycFR3"
exec(compile(open("r2sens_jobs.py").read(), "r2sens_jobs.py", "exec"))
