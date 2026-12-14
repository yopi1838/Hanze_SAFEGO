# -*- coding: ascii -*-
# run_r2sens_band.py -- Route 2 sensitivity, runs 17-25 (HU12 + FR76) from Strategy F's save after run 16: variant "band"
# = baseline T_p / T_m pair, then one common factor so the signal's log-mean Sd over T1..T_eff equals the record's (see r2sens_jobs.py).
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_r2sens_band.py'
VARIANT = "band"
exec(compile(open("r2sens_jobs.py").read(), "r2sens_jobs.py", "exec"))
