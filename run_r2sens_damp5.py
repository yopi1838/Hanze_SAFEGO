# -*- coding: ascii -*-
# run_r2sens_damp5.py -- Route 2 sensitivity DIAGNOSTIC, HU12 runs 17-21 from Strategy F's save after run 16: variant "damp5"
# = baseline wave pair, 3DEC model with 5 % Maxwell damping (see r2sens_jobs.py). One 3DEC session; can run next to the other variants.
# 3DEC 9, Hanze_SAFEGO folder:  program call 'run_r2sens_damp5.py'
VARIANT = "damp5"
exec(compile(open("r2sens_jobs.py").read(), "r2sens_jobs.py", "exec"))
