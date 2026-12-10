# Developer notes

## Job status for restarts

Consider recording a job's execution status in its input config. A restart could use
states such as `running`, `failed`, and `completed` to decide whether to resume a job
or leave an active calculation alone. The results file already records execution and
Hessian validation in `STORAGE_<jobname>.yaml` under `about_the_run.exit_code`.

## Test suite cost

The full suite is currently inexpensive enough to run together. A recent local run
passed all 66 tests in about two minutes. If runtime grows, consider splitting
the more thorough and expensive Psi4 calculations into a separate integration
suite. The ammonia restart and H₂ checkpoint regressions are candidates to revisit.
