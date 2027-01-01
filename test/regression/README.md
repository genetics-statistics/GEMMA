# Regression tests for fixed issues

    make regression-check                  # builds bin/gemma, runs every test_*.py
    GEMMA=/path/to/gemma python3 -B -m unittest discover -s test/regression -p 'test_*.py' -v

One module per issue (or group of issues with one cause), named `test_<issue>_<topic>.py`.
Fixtures are small synthetic data written by the test into a temporary directory
(`regress.bimbam_fixture`), so nothing is committed; `KEEP_REGRESS_OUTPUT=1` keeps them.
Each test is committed before its fix and fails on v0.98.5 (`ce5e778`); the PR records
that failure.

Memcheck tests (`test_bslmm_memcheck.py`) run only with `GEMMA_MEMCHECK=1` (valgrind from
PATH) or `GEMMA_MEMCHECK=/path/to/valgrind`, on a `-g` build; they take minutes.
