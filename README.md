# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Chapo1245/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-chapo124574/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Chapo1245/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-chapo124574/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb): factor batches of up to 128 integers below 2^62 into primes in pure Python, least CPU time wins.

## Approach

- Strip factors of two by bit trick, then every prime factor up to 499 with a single gcd against their primorial.
- Deterministic Miller-Rabin tiered by size (first 4/5/6 prime bases below the known strong-pseudoprime bounds, then the seven bases that decide every integer below 2^64).
- Exact perfect-square and perfect-cube splits.
- Pollard-Brent rho packed across numbers: lanes share one modulus (the product of the lane moduli), so one polynomial iteration advances every lane at once; a batch gcd detects collisions per lane and finished lanes drop out. After 3000 packed iterations, surviving large lanes get one Pollard p-1 attempt (exponent lcm(1..3000)) before rho resumes.

Deterministic, standard library only, single file `main.py`.
