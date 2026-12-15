# sigma-128-divisor-sum

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/oxrhein/sigma-128-divisor-sum/rank.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/oxrhein/sigma-128-divisor-sum/reward.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Sum of all positive divisors sigma(X) for up to 128 integers X < 2^62,
one test per run: reads `/input/<id>.in`, writes `/output/<id>.out`
(env `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override the folders).

Method: trial division by the primes below 1000, deterministic
Miller-Rabin (the seven bases proven below 2^64) for what is left,
Pollard-Brent with batch gcd and fresh constants on failure for stubborn
composites, then sigma as the product of (p^(e+1)-1)/(p-1). Exact integer
arithmetic throughout, duplicates cached.

Local check: all four public examples byte-exact (full 128-number example
in ~111 ms including interpreter start, cap 750 ms); brute-force verified
for every X up to 4999.
