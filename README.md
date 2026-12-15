# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/toirant/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-repo/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/toirant/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-repo/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers (each between 2 and 2^62 - 1) into primes,
passing every hidden test under 0.75 seconds, with the lowest CPU
time winning.

## How it works

`main.py` reads the single `<id>.in` file in `/input` (line 1 is N,
then N integers) and writes N lines to `/output/<id>.out`, each line
holding one number's prime factors in non-decreasing order. It runs
as `python3 -P -s main.py`, standard library only.

Cheapest test first:

1. **Trial division** by every prime below 250, stripping the small
   factors most inputs carry and settling remainders below 250^2
   (measured faster on the public tests than dividing to 1000).
2. **Perfect square / cube checks**, so prime powers never reach
   Pollard's rho (which needs about sqrt(p) steps to split p^2).
3. **Deterministic Miller-Rabin** with base sets proven for their
   ranges — (2, 7, 61) below 4,759,123,141; (2, 3, 5, 7, 11) below
   2,152,302,898,747; and the seven bases that decide every integer
   below 2^64 — so strong pseudoprimes and Carmichael numbers are
   still judged composite.
4. **Pollard's rho with Brent's cycle search**, taking a gcd only
   every batch of steps (differences are multiplied together modulo
   n in between), to split the remaining hard semiprimes.

Repeated inputs are answered from a cache, and the rho start is
seeded deterministically from the number itself, so two runs write
identical bytes.

## Local check

The public examples (brief sample, edge cases, practice and full
128-number tests) all reproduce the reference output byte for byte.
For a local run outside the grader, point `INPUT_DIR` / `OUTPUT_DIR`
at directories holding the `.in` file; with neither set, the program
uses `/input` and `/output` as the grader mounts them.

## License

MIT — see [LICENSE](LICENSE).
