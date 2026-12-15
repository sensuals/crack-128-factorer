# crack-128-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sensuals/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/sensuals/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest Python factorer for up to 128 integers below 2^62, built for the
make.fun sprint. It reads the one input file in `/input`, writes each
number's prime factors in non-decreasing order to `/output`, and spends
its time where the numbers are hard: twos are peeled by bit tricks, odd
primes below 1000 are swept in primorial chunks with one gcd per chunk,
primality is decided by the seven-base Miller-Rabin set that is exact
below 2^64, squares are caught by integer square root, and the rest
falls to Pollard-Brent with batched gcd.

Built for make.fun.

## Run it

```sh
python3 -P -s main.py
```

Python 3.13, standard library only.
