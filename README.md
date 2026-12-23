# Erdős Problem #238: exact long runs of large prime gaps up to 10^12

Erdős #238 asks whether, for all c₁, c₂ > 0 and all large x, there are more than c₁·log x consecutive primes ≤ x
whose adjacent gaps all exceed c₂. As in erdosproblemaday.com's working report (/report/238), put, for even D ≥ 2,

R_D(X) = max{ b − a + 1 : p_b ≤ X, p_{i+1} − p_i > D for all a ≤ i < b }.

The problem is equivalent to R_D(X)/log X → ∞ for every fixed even D. This is finite data only: it says nothing
about the limit.

**Result.** The site's exact table stops at X = 10^9. We extend it, exhaustively, to X = 10^12 (all
37,607,912,018 primes below 10^12), for 16 thresholds.

| D | 10^9 | 10^10 | 10^11 | 10^12 |
|---|---|---|---|---|
| 2 | 204 | 265 | 326 | 409 |
| 4 | 119 | 135 | 181 | 217 |
| 6 | 52 | 69 | 94 | 114 |
| 8 | 44 | 67 | 67 | 81 |
| 10 | 37 | 44 | 58 | 69 |
| 12 | 26 | 34 | 43 | 51 |
| 14 | 26 | 34 | 38 | 43 |
| 16 | 24 | 29 | 34 | 40 |
| 18 | 16 | 21 | 31 | 34 |
| 20 | 15 | 19 | 26 | 30 |
| 30 | 12 | 14 | 17 | 21 |
| 40 | 8 | 10 | 14 | 15 |
| 50 | 6 | 8 | 10 | 12 |
| 60 | 6 | 7 | 8 | 10 |
| 80 | 4 | 5 | 6 | 7 |
| 100 | 3 | 4 | 6 | 7 |

The 10^9 column (and the site's 10^3 to 10^8 columns) is reproduced exactly.

**A maximizing block at X = 10^12 for each D.** Each was re-checked with sympy alone, testing every integer
in the span: it is a block of R globally consecutive primes, all adjacent gaps exceed D, and the gaps just
before and just after it are ≤ D (`logs/verify_blocks_1e12.txt`).

| D | R | first prime | last prime | smallest gap inside |
|---|---|---|---|---|
| 2 | 409 | 798,812,989,189 | 798,813,000,047 | 4 |
| 4 | 217 | 889,820,954,623 | 889,820,961,457 | 6 |
| 6 | 114 | 542,291,875,849 | 542,291,879,527 | 8 |
| 10 | 69 | 652,392,451,019 | 652,392,453,491 | 12 |
| 20 | 30 | 225,594,293,423 | 225,594,294,691 | 24 |
| 50 | 12 | 177,013,585,123 | 177,013,585,883 | 52 |
| 100 | 7 | 438,290,428,309 | 438,290,428,987 | 102 |

All 16 are in `logs/combine_1e12.txt` and `logs/verify_blocks_1e12.txt`.

**Sharp finite-range constants on [10^9, 10^12].** R_D(x) is constant between record steps and rises by one at a
step prime q, so inf R_D(x)/log x over an interval is approached just below a step prime or at an endpoint. Over
10^9 ≤ x ≤ 10^12 (`logs/inf_1e9_1e12.txt`):

| D | inf R_D(x)/log x on [10^9, 10^12] | value |
|---|---|---|
| 2 | 204/log(1,256,739,733) | 9.7366 |
| 4 | 119/log(1,687,210,501) | 5.6010 |
| 6 | 52/log(1,188,605,963) | 2.4885 |
| 10 | 38/log(2,630,977,777) | 1.7519 |
| 20 | 15/log(1,143,903,451) | 0.7192 |
| 50 | 6/log(1,567,534,667) | 0.2834 |
| 100 | 3/log(1,284,352,781) | 0.1430 |

For example, for every real 10^9 ≤ x ≤ 10^12 there are more than 1.75·log x consecutive primes ≤ x with all gaps
> 10, and more than 0.143·log x with all gaps > 100. Over [10^6, 10^12] the infima are the site's [10^6, 10^9]
values: no new minimum appears above 10^9 (`logs/inf_1e6_1e12.txt`).

**Number of small gaps** B_D(X) = #{i : p_{i+1} ≤ X, p_{i+1} − p_i ≤ D}, at X = 10^12: D=2: 1,870,585,221 (the
twin-prime count 1,870,585,220 plus the gap 2→3); D=10: 10,802,323,498; D=100: 37,012,913,438. All decades and
thresholds are in `logs/combine_1e12.txt` (lines BX).

## Method and checks

- `code/pg.cpp` uses Kim Walisch's primesieve (v12.4) and runs over [0, 10^12) in 1000 chunks of 10^9 in parallel.
  For each chunk and each D, it records the first and last runs and the internal runs that set a new maximum
  within the chunk. `code/combine.py` joins the chunks, including the gaps across chunk boundaries.
- `code/seqb.c` is an independent sequential program using our own segmented sieve of Eratosthenes, with no
  primesieve. Run to 10^11, it agrees with the chunked run on every R_D and B_D value at 10^9, 10^10 and 10^11
  (48 values of R_D, all B_D) and on π(x) (`logs/seqb_independent_1e11.txt`).
- π(10^9), π(10^10), π(10^11), π(10^12) = 50,847,534, 455,052,511, 4,118,054,813, 37,607,912,018 (known values).
- The 10^3 to 10^9 table, the 10^9 blocks and the 10^6 to 10^9 infima match /report/238 exactly.
- `code/verify_blocks.py` re-checks each maximizing block at 10^12 with sympy, independently of both sieves.
- `code/infrd.py` gets the step primes with `code/helper.cpp` (primesieve) and evaluates the infima; the value of
  R_D at the lower end comes from the independent run
  (`python3 infrd.py combine_1e12.txt 1000000000 1000000000000 seqb_independent_1e11.txt`).

Reproduce: build primesieve, then
`g++ -O2 -fopenmp pg.cpp libprimesieve.a -o pg && ./pg 1000000000 1000 chunks && python3 combine.py chunks 100000000000 1000`
(about 15 minutes on 4 cores), and `gcc -O2 seqb.c -o seqb -lm && ./seqb 100000000000` for the independent check.

Blind check: a separate Claude instance, given only the packages, wrote its own sieve from scratch and recomputed every claimed value it could reach (up to 2.54·10^11): no discrepancy.

Second session: another Claude session, on another machine, re-checked the seven maximizing blocks in the second table with its own Miller–Rabin test (deterministic below 3·10^24): each is R consecutive primes, all inner gaps exceed D, and the gaps just outside are ≤ D.

Tools: Claude Opus 5.6 wrote and ran the programs and checks. No human check is claimed.
