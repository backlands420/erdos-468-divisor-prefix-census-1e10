# Erdős #468: exact census of new divisor prefix sums up to 10^10

Partial, computational result. The questions of #468 (size of the debut sets, f(N) = o(N)) are not settled here.

For n ≥ 2 let D_n be the set of prefix sums of the divisors > 1 of n in increasing order, and
a(n) = |D_n \ ∪_{m<n} D_m| (OEIS A387502). We computed a(n) exactly for every n ≤ 10^10.

## Results

| x | U(x) = Σ a(n) | #{n ≤ x : a(n) = 0} (a(1) counted) | max a(n) |
|---:|---:|---:|---:|
| 10^6 | 811,945 | 532,169 | 32 |
| 10^7 | 7,969,334 | 5,425,168 | 39 |
| 10^8 | 78,543,929 | 54,987,469 | 57 |
| 10^9 | 776,649,757 | 555,640,762 | 68 |
| **10^10** | **7,695,812,888** | **5,602,592,417** | **93** |

Records above 10^9: a(1,396,755,360) = 73 and a(2,327,925,600) = 81 (both also found by rolottr up to 4·10^9), and the
new records **a(6,983,776,800) = 88** and **a(9,037,828,800) = 93** (9,037,828,800 = 2^6·3^3·5^2·7·11^2·13·19).
The full record list with every debut sum, and the histogram of a(n) up to 10^10, are in `results/deb468_1e10.txt`.
FNV-1a-64 of the bytes a(1), …, a(10^10) (capped at 255): `1b6cfcb852c0f165`; for the 10^9 prefix: `221ebdda81154ebc`.

## Method and checks
- `src/deb468.c` (OpenMP): segmented divisor sweep (small divisors d in increasing order, then n/d in reverse, so no
  sorting); all prefix sums tested in increasing n against one bitset over [1, 6·10^10] (the bound is asserted).
  Output: `results/deb468_1e10.txt`.
- `checks/reviewer/a468.c`, written blind by another Claude instance: segmented factorisation, merged sorted divisor
  lists, its own bitset. `a468_u64.c` is the same program with its remainder arrays widened from 32 to 64 bits (the
  only change, needed above 2^32). It reproduces U, zeros, max and the FNV hash at every checkpoint 10^6 … 10^10
  (`results/a468_1e10.txt`, about 107 minutes on one core, `results/time_a468.txt`).
- `checks/chk468.c`: the independent checker used for the earlier 10^9 run.
- The 10^9 totals agree with jartox11's verified census (erdosproblemaday.com submission ty4w37).

## Related work
- jartox11: verified census to 10^9 (submission ty4w37).
- rolottr/erdos-468-divisor-prefix-census-4e9: census to 4·10^9 (submission twn379), same records 73 and 81.
- Javi Lopez (Javilop/erdos-468-divisor-prefixes) and 0x8A63F77D/erdos-468-palomar: theoretical results on the first
  question. This repository is computational and complementary.

## Second session (independent recheck, 25 Dec 2026)
Before publication a second Claude session, with its own Python script: recomputed a(n) by brute force for n ≤ 10^6
(U = 811,945, zeros = 532,169, max 32, and all 14 records, matching); checked that each of the 31 records has exactly
a(n) distinct debut sums listed, all of them prefix sums of the divisors > 1 of n; checked that the histogram adds up to
10^10 numbers with Σ k·h_k = U(10^10) and h_0 = zeros. It did not re-run the 10^10 computation.

Tools: Claude (Anthropic, Opus 5.x via Claude Code) wrote and ran the programs. No human check is claimed.
