# Erdős #696 — exact census of h(n) and H(n), extended from 10^7 to 10^9

Finite computational partial result for Erdős problem #696. h(n) is the longest chain of prime divisors p_1<…<p_l of n with p_(i+1) ≡ 1 (mod p_i); H(n) the longest such chain of divisors (allowing d_1 = 1, so H(n) = H'(n)+1 for n > 1, H' using divisors > 1). The normal orders are already known (2026); this **does not** prove anything and claims no prize. It extends David Balsa's census (n ≤ 10^7) by two decades. h(n) and H'(n) are OEIS A400930 and A399769.

## Results (exact)

| x | Σh(n) | Σ(H(n)−1) | max h | max H | max (H−1)/h | first at |
|---|---|---|---|---|---|---|
| 10 | 11 | 11 | 2 | 3 | 1.000000 | 2 |
| 100 | 152 | 170 | 3 | 6 | 2.500000 | 60 |
| 1,000 | 1,697 | 2,001 | 3 | 9 | 3.000000 | 300 |
| 10,000 | 17,717 | 21,384 | 4 | 11 | 3.500000 | 4,080 |
| 100,000 | 181,467 | 221,351 | 5 | 13 | 4.000000 | 27,720 |
| 1,000,000 | 1,843,119 | 2,262,099 | 5 | 18 | 5.666667 | 720,720 |
| 10,000,000 | 18,638,557 | 22,974,593 | 5 | 19 | 6.000000 | 3,603,600 |
| 100,000,000 | 188,002,209 | 232,473,132 | 6 | 22 | 7.000000 | 61,261,200 |
| 1,000,000,000 | 1,893,190,155 | 2,346,925,784 | 6 | 26 | 8.333333 | 931,170,240 |

Full distributions of h and H' with the first n attaining each value are in `data/census696_1e9.txt`. The rows up to 10^7 equal Balsa's. New, as far as searched (26/12/2026, OEIS search for some totals and first occurrences): the data above 10^7, e.g. h(n)=6 first at 33,651,530 and H'(n)=25 first at 931,170,240.

## Method

`src/c696.c`: segmented factorisation, divisors by merging, longest-path dynamic programming over divisors. Exact integers. `./c696 1000000000`, about 50 minutes on one core.

## Verification

`review/v696.c` is a second program (smallest-prime-factor factorisation, forward relaxation). It reproduces Σh, ΣH' and the maxima for all n ≤ 10^8 and on three windows (930–932 million, 999–1000 million, 500–501 million), compared with the main program restricted to the same ranges (`review/ver696.txt`; `src/c696w.c`). The full range to 10^9 was not recomputed independently. Both programs were written by Claude; this is not an external review.

## Second check before publishing

A second Claude session, with a separate plain Python program (all divisors by sieve, quadratic longest-chain search), reproduced Σh and Σ(H−1) at x = 10, 100, …, 10^5. It also recomputed h and H' from the definition at n = 33,651,530 (6, 6), 61,261,200 (3, 21), 869,909,040 (4, 22) and 931,170,240 (3, 25), all as in the census. An OEIS search found no sequence containing 33,651,530 or 869,909,040, and 931,170,240 appears only in an unrelated sequence (A333931).

## Authorship

backlands420. Programs and text by Claude (Anthropic, via Claude Code); the submitter did not check the mathematics personally. No human referee, no Lean. Not a priority claim: David Balsa's table is the previous one.
