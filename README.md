# Erdős Problem #824 — exact coprime equal-σ pair census to 10^7

**Outcome class: PARTIAL (finite exact data only).** This package does not
solve Erdős Problem #824, does not prove any asymptotic bound, and claims
no prize eligibility (no prize is known for #824).

## Problem

Let σ(n) be the sum-of-divisors function and

  h(x) = #{1 ≤ a < b < x : gcd(a,b) = 1, σ(a) = σ(b)}.

Erdős Problem #824 asks whether h(x) > x^{2−o(1)}, i.e. whether for every
ε > 0, h(x) > x^{2−ε} for all large x.

Status note (checked 2026-12-25): the Erdős Problem a Day board still
listed #824 as open as of 2026-12-23, but December 2026 claims of a full
proof exist (a Lean formalisation by Yao Xu, reported kernel-replayed and
statement-reviewed on 2026-12-22, depending on a conditional argument of
Li–Zhuang and an OpenAI smooth-shifted-primes input chain). This package
takes no position on those claims; it is finite exact data only.

## Result (exact, by computer)

| x | h(x) | E(x) | h_sf(x) | h′(x) | max σ-fibre |
|---|---|---|---|---|---|
| 10 | 0 | 0 | 0 | 0 | 1 |
| 100 | 37 | 56 | 26 | 35 | 5 |
| 1,000 | 716 | 1,562 | 448 | 791 | 15 |
| 10,000 | 15,073 | 38,383 | 8,571 | 16,897 | 57 |
| 100,000 | 312,096 | 861,450 | 168,079 | 345,009 | 183 |
| 1,000,000 | 6,437,809 | 18,633,435 | 3,292,499 | 6,897,233 | 563 |
| **10,000,000** | **132,135,378** | **394,173,965** | **64,504,408** | **136,180,661** | **1,788** |

where E(x) counts all pairs a < b < x with σ(a) = σ(b) (no coprime
condition), h_sf(x) counts coprime squarefree pairs a < b < x with
σ(a) = σ(b), h′(x) counts squarefree pairs a < b ≤ x with σ(a) = σ(b)
(no coprime condition; note the non-strict endpoint), and the last column
is the largest σ-fibre among n < x.

The headline value is **h(10^7) = 132,135,378** (strict a < b < 10^7).

## Novelty check (2026-12-25)

- Erdős Problem a Day working report on #824 (2026-07-27) gave exact
  values only to x = 10^6 (h(10^6) = 6,437,809); the table above
  reproduces that report exactly at every x ≤ 10^6.
- An Erdős Problem a Day submission reviewed 2026-12-01 (verdict PARTIAL)
  claimed h′(10^6) = 6,897,233, h′(10^7) = 136,180,661,
  h′(10^8) = 2,680,250,126, with code available only on request. Our
  independent computation confirms h′(10^6) and h′(10^7) exactly.
- Searches on 2026-12-25 (web, Zenodo/DataCite, Erdős Problem a Day,
  exact-value search for 132135378) found no previously published exact
  value of the coprime count h(10^7). This is a dated search result, not
  a proof of priority.

## Method

`census824.c`: additive divisor sieve for σ(n), n ≤ X; squarefree sieve
(marking multiples of p², primes identified by σ(p) = p+1); pairs
(σ(n), n) packed into 64-bit keys and radix-sorted; equal-σ groups
enumerated with direct gcd tests. Run under `nice -n 10`; the 10^7 run
took about 45 s of user time. Full output in `census_1e7.log`.

## Independent verification

`verify824.c` shares no code with the census: σ and μ by linear
(multiplicative) sieve, grouping by `qsort`, coprime pairs by direct gcd.
It reproduces the full 10^7 row exactly (`verification_1e7.log`).
Additionally, for X = 10^6 it recounts coprime pairs by Möbius inclusion
over squarefree divisors, h = Σ_{σ,d} μ(d)·C(cnt(σ,d), 2), obtaining
6,437,809, matching the gcd count.

`check824.py` validates both logs against the July 2026 report table and
the 2026-12-01 h′ claims, brute-forces h(100) = 37 from the definition,
and runs negative controls (tampered h(10^7), tampered known value,
endpoint confusion in h′, ordering violation), all of which must be —
and are — rejected. Output in `check.log`: ALL CHECKS PASS.

## Reproduction

```
gcc -O3 -march=native -o census824 census824.c
nice -n 10 ./census824 10000000
gcc -O3 -march=native -o verify824 verify824.c
nice -n 10 ./verify824 1000000    # includes Möbius recount
nice -n 10 ./verify824 10000000
python3 check824.py
```

## Limitations

Finite data only; nothing here bears on the asymptotic question or on
the December 2026 claimed proofs. Novelty is search-based as dated
above. The computation is exact integer arithmetic but has no formal
proof certificate; trust rests on two independent implementations
agreeing and on reproduction of all previously published values.

## Disclosure

Produced with Muse (Meta) Spark 1.3 under the authorisation of
David Balsa <davidbp87@gmail.com>, who did not personally check the
mathematics. Not peer reviewed. See `SUBMISSION.md`.
