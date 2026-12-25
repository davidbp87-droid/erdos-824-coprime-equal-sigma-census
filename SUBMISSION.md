# Submission — Erdős Problem #824 (finite partial result)

- **Title:** Exact coprime equal-σ pair census h(10^7) = 132,135,378
- **Author:** David Balsa <davidbp87@gmail.com>
- **Date:** 2026-12-25
- **Publish consent:** yes
- **Outcome class:** PARTIAL — finite exact data only. This does not
  solve Erdős Problem #824, proves no asymptotic bound, and claims no
  prize eligibility.

## Result

For h(x) = #{1 ≤ a < b < x : gcd(a,b) = 1, σ(a) = σ(b)}, exact
computation gives h(10^7) = 132,135,378, with the full decade table,
E(10^7) = 394,173,965, h_sf(10^7) = 64,504,408,
h′(10^7) = 136,180,661 (squarefree pairs a < b ≤ 10^7, confirming the
value claimed in the Erdős Problem a Day submission reviewed
2026-12-01), and maximum σ-fibre 1,788 below 10^7. All values at
x ≤ 10^6 reproduce the Erdős Problem a Day report of 2026-07-27
exactly. Searches on 2026-12-25 found no previously published exact
h(10^7); this is a dated search result, not a priority proof. December
2026 claimed proofs of the full problem exist and are not assessed
here.

Method, code, logs, independent second implementation (linear-sieve σ,
qsort grouping, Möbius-inclusion recount at 10^6), negative controls
and reproduction commands are in `README.md` and the accompanying
files.

## Disclosure

This work was produced with Muse (Meta) Spark 1.3 under David Balsa's
authorisation. David Balsa did not personally check the mathematics.
It has not been peer reviewed.

— David Balsa <davidbp87@gmail.com>
