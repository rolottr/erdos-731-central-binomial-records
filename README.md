# Erdős Problem #731 — Exact Record Sequence of $M(n)$ up to $2^{30}$, Dyadic Census, and Sub-Exponential Witnesses ($M(n) = 4073$ below $10^{18}$)

This repository provides an exhaustive exact record table, complete dyadic distribution census through $2^{30}$, and explicit sub-exponential high-scale witnesses for **Erdős Problem #731** ([erdosproblems.com/731](https://www.erdosproblems.com/731), [erdosproblemaday.com/problem/731](https://erdosproblemaday.com/problem/731), OEIS [A006197](https://oeis.org/A006197)).

> **Scope note.** Erdős Problem #731 asks for a simple function $f(n)$ such that for almost all integers $n$, the least integer $m$ not dividing $\binom{2n}{n}$ satisfies $m \sim f(n)$. The asymptotic problem remains **open**. All results here are exact finite records, dyadic statistics, and explicit verified divisibility witnesses.

## Problem Definition

For $n \ge 1$, let $M(n) = \min\{m \ge 1 : m \nmid \binom{2n}{n}\}$ (OEIS `A006197`). Because $m \mid \binom{2n}{n}$ holds if and only if every maximal prime-power factor $p^e \parallel m$ divides $\binom{2n}{n}$, $M(n)$ is always a prime power $p^e \ge 3$ (`A246655`). By Kummer's theorem, $v_p\binom{2n}{n}$ equals the number of base-$p$ carries in $n + n$ (equivalently Legendre's formula $\sum_{j \ge 1} (\lfloor 2n / p^j \rfloor - 2\lfloor n / p^j \rfloor)$). Thus $M(n) > K \iff \mathrm{lcm}(1, \dots, K) \mid \binom{2n}{n}$.

## Summary of New Results

Prior computational frontier: OEIS `A006197` tabulates $M(n)$ through $n =$ <!-- const:oeis_bfile_limit -->10000<!-- /const --> (where the largest record is $M(<!-- const:oeis_max_n -->5534<!-- /const -->) =$ <!-- const:oeis_max_M -->121<!-- /const -->), and zero submissions existed on `erdosproblemaday.com/problem/731`.

1. **Complete Exact Record Sequence of $M(n)$ through $2^{30} =$ <!-- const:exhaustive_limit -->1073741824<!-- /const --> (<!-- const:new_records_beyond_oeis -->37<!-- /const --> New Exact Records Beyond OEIS `A006197`):**
   - Exhaustive evaluation across all $1 \le n < 2^{30}$ yields all <!-- const:total_records_2p30 -->61<!-- /const --> record-setters (`data/records_731.json`), matching OEIS `A006197` on all $10{,}000$ published terms and adding <!-- const:new_records_beyond_oeis -->37<!-- /const --> new exact records from $M(<!-- const:first_new_rec_n -->10559<!-- /const -->) =$ <!-- const:first_new_rec_M -->157<!-- /const --> up to **$M(<!-- const:max_rec_2p30_n -->657017205<!-- /const -->) =$ <!-- const:max_rec_2p30_M -->1109<!-- /const -->** (every integer $1 \le m \le 1108$ divides $\binom{1{,}314{,}034{,}410}{657{,}017{,}205}$, while $1109$ does not).

2. **Exact Dyadic Distribution Census Across All <!-- const:shell_count -->30<!-- /const --> Shells $[2^{k-1}, 2^k)$ ($1 \le k \le 30$):**
   - Complete exact sums, means, medians, 90th/99th percentiles, and maxima (`data/records_731.json`):
     - $k = 20$ ($[2^{19}, 2^{20})$): mean <!-- const:sh20_mean_3dp -->44.443<!-- /const -->, median <!-- const:sh20_med -->37<!-- /const -->
     - $k = 25$ ($[2^{24}, 2^{25})$): mean <!-- const:sh25_mean_3dp -->71.064<!-- /const -->, median <!-- const:sh25_med -->61<!-- /const -->
     - $k = 30$ ($[2^{29}, 2^{30})$): mean <!-- const:sh30_mean_3dp -->105.740<!-- /const -->, median <!-- const:sh30_med -->89<!-- /const -->, p90 = <!-- const:sh30_p90 -->223<!-- /const -->, p99 = <!-- const:sh30_p99 -->311<!-- /const -->, max = <!-- const:sh30_max -->1109<!-- /const -->.

3. **<!-- const:high_witness_count -->9<!-- /const --> Explicit Sub-Exponential High-Scale Witnesses ($10^{10}$ to $10^{18}$):**
   - While the trivial construction $n = \mathrm{lcm}(1, \dots, 4072) - 1$ has <!-- const:trivial_lcm_4072_digits -->1769<!-- /const --> decimal digits, our explicit <!-- const:top_hw_digits -->18<!-- /const -->-digit witness $n =$ <!-- const:top_hw_n -->524088941572596723<!-- /const --> achieves **$M(n) =$ <!-- const:top_hw_M -->4073<!-- /const -->** — meaning every integer $1 \le m \le 4072$ divides $\binom{2n}{n}$ while $4073$ does not, over $1{,}740$ orders of magnitude smaller than the trivial LCM witness.

## Repository Contents & Dual Verification

- `data/records_731.json` (SHA-256 prefix `<!-- const:data_sha256_short -->1ee77ce08b062c68<!-- /const -->`): All 61 exact records up to $2^{30}$, all 30 dyadic shell summaries, and all 9 high-scale witnesses ($10^{10}$ to $10^{18}$).
- `verify.py` (SHA-256 prefix `<!-- const:verify_sha256_short -->c25eaa7ddb02c257<!-- /const -->`): Fast (`< 1s`) stdlib-only Python 3.9+ exact verifier using **Legendre's valuation formula** + literal `math.comb(2n, n)` checks on $1 \le n \le 60$ + full exact recomputation of shells $k = 1 \dots 16$ ($n < 65{,}536$) + `--self-test` / `--planted-fault`.
- `verify_independent.cpp`: Independent zero-dependency C++17 verifier using **base-$p$ Kummer carry counting** (zero shared valuation logic with Python) + full exact recomputation of shells $k = 1 \dots 18$ ($n < 262{,}144$).

```sh
python3 verify.py
python3 verify.py --self-test
python3 verify.py --planted-fault   # exits 10 with VIOLATION:

g++ -O3 -std=c++17 verify_independent.cpp -o verify_independent
./verify_independent data
```

## Credits & Disclosure

- Prior work credits: Erdős, Graham, Ruzsa & Straus (1975), OEIS `A006197` (b-file to $10{,}000$), and the Erdős Problems catalog ([erdosproblems.com/731](https://www.erdosproblems.com/731)).
- Search and packaging were assisted by AI agents using C++17 2-thread Kummer enumeration, cross-checked against independent Legendre valuation and exact big-integer binomial division.
