# Verification notes

The proofs are analytic. The programs below provide separate ways to check signs, factors and normalization. These computations do not certify the analytic error terms.

## Reproduction

Use Python 3.11 with SymPy and mpmath, from this directory. The two JSON outputs are generated locally. Use distinct degrees in increasing order.

~~~sh
python -B algebra.py
python -B critical_pearcey.py critical_pearcey.json 112
python -B critical_fixed.py critical_fixed.jsonl 24 25 32 40 48 56 64 73 80 97 112 128 144 168 192 224 256 288 320 384
python -B critical_compare.py
~~~

The PDF was built from `critical.tex` with Tectonic. The source has no local inputs.

## Exact algebra

`algebra.py` evaluates two expansions in independent coordinates. In the phase chart it checks the singular coefficients in the velocity sums and the value at the cut. In the angle chart it checks the cubic model through fourth order and the three integrands producing logarithms. The $\log n$ terms at the center are exactly $-1/2$ times the $\log Z$ terms at infinity, degree by degree. All comparisons use symbolic identities.

## Numerical comparison

The first numerical route integrates in the real part of the saddle at time four. It uses quadrature orders 48 and 80 and the first 112 positive zeros of the Pearcey field, evaluated from a power series. It extrapolates the convergent residual sums after removing the displayed singular terms.

The second route computes the first five Taylor data of the finite discriminant. It reduces the reciprocal polynomial using $x+x^{-1}$, applies the Euclidean algorithm for the resultant with its derivative, and differentiates the arithmetic through order four. For order zero it subtracts the elementary $B(n,4)$ defined in Section 7. The computation uses fixed-point integers with two precision settings and decimal arithmetic for elementary functions. The check on the discrepancies passed in each of the 20 tested degrees.

Subtracting the divergent terms from the finite values gives the following results. The final column is a fitted limit, computed using powers of $n^{-1/2}$ through order nine with logarithmic corrections. The extrapolation model is a diagnostic. In particular its apparent precision is not an error bound.

|Constant|Phase integral and root sums|Finite degree 384|Extrapolation of finite values|
|---|---:|---:|---:|
|$E_0$|0.311835423291|0.298622113254|0.311835423291|
|$E_1$|−0.163991110774|−0.161443113004|−0.163991110773|
|$E_2$|−0.023206653262|−0.022340151026|−0.023206653262|
|$E_3$|−0.018701384464|−0.017328871246|−0.018701384464|
|$E_4^*$|−0.016216209522|−0.014488298423|−0.016216209522|

The observations include odd degrees. The derivative at the unpaired root in those degrees matters for the constant term.

## Proof review

Internal AI-assisted checks covered the signs of the heat equation and discriminant, the scaled inverse branches, the simple-root labels, the residual polynomial and its zero count, the signed moment, the midpoint correction at both endpoints, the choice of logarithms and the sector matching. These are internal reviews, with no endorsement by an external referee.
