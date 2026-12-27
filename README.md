# Critical asymptotics of the reduced binomial discriminant and the Pearcey collision divisor

[Read the paper](critical.pdf) · [LaTeX source](critical.tex) · [Prior work](LITERATURE.md) · [Checks](CHECKS.md)

A zero of a polynomial discriminant records a collision of roots. What happens to the whole discriminant when a gap in the root distribution closes?

For $B_n(x,q)=\sum_{j=0}^n\binom nj q^{\binom j2}x^j$ set

$$
P_n(q)=\frac{\operatorname{Disc}_x B_n(x,q)}
 {n^n q^{2\binom n3}(1-q)^{\binom n2}},\qquad
D_n(Z)=P_n(\exp(4/n+Z/n^{3/2})).
$$

At this scale the individual roots near the gap are described by the Pearcey integral

$$
 F(Z,w)=\sqrt{2/\pi}\int_{\mathbb R}
           \exp(-4y^4/3+Zy^2/2+iwy)\,dy .
$$

We project every common zero of $F$ and $F_w$ to the parameter $Z$, counting distinct fields separately. Write $\mathcal C$ for this multiset.

## Results

* **Theorem 1.1.** After subtracting the Taylor polynomial of $\log D_n$ through degree four in the exponent, the determinants converge locally uniformly on the complex plane to the canonical product of genus four over $\mathcal C$. Its order is four and its type is infinite. The leading growth constant is explicit.
* **Theorem 1.2.** All five normalizing coefficients are determined up to absolute error $o(1)$, including their constant terms. The formulas combine ordinary and finite-part integrals with absolutely convergent sums over individual real Pearcey roots.
* **Theorem 1.3.** The resulting normalization $\mathcal G$ has a zero-free sector about the positive real axis. Its logarithm has a differentiable expansion to every fixed order in even powers, starting at $Z^4$. The entire coefficient of $\log Z$ is

$$
  -\frac{\sqrt3}{2048\pi}(Z^4+16Z^2)+\frac{7\sqrt3}{24\pi}.
$$

The zero count is bounded above and below by constant multiples of $R^4$. The signed moment satisfies

$$
 \sum_{|\xi|\le R}\xi^{-4}=-\frac{\sqrt3}{512\pi}\log R+O(1).
$$

Both estimates hold also for the finite determinants over a growing range up to $c\sqrt n$. The signed moment rules out radial convergence of the genus-three product.

The analysis is self-contained apart from standard background. It uses a two-saddle representation with complex perturbations, a polynomial for the roots that cannot be tracked separately, and an exact identity for the angular velocities. No earlier coefficient-positivity result or numerical collision location is an input.

This is an AI-assisted preprint. It has not undergone peer review or formal verification. The scripts check identities and illustrate convergence. The proofs do not use the numerical extrapolations.
