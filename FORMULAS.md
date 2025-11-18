# FORMULAS

The implementation encodes the identities below (cf. Section 2 of the reference paper).

## Todd operator

For a perturbation parameter $h$ the Todd operator is
\[
\operatorname{Todd}_h = \sum_{k \ge 0} \frac{(-1)^k B_k}{k!}\, \frac{\partial^k}{\partial h^k},
\]
where $B_k$ are the Bernoulli numbers defined by $\displaystyle \frac{z}{1 - e^{-z}} = \sum_{k \ge 0} \frac{(-1)^k B_k}{k!} z^k$.  The multivariate Todd operator factorises as $\operatorname{Todd}_{\mathbf{h}} = \prod_i \operatorname{Todd}_{h_i}$.

## Simplex integral of a homogeneous weight

Let $\Delta$ be a $d$-simplex with vertices $\mathbf{s}_1,\dots,\mathbf{s}_{d+1}$ and let $f$ be a homogeneous polynomial of (total) degree $m$.  Then
\[
\int_{\Delta} f(\mathbf{x})\, d\mathbf{x} = \frac{\operatorname{vol}(\Delta)}{2^m m! \binom{m + d}{m}} \sum_{1 \le i_1 \le \dots \le i_m \le d+1} \sum_{\boldsymbol{\epsilon} \in \{\pm 1\}^m} \epsilon_1\dots \epsilon_m\, f\!\left(\sum_{k=1}^m \epsilon_k \mathbf{s}_{i_k}\right).
\]
The package evaluates the double sum symbolically before multiplying by the oriented volume factor $\operatorname{vol}(\Delta) = |\det(\mathbf{s}_2 - \mathbf{s}_1, \dots, \mathbf{s}_{d+1} - \mathbf{s}_1)|/d!$.

## Weighted Khovanskiǐ–Pukhlikov formula

For a smooth polytope $P_A(\mathbf{b}) = \{\mathbf{x} : A \mathbf{x} \le \mathbf{b}\}$ and a homogeneous weight $w$ the weighted lattice sum is recovered from a perturbed integral by
\[
\sum_{\mathbf{p} \in P_A(\mathbf{b}) \cap \mathbb{Z}^d} w(\mathbf{p}) = \left. \operatorname{Todd}_{\mathbf{h}} \left( \int_{P_A(\mathbf{b} + \mathbf{h})} w(\mathbf{x})\, d\mathbf{x} \right) \right|_{\mathbf{h} = \mathbf{0}}.
\]
In the code we first triangulate $P_A(\mathbf{b})$, integrate $w$ over each simplex using the preceding formula, and finally apply the Todd operator (implemented through its Bernoulli expansion) before setting the $h_i$ to zero.

## Weighted $h^*$-polynomial extraction

Let $d$ denote the polytope dimension and $m$ the degree of the homogeneous weight.  Once the weighted Ehrhart polynomial ${\text{ehr}}_{P,w}(t)$ is known, the coefficients of the weighted $h^*$-polynomial $h_{P,w}^*(z) = \sum_{i=0}^{d+m} h_i z^i$ are determined by
\[
\sum_{t \ge 0} {\text{ehr}}_{P,w}(t)\, z^t = \frac{h_{P,w}^*(z)}{(1-z)^{d+m+1}}.
\]
Since ${\text{ehr}}_{P,w}(t)$ is a degree-$d+m$ polynomial, we expand it in the monomial basis $\{t^k\}_{k=0}^{d+m}$ and use the Eulerian generating identity $\sum_{t \ge 0} t^k z^t = \frac{A_k(z)}{(1-z)^{k+1}}$, where $A_k(z)$ is the $k$th Eulerian polynomial.  Multiplying the resulting rational function by $(1-z)^{d+m+1}$ produces $h_{P,w}^*(z)$ as a bona fide polynomial, matching the convention from the reference paper.

Once a symbolic expression for $h_{P,w}^*(z)$ is available, dilates $rP$ are handled by the substitution $b_i \mapsto r\, b_i$ before evaluating the $z$-polynomial.  This reuse of the parametric formula underlies the `WeightedHStarDilateAnalysis` utility, which probes the coefficient signs and roots of $h_{rP,w}^*(z)$ for multiple scales, echoing Theorem 4.5.
