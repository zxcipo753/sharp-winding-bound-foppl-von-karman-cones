# A sharp winding bound for free-centre Föppl–von Kármán cones

**Peiwei Wu and Qian Peng** · December 27, 2026

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [MIT license](LICENSE)

## Result

The boundary prescribes both displacements and the gradient of the height.
The centre is free. On every bounded planar Lipschitz domain containing
the origin, Theorem 1 gives the optimal coefficient in a lower bound
for the normalized energy of all competitors with this fixed full clamp.
Theorem 6 characterizes equality and gives a sharp stability exponent.

For a compatible angular profile $f$, let $D_f$ be the winding of its slope
loop and let $K(f)$ be its conical bending on an annulus of logarithmic
width one. In the Frobenius normalization of equation (1),

$$
c_* \|D_f\|_1
\le \liminf_{h\downarrow 0} \frac{m_h(f)}{h^2\log(1/h)}
\le \limsup_{h\downarrow 0} \frac{m_h(f)}{h^2\log(1/h)}
\le K(f).
$$

| Quantity | Bounds |
| --- | --- |
| Optimal universal coefficient $c_*$ | $14.8709580503 < c_* < 14.8709580504$ |
| Absolute winding area $Z$ of the explicit profile | $0.57132449858 < Z < 0.57132449860$ |
| Leading coefficient for the unscaled profile | $8.4961426516 < K(f_*) = c_* Z < 8.4961426518$ |

For nonplanar data, the lower limit equals $c_*\|D_f\|_1$ exactly
for the family in (6). There the limit exists and equals $K(f)$.
When $\|D_f\|_1=1$, the excess over $c_*$ bounds from below a positive
constant times the squared $L^1$ distance to the windings of that family
with area one. The power two is optimal. This is stability of the boundary
winding. It gives no estimate on the physical location of an apex.

For each neutral path with $f_t=f_*+t\xi+o(|t|)$ in $H^2$, Corollary 8
shows that the normalized lower limit differs from $K(f_t)$ by $o(t^2)$.
Here $h$ tends to zero first at fixed $t$.

Corollary 4 supplies smooth profiles with leading coefficient $K(f)$.
Proposition 5 shows that any strict saving over conical bending would
require a winding decomposition with infinite total slope-loop length.
Lemma 7 bounds the sum of bending costs of all terms except the one
with largest positive area by a constant times the total deficit.
For the smooth twofold example, the lower limit is strictly greater
than the winding bound and at most $8\pi$. Proposition 9 shows that
even the supremum over all smooth tests allowed in Proposition 2
falls strictly below $8\pi$. The actual energy could still have
coefficient $8\pi$. Its exact value, the general coefficient and a
full Γ-limit remain open here.

## Reproduction

Run both commands in this directory. The figure and bibliography are
included in `main.tex`. Tectonic needs its standard TeX bundle. The
verifier uses only the standard library of Python 3.8 or newer.

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The verifier exits with status zero on success. It expands polynomial
identities for the strain, determinant, cofactor divergence, pullback
orientation and angular formulas. It brackets the two root branches
at the endpoints of a rational interval, certifies the derivative
signs there, and encloses the angular constants by outward-rounded
arithmetic. The separate contact and gap energies provide a check
on the product $c_* Z$. It also checks the twofold area formula
numerically by intervals and tests a finite configuration of 60
annuli with four distinct group counts.

The root enclosure uses the uniqueness and monotonicity proved in
Section 6. The Fourier estimates, continuum annulus count, Sobolev
compactness and developability, winding limits, classification
of equality, stability, the second-order comparison and the strict
gap for weighted tests are proved analytically. The finite tests
do not certify those arguments.
