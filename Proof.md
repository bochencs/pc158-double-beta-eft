# A rank-one ground state and an alias-free quadratic form

## Claim and inputs

Use the Hamiltonian, units and transition operator of PC-000158,
`tests/verifier/statement.md`, with the exact decimals in `records.json`.
At fixed $L=4$ fm, the result over $\mathbb Z^3$ is in

$$[4.11362397507006,\ 4.11363749901726]\;10^6\,\mathrm{MeV}^5.$$

This statement concerns basis error only. In particular, the record 0.1
is a reporting increment, not an uncertainty estimate for the interaction.

## Resolvent reduction

Write $H_c=197.3269804$, $m=1055/H_c$, $q=2\pi/L$,
$s=|n|^2$, $\omega_s=\sqrt{m^2+q^2s}$, $R_s=m/\omega_s$,
$\eta=(q/50)^4$. The kinetic shift and form factor are

$$d_s=\frac{2q^2s}{\omega_s+m},\qquad h_s=R_s e^{-\eta s^2}.$$

At energy $2m-b$ the diagonal resolvent exists for every $b>0$.
The rank-one eigenvector is proportional to $v_n=h_s/(d_s+b)$;
contracting it with $h$ gives

$$S(b)=\sum_n\frac{h_s^2}{d_s+b}=\frac{64}{0.3666}.$$

The zero mode gives divergence at $0^+$; square summability gives the
limit zero at infinity. Every term decreases strictly. The rank-one
resolvent is invertible below threshold except at this single root, so
the state is the ground state. The squared normalization is
$Z=\sum_n v_n^2$. The coefficients of
$(1+2\sum_{j=1}^N x^{j^2})^3$ count exactly the cube modes of each $s$;
there is no replacement of the cube by a sphere.

The generator bisects on integer ticks of $10^{-14}$ MeV, separately
testing $\inf S(b_{lo})>\sup(64/0.3666)$ and
$\sup S(b_{hi})<\inf(64/0.3666)$. Ticks are divided by $H_c$ before
evaluation. Shell constants use 50-decimal interval arithmetic, with
outward conversion to binary64. Products, quotients and each level of
the binary sum use a one-neighbor outward expansion. The actual brackets
for $H_c b$ are:

| Cube | Lower (MeV) | Upper (MeV) |
|---|---:|---:|
| 24 | 15.25760815295130 | 15.25760815295222 |
| 31 | 16.78224148273513 | 16.78224148273622 |
| 48 | 16.93406576743095 | 16.93406576743215 |
| 64 | 16.93406706346542 | 16.93406706346668 |
| Infinite | 16.93406706346542 | 16.93406706346678 |

## Tail of the infinite sums

Let $J=65$ and define, for $z>0$,

$$U_z=\frac{2e^{-zJ^4}}{1-e^{-4zJ^3}},\quad
I_z=1+2\sum_{j=1}^{64}e^{-zj^4},\quad T_z=3U_z(I_z+U_z)^2.$$

Convexity gives $(J+k)^4\ge J^4+4J^3k$ for $k\ge0$. Also
$|n|^4\ge\sum_i n_i^4$. The union over three possible escaping
coordinates bounds the outside exponential sum by $T_z$. For
$D=d_{J^2}+b_{lo}$, the missing positive terms in $S,Z$ are bounded
by $T_{2\eta}/D$ and $T_{2\eta}/D^2$, respectively. The outside
$\ell^1$ norm of $w_n=R_s v_n$ is at most $B=T_\eta/D$.
The off-diagonal kernel lies in $[0,1]$, so the missing ordered pairs
contribute at most $2B\|w_{in}\|_1+B^2$. These are one-sided bounds;
the binding itself is re-bracketed for the infinite problem.

## Convolution and rounding

On the torus of side $P=257$ use representatives $[-128,128]$ on
each axis. Every retained difference belongs to this set. Zero-pad $w$;
put $K(0)=0$ and $K(r)=1/|r|^2$ otherwise. Orthogonality of the characters
gives, for the unnormalized transform,

$$F=\sum_{n\ne j}\frac{w_n w_j}{|n-j|^2}
=P^{-3}\sum_k \widehat K(k)|\widehat w(k)|^2.$$

This identity applies to the retained pairs, before adding the tail.
Reflection symmetry makes the transforms real. Each axis uses column zero
equal to one and the other columns $2\cos(2\pi ij/P)$. In the spectral
sum each nonzero coordinate doubles the multiplicity. Kernel eigenvalues
may be negative; their signs determine which square endpoint to multiply.

Each stored cosine coefficient is checked within $2^{-50}$ by intervals.
For unit roundoff $u=2^{-53}$ and at most 129 products and additions,
$\gamma_{258}=258u/(1-258u)$. The coefficient error plus
$2\gamma_{258}$ is less than $2^{-43}$ per term, relative to the
absolute input, not to a possibly cancelling sum. The uniform pass uses

$$r_{new}=P r_{old}+m_{row}\max |x|\,2^{-43}+2^{-990},$$

rounded up, with $m_{row}$ the row length. The transform row has absolute
sum at most $P$; the small additive allowance covers subnormal operations.
The kernel input division adds $P^3 2^{-52}$. For the state, transform the
lower profile and add the full multiplicity-weighted sum of endpoint
differences to its spectral radius. Squaring uses the distance of the
resulting interval from zero as the lower magnitude. The final sum is
again accumulated by an outward binary tree.

### Additional weighted bound

The second pass uses the same computed transforms, but propagates the
absolute sum of inputs instead of the largest entry times the row length.
For each axis let the multiplicity weights be 1 at zero and 2 elsewhere.
The exact row is bounded entrywise by these weights, and the local
roundoff by $2^{-43}$ times their weighted absolute sum. Expanding the
three successive errors bounds the total by
$((1+2^{-43})^3-1)\|x\|_1$, apart from the additive subnormal terms.
Using $2^{-41}\|x\|_1$ absorbs these terms here (the origin alone has
weight greater than one for the state). For the kernel the max-norm
shell $j$ has $24j^2+2$ points, each at most $1/j^2$, so
$\|K\|_1\le 26\cdot128$. Using $2^{-40}$ times this bound includes
input division as well. For the tail of $Z$ and $w$, keep the additional
factor $R_{J^2}^2$ in their upper bounds. This yields the supplementary
interval **[4.11362695491538, 4.11362698058259]**. It is not the scored
interval: the submission must contain the official uniform-error result.

## Assembly

With $A=H_c^4/10^6$ for the stipulated 1 MeV neutrino mass,

$$M=\frac A Z\left[\frac{1+3(1.27)^2}{L^6q^2}F
-2(1.20)\left(\frac{m}{4\pi}\right)^2\right].$$

The contact term is negative and $b^2v_0^2=1$. Combining the numerator
before division preserves the common normalization. Official reported
uniform totals rounded outward to fourteen decimal places are:

| Cube | Lower | Upper |
|---|---:|---:|
| 24 | 3.82062131354919 | 3.82062462122346 |
| 31 | 4.08818626745815 | 4.08819002169409 |
| 48 | 4.11362370762256 | 4.11362859917856 |
| 64 | 4.11362397507012 | 4.11362993975692 |
| Infinite | 4.11362397507006 | 4.11363749901726 |

Thus the reference cube lies inside $[4.05,4.15]$. The certified width
is $0.00001352394720<0.1$. Neither overlap of finite and infinite
intervals nor a zero lower error bound implies equality of the results.
