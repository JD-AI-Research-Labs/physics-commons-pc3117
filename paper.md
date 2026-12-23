# Sharp planar magnetic Riesz bounds near a constant field

## 1. Statement

Let $\Lambda$ be a fixed full-rank lattice in the plane, $B>0$ and $A_B=B(-x_2,x_1)/2$. For smooth real $\Lambda$-periodic vector potentials $a$ of mean zero and divergence zero, write $H_a=(-i\nabla-A_B-a)^2$ on the plane and $H_{a,\Omega}$ for its Dirichlet restriction to a bounded open set.

**Theorem.** For every finite $E_{\max}>0$ there is $\eta(B,\Lambda,E_{\max})>0$ such that if $\|a\|_\infty<\eta(B,\Lambda,E_{\max})$, then for **every** bounded open $\Omega\subset\mathbb R^2$, $0<E\le E_{\max}$ and $\gamma\ge1$,

$$
\operatorname{Tr}(E-H_{a,\Omega})_+^\gamma
\le \frac{|\Omega|}{4\pi(\gamma+1)}E^{\gamma+1}.
\tag{1}
$$

The threshold is uniform over the indicated potentials and domains. In particular this covers all sufficiently small smooth periodic perturbations of the scalar field of mean $B$, measured in sup norm. Indeed on a fixed period torus the mean-zero field increment $b$ has a mean-zero divergence-free potential $\nabla^\perp\Delta^{-1}b$ with sup norm at most $C_\Lambda\|b\|_\infty$. The gradient of the periodic Green function is integrable, by cutting off the logarithmic fundamental solution near its pole and solving for a smooth remainder. Adding a global gradient, including a constant vector, preserves the spectrum. These potentials are defined on the plane before restriction to the domain. Extra fluxes through holes are outside this statement.

This is a partial result on [PC-3117](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3117), the arbitrary-field problem of [Timo Weidl, Oberwolfach 2009, Problem 10](https://publications.mfo.de/bitstream/handle/mfo/3107/OWR_2009_06.pdf#page=65). See [Frank](https://arxiv.org/abs/0903.0561) for field-uniform estimates, [Frank, Larson and Pfeiffer](https://arxiv.org/abs/2502.02388) for improvements at constant field and [Levitin, Polterovich and Speciel](https://arxiv.org/abs/2610.40223) for Aharonov–Bohm and related estimates. Here the curl can vary smoothly in both coordinates. Our result gives neither an explicit allowable amplitude nor a uniform threshold as the lattice or the energy range grows.

The key step is a sum of squares for the quadratic response at **every** Landau gap, proved analytically in §4. Dilation $x\mapsto\sqrt B x$ reduces the proof to $B=1$, replacing $E$ by $E/B$, the lattice by $\sqrt B\Lambda$ and the perturbing potential by $a(\cdot/\sqrt B)/\sqrt B$.

## 2. Expansion of the full-plane mean

Write $\Pi=-i\nabla-A_1$, $H_0=\Pi^2$, $H_a=H_0+V$ with

$$
V=L+W,\qquad L=-2a\cdot\Pi,\qquad W=|a|^2,\qquad
\epsilon=\|a\|_\infty,\qquad b_2^2=\langle |a|^2\rangle .
$$

Angle brackets denote the average on a fundamental parallelogram $C$. Divergence zero makes $L$ symmetric without a derivative term. The eigenvalues of $H_0$ are $e_j=2j+1$, $j\ge0$, with projections $P_j$ of constant diagonal $1/(2\pi)$. These facts follow in the gauge $(0,x_1)$ by Fourier transforming $x_2$, which gives the oscillators $-\partial_{x_1}^2+(x_1-c)^2$ at momenta $c$, with normalized Hermite functions $h_j(x_1-c)$ and measure $dc/(2\pi)$.

Fix a positive integer $m$ and $|E-2m|\le1/2$. Let $P=\sum_{j<m}P_j$ and define the trace per area $\tau(T)=|C|^{-1}\operatorname{Tr}(\chi_C T\chi_C)$, where $\chi_C$ denotes multiplication by the indicator. For small $\epsilon$ we claim

$$
\begin{aligned}
\tau((E-H_a)_+)
&=\frac{mE-m^2}{2\pi}-\frac{m}{2\pi}b_2^2\\
&\quad+\sum_{j<m,\ l\ge m}
\frac{\tau(P_j L P_l L P_j)}{e_l-e_j}
+O_m(\epsilon b_2^2).
\end{aligned}
\tag{2}
$$

The relative form of the remainder matters for perturbations with small mean square.

### Trace rules

All operators in the expansion are covariant under lattice magnetic translations, which are ordinary translations multiplied by a linear phase compensating the change of $A_1$. Explicitly the translation by $h$ acts as $u(x)\mapsto e^{iA_1(h)\cdot x}u(x-h)$. It commutes with $\Pi$ and shifts the coefficients. No commutation of different translations is needed.

For a bounded covariant $T$, put $\|T\|_{2,\tau}^2=\tau(T^*T)$. This equals $|C|^{-1}\sum_{h\in\Lambda}\|\chi_{C+h}T\chi_C\|_{\rm HS}^2$ and is unchanged by taking adjoints, by translating each block. Hence multiplication on either side by a bounded covariant operator costs at most its operator norm. Products of two finite-$\|\cdot\|_{2,\tau}$ factors have a locally trace-class compression and cyclic trace, with trace bounded by the product of those norms. Indeed insert the cell partition between the factors, apply Hilbert–Schmidt Cauchy–Schwarz, take the cyclic trace of each block pair and translate it back. In particular these rules apply to $P_j$, to resolvents of $H_0$ off the spectrum since $\sum_j|z-e_j|^{-2}<\infty$, and to bounded products with them.

### Remainder and residues

Choose a fixed positively oriented rectangular contour around $e_0,\ldots,e_{m-1}$ with vertical sides at $-1,2m$ and horizontal sides at imaginary part $\pm1$. Write $R(z)=(z-H_0)^{-1}$. On it, $\|R\|+\|\Pi R\|\le C_m$ by the spectral theorem. The same holds for real points within $3/4$ of $2m$. Thus for sufficiently small $\epsilon$ the latter interval is free of spectrum of $H_a$, and

$$
(z-H_a)^{-1}=\sum_{k\ge0}R(VR)^k
$$

converges on the contour in norm. These potentials are relatively operator bounded with relative bound zero. The contour integral with multiplier $(E-z)/(2\pi i)$ gives $(E-H_a)_+$.

In every term split each $R$ into the individual low terms $P_j/(z-e_j)$, $j<m$, and the high resolvent $(1-P)R$. The all-high term is analytic inside and integrates to zero before taking any trace. Every other product contains a low projection. Breaking it there into two factors with that projection on both sides makes both factors finite in $\|\cdot\|_{2,\tau}$, with the other factors bounded by grouping resolvents with adjacent perturbations. Both $VR$ and $RV$ have bounded extensions of norm $O_m(\epsilon)$, also for the split resolvents. This justifies termwise integration and local traces for sufficiently small $\epsilon$ by geometric summation, since the number of split terms grows at most exponentially in $k$.

For $k\ge2$ cycle the product at a low projection and use $P_j^2=P_j$. The two neighboring perturbations can be estimated by

$$
\|L P_j\|_{2,\tau}\le 2\sqrt{e_j/(2\pi)}\,b_2,
\qquad \|W P_j\|_{2,\tau}\le \epsilon b_2/\sqrt{2\pi}.
$$

Indeed the summed squared kernel rows of $\Pi P_j$ have constant density $e_j/(2\pi)$ by the oscillator representation and its kinetic-plus-potential energy. The remaining factors have norm at most $C_m^{k+1}\epsilon^{k-2}$ by pairing every remaining perturbation with a resolvent. If the chosen projection was at an end, the adjacent resolvent after cycling is diagonal in the Landau projections, so it either gives zero or a scalar times the chosen projection. These bounds give a total $O_m(\epsilon b_2^2)$ for $k\ge3$ and for the quadratic terms containing $W$.

At first order the residue is $-\tau(PVP)$. The $L$ part is zero since translating the coefficient $a$ by any displacement preserves the trace per area, and averaging these translates gives zero. The $W$ part gives $-m b_2^2/(2\pi)$. At second order with two $L$ factors, the end indices agree in the trace by cyclicity. For indices $j,l$ the scalar integrand is $(E-z)/[(z-e_j)^2(z-e_l)]$. It gives zero if both indices are low or both high. For $j<m\le l$, adding the residues for the two orderings gives $1/(e_l-e_j)$. Expansion in the high projections is justified by $\sum_l\|P_l L P_j\|_{2,\tau}^2=\|L P_j\|_{2,\tau}^2$. The zeroth-order trace is $\sum_{j<m}(E-e_j)/(2\pi)$. This proves (2).

## 3. Response of a Fourier mode

Let $\Lambda^*=\{k:k\cdot h\in2\pi\mathbb Z\ \forall h\in\Lambda\}$ and write $a(x)=\sum_{k\ne0}a_k e^{ik\cdot x}$. Translation invariance of the quadratic expression in (2) kills all cross terms except opposite frequencies, by averaging the translation over $C$. Its coefficients are rotation invariant because the unperturbed operator is. For a single pair of modes the trace diagonal depends periodically on just $k\cdot x$ by translation covariance, so its cell average is the ordinary one-period average in that variable. We may rotate $k$ to the first coordinate and, since $k\cdot a_k=0$, use the gauge $(0,x_1)$ with a perturbation in the second coordinate. Smooth Fourier approximation is legitimate by the quadratic bounds of §2.

In the oscillator at $c$, put $u=x_1-c$. The perturbation $L$ acts by multiplication by $2u a_2(u+c)$. For clarity the cell mean of $P_j L P_l L P_j$ for this stripe is $1/(2\pi)$ times the period average in $c$ of the squared oscillator matrix element. Indeed its diagonal at $x_1$ is the integral in $dc/(2\pi)$ of $|h_j(x_1-c)|^2$ times that squared element. Averaging over $x_1$ and using $\int|h_j|^2=1$ gives the assertion.

Let $t=|k|^2/2$ and let $g=l-j>0$. With $h_j$ real normalized oscillator functions set

$$
\begin{aligned}
D_{jg}(p)&=\langle h_{j+g},e^{ipu}h_j\rangle
=\sqrt{\frac{j!}{(j+g)!}}e^{-t/2}(ip/\sqrt2)^g L_j^{(g)}(t),\qquad t=p^2/2,\\
L_j^{(g)}(t)&=\sum_{r=0}^j(-1)^r\binom{j+g}{j-r}\frac{t^r}{r!},\\
B_{jg}(t)&=(g-t)L_j^{(g)}(t)+2t(L_j^{(g)})'(t).
\end{aligned}
$$

The first line follows by expanding $e^{ipu}=e^{-p^2/4} e^{ip b^\dagger/\sqrt2} e^{ip b/\sqrt2}$ with $b h_j=\sqrt j\,h_{j-1}$. Each Fourier coefficient contributes $4|D'_{jg}(p)|^2/(2g)$ after division by the energy difference. Thus (2) becomes

$$
\tau((E-H_a)_+)
=\frac{mE-m^2}{2\pi}
-\frac1{2\pi}\sum_{k\ne0}|a_k|^2 Q_m(|k|^2/2)
+O_m(\epsilon b_2^2),
\tag{3}
$$

where the sign to determine is that of

$$
Q_m(t)=m-e^{-t}\sum_{j=0}^{m-1}\sum_{g=m-j}^\infty
\frac{j!\,t^{g-1}}{g(j+g)!}\,B_{jg}(t)^2 .
\tag{4}
$$

For $m=1$ this reduces to $2(1-e^{-t})-t\sum_{g\ge1}e^{-t}t^g/(g!g)$ by expanding $(g-t)^2$. Using $1/g\le2/(g+1)$ gives $Q_1(t)\ge2t e^{-t}>0$.

For every fixed $m$, $Q_m(t)\to m$ as $t\to\infty$. In fact each fixed matrix element $D'_{jg}$ tends to zero, and the sum of $2|D'_{jg}|^2/g$ over $g>G$ is at most $2\|u h_j\|_2^2/G$ by Parseval. Therefore once positivity for all $t>0$ is proved, $Q_m(|k|^2/2)$ has a strictly positive lower bound over $k\in\Lambda^*\setminus\{0\}$. This is where fixing the period lattice enters. Since $\sum |a_k|^2=b_2^2$, the remainder in (3) can then be absorbed uniformly for small $\epsilon$.

## 4. A sum of squares at every filling

We prove the following identity for every integer $m\ge1$ and every $t>0$, with $p=\sqrt{2t}$.

$$
\boxed{\displaystyle
\frac{Q_m(t)}{t}
=2 e^{-t}\big[L_{m-1}^{(1)}(t)\big]^2
+\sum_{g=2}^\infty\sum_{r=0}^{\min(g-1,m-1)}
\frac{(g-1-2r)^2}{g(g^2-1)}
\left|D_{m-1-r,g}(p)\right|^2 .}
\tag{5}
$$

Every summand is nonnegative. Taking $r=m-1$ and $g=2m$ gives a strictly positive term since $|D_{0,2m}|^2=e^{-t}t^{2m}/(2m)!$. Thus no wave number is exceptional, including the zeros of the first polynomial.

### 4.1. A weighted transition sum

Write $M_{jl}(p)=\langle h_l,e^{ipu} h_j\rangle$, symmetric in $j,l$. The oscillator energy of $e^{ipu}h_j$ is $e_j+p^2$, hence

$$
\sum_{l\ge0}(l-j)|M_{jl}(p)|^2=t .
$$

Replace the term $m$ in (4) using this sum rule. Contributions from two occupied indices cancel in opposite orders, both for this sum and for the term with $|M'_{jl}|^2/(l-j)$. Summing the resulting formula over $m$ with weight $z^{m-1}$, $0<z<1$, gives

$$
\sum_{m\ge1} z^{m-1}Q_m(t)
=\frac1{1-z}\sum_{j\ge0}\sum_{l\ne j}
\frac{z^j}{l-j}
\left(\frac{(l-j)^2}{t}|M_{jl}(p)|^2-2|M'_{jl}(p)|^2\right).
$$

These sums converge absolutely. The second moment in $l-j$ is bounded by the squared norm of $(H_{\rm osc}-e_j)e^{ipu}h_j/2$ for the oscillator $H_{\rm osc}=-\partial_u^2+u^2$, which grows at most linearly in $j$ for fixed $p$. Also $\sum_l |M'_{jl}|^2=\|u h_j\|^2$.

### 4.2. Computing the brackets

Introduce a second momentum $q$ and an auxiliary variable $w$. For $z<w<1$ put

$$
F=\sum_{j,l\ge0} z^j w^{l-j} M_{jl}(p)\overline{M_{jl}(q)},\quad
A=\frac{1+z}{1-z},\quad
B_\circ=\frac{w+z/w}{1-z}.
$$

The [Mehler formula](https://dlmf.nist.gov/18.18#E28) gives

$$
F=\frac1{1-z}\exp\left(-\frac{A}{4}(p^2+q^2)+\frac{B_\circ}{2}pq\right).
$$

Indeed insert the kernels $K_v(x,y)=\sum_j v^j h_j(x)h_j(y)$ for $v=w,z/w$ in the integral of $K_w K_{z/w} e^{ipx-iqy}$. By Mehler's formula their product is a centered Gaussian of total mass $1/(1-z)$ with normalized covariance matrix having diagonal $A/2$ and off-diagonal $B_\circ/2$. All Laurent series and differentiated series here converge locally uniformly on $z<|w|<1$ by the geometric factors on $j,l$.

Set $q=p$ **after** differentiation. With $C_\circ=(w-z/w)/(1-z)$, the operators $(w\partial_w)^2/t$ and $2\partial_p\partial_q$ on $F$ give respectively $(B_\circ+t C_\circ^2)F$ and $(B_\circ+t(A-B_\circ)^2)F$. The difference is

$$
t(1-2A^2+2A B_\circ)F,
$$

since $B_\circ^2-C_\circ^2=A^2-1$. The coefficients on the left are precisely the brackets of §4.1 with the weights $z^j w^{l-j}$.

### 4.3. Extracting nonnegative coefficients

At equal momenta let $F_g=[w^g]F=\sum_{j\ge0}z^j|D_{jg}(p)|^2$ for $g\ge0$. Since $F_{-g}=z^g F_g$ and this symmetry also holds for the differentiated difference, summing its nonzero modes divided by their signed mode number amounts to weighting each positive mode $g$ by $d_g=(1-z^g)/g$. Set $d_0=d_{-1}=0$ just in this calculation. Substituting into §4.1 gives

$$
\sum_{m\ge1} z^{m-1}\frac{Q_m(t)}{t}
=\sum_{g\ge0} c_g(z)F_g,\qquad
c_g(z)=\frac{-(1+6z+z^2)d_g+2(1+z)(d_{g+1}+z d_{g-1})}{(1-z)^3}.
$$

Regrouping is justified by absolute convergence, in particular $\sum_{g\ge0}F_g\le1/(1-z)$. For $g\ge2$ elementary polynomial multiplication gives

$$
c_g(z)=\sum_{r=0}^{g-1}\frac{(g-1-2r)^2}{g(g^2-1)}z^r .
$$

One can check this by multiplying by $(1-z)^3$. The third differences of the quadratic vanish away from the endpoints and the boundary terms give the displayed numerator. This gives the entire double sum of (5). Coefficient extraction is valid also for the infinite sum, for example by nonnegativity after this simplification.

The remaining coefficients are $c_0=2(1+z)/(1-z)^2$ and $c_1=-4z/(1-z)^2$. Write $L_j=L_j^{(0)}(t)$ and $S_j=\sum_{i=0}^j L_i=L_j^{(1)}(t)$, $S_{-1}=0$. The polynomial formula of §3 also gives $t S_j=(j+1)(L_j-L_{j+1})$. For $N=m-1$ the coefficient of $z^N$ in $c_0 F_0+c_1 F_1$ divided by $2e^{-t}$ is

$$
\sum_{j=0}^N (2(N-j)+1)L_j^2
-2\sum_{j=0}^{N-1}(N-j)(L_j-L_{j+1})S_j .
$$

The second sum before its factor $-2$ equals $\sum_{j=0}^N(N-j)L_j^2-\sum_{j=1}^N L_j S_{j-1}$ by shifting one index. Thus the whole expression equals $S_N^2$. This proves (5) and the strict positivity used in (3).

The [optional script](verify.py) compares (4) and (5) by exact arithmetic on finite Taylor coefficients. The analytic proof does not depend on these checks.

## 5. Recovering a bound on every bounded open domain

It remains to pass from the trace per area to a finite domain. Simply replacing the diagonal of the full-plane Riesz mean by its period average inside an arbitrary domain would leave a linear error. We control this error by a positive term in the Dirichlet comparison.

Still take $|E-2m|\le1/2$. Write $P_a=1_{(-\infty,E)}(H_a)$ and $F_a=(E-H_a)_+$. The gap estimate in §2 gives

$$
F_a\ge\delta P_a,\qquad (H_a-E)_+\ge\delta(1-P_a),
\qquad \delta=1/4 .
$$

Write $X=\chi_\Omega$ and let $Q$ be the finite-rank projection onto the Dirichlet states below $E$, extended by zero to the plane. Then $Q\le X$. On this subspace the full-plane form agrees with the Dirichlet form. Subtracting the Dirichlet Riesz sum from $\operatorname{Tr}(X F_a X)$ gives the trace of $F_a$ on $X-Q$ plus the form trace of $(H_a-E)_+$ on $Q$. By the gap this is at least

$$
\begin{aligned}
\delta\operatorname{Tr}(Y-2QY+Q)
&=\delta\operatorname{Tr}\big(Y-Y^2+(Y-Q)^2\big)\\
&\ge\delta\int_\Omega\int_{\Omega^c}|P_a(x,y)|^2\,dy\,dx,\qquad
Y=X P_a X .
\end{aligned}
\tag{6}
$$

Here $\operatorname{Tr}(Y-Y^2)=\|(1-X)P_a X\|_{\rm HS}^2$. The positive compressions have finite trace by the kernel estimates below.

**Uniform kernel estimates.** There are $\rho,c_m>0$ depending on $m$ such that, for sufficiently small $\epsilon$,

$$
|P_a(x,y)|\ge c_m \quad (|x-y|\le\rho),\qquad
\|F_a(x,x)-\tau(F_a)\|_\infty\le C_m\epsilon.
\tag{7}
$$

To see this, the $L^2$ norm squared of an unperturbed resolvent row at any $x$ is $\sum_j |z-e_j|^{-2}/(2\pi)$ by the Landau projections. This bound is uniform on the contour. The Neumann series in §2 then gives $O_m(\epsilon)$ for the row $L^2$ norm of the resolvent difference, since the right factor multiplying $R$ in the difference has operator norm $O_m(\epsilon)$. Integration gives the same row estimate for the differences of both spectral projections and Riesz means. The unperturbed rows are uniformly bounded in $L^2$. Multiplying kernels using $P_a=P_a^2$ and $F_a=P_a F_a$ proves uniform $O_m(\epsilon)$ bounds on the kernel differences by Cauchy–Schwarz. These products also give the local trace formulas by Hilbert–Schmidt factorization. The unperturbed projection has diagonal $m/(2\pi)$ and continuous kernel of translation-invariant modulus by the oscillator representation and magnetic translations. The unperturbed Riesz diagonal is constant. This proves (7), with kernel statements understood almost everywhere.

**Averaging the error.** Put $f(x)=F_a(x,x)-\tau(F_a)$. This is periodic of mean zero. Let $U(h)=\int|1_\Omega(x+h)-1_\Omega(x)|\,dx$. Averaging a translated copy of $f$ over $C$, then changing variables, yields

$$
\left|\int_\Omega f\right|\le \frac{\|f\|_\infty}{|C|}\int_C U(h)\,dh.
$$

Choose a positive integer $q$ large enough that $C/q$ lies in the disk of radius $\rho$ about zero. The triangle inequality gives $U(h)\le q U(h/q)$, whence

$$
\int_C U(h)\,dh
\le q^3\int_{|r|\le\rho}U(r)\,dr
=2q^3\int_\Omega\int_{\Omega^c}1_{\{|x-y|\le\rho\}}\,dy\,dx .
$$

By (7), for small $\epsilon$ depending on $m,\Lambda$, this error in the Riesz trace is absorbed by (6). No boundary regularity or restriction on the location of $\Omega$ was needed. Consequently, by (3) and §4 for each $m\ge1$,

$$
\operatorname{Tr}(E-H_{a,\Omega})_+
\le |\Omega|\tau(F_a)
\le |\Omega|\frac{mE-m^2}{2\pi}
\le |\Omega|\frac{E^2}{8\pi}.
\tag{8}
$$

The last difference per area is $(E-2m)^2/(8\pi)$.

## 6. The intervening energies and higher orders

For the unperturbed field at any energy $u>0$, the same extension by zero, now just discarding the two nonnegative trace terms, gives the bound per area

$$
D_0(u)=\frac{1}{2\pi}\sum_{j\ge0}(u-2j-1)_+.
$$

Its deficit from $u^2/(8\pi)$ equals the squared distance to the nearest nonnegative even integer divided by $8\pi$. For $0<\epsilon<1$ the form inequality $H_{a,\Omega}\ge(1-\epsilon)H_{0,\Omega}-\epsilon$ follows by bounding the cross term with $\|a\|_\infty=\epsilon$. By min-max the perturbed Riesz sum per area is at most

$$
(1-\epsilon)D_0\!\left(\frac{E+\epsilon}{1-\epsilon}\right).
$$

On $1/2\le E\le E_{\max}$ outside the covered windows $|E-2m|\le1/2$, the unperturbed deficit is at least $1/(32\pi)$. The last display converges uniformly to $D_0(E)$ there, so the desired inequality holds for all sufficiently small $\epsilon$. For $0<E<1/2$ the form bound and $H_{0,\Omega}\ge1$ give zero trace for $\epsilon<1/4$. Only finitely many windows meet the chosen range. Taking the minimum of the corresponding smallness thresholds and the thresholds outside the windows proves (1) at order one.

Finally, for every $\gamma>1$ use

$$
(E-\lambda)_+^\gamma
=\gamma(\gamma-1)\int_0^E (E-u)^{\gamma-2}(u-\lambda)_+\,du
$$

for $\lambda\ge0$. Integration of the order-one bound gives exactly the coefficient in (1). The theorem requires no change to the threshold as $\gamma$ varies. It leaves large perturbations, general spatial dependence without a fixed period lattice, and unbounded energy ranges open.
