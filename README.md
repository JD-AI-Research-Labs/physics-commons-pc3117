# Sharp spectral bounds for weak periodic variations of a magnetic field

A partial result on [Physics Commons PC-3117](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3117), the arbitrary-field problem of [Timo Weidl](https://publications.mfo.de/bitstream/handle/mfo/3107/OWR_2009_06.pdf#page=65).

For charged spinless particles in a planar region with a hard wall, how many low-energy states can an inhomogeneous magnetic field create? The proposed upper bound for the sum of their energy deficits uses the free-particle coefficient. We prove it for **every bounded open planar region** under sufficiently small periodic variations of a positive constant magnetic field $B$.

Choose any finite energy ceiling $E_{\max}>0$ and any fixed period lattice. A smooth periodic zero-mean field increment of sufficiently small sup norm is allowed, with the vector potential defined on the plane. For every $0<E\le E_{\max}$ and $\gamma\ge1$,

$$
\sum_j (E-\lambda_j)_+^\gamma
\le \frac{|\Omega|}{4\pi(\gamma+1)}\,E^{\gamma+1}.
$$

The smallness threshold may depend on $B$, the lattice and the chosen ceiling. It is independent of the region, exponent and energy below that ceiling. The result gives no explicit amplitude threshold. Large or general nonperiodic perturbations and a uniform bound without an energy ceiling remain open.

## Why the Landau gaps matter

At $\gamma=1$ the constant-field sum per area in the plane reaches the proposed bound at $E=2mB$ for each positive integer $m$. A negative direction of the energy response there could have produced a counterexample. We derive a sum of squares that proves **strict positivity at every nonzero spatial frequency and every filling**. This lowers the sum of energy deficits for weak perturbations.

Two steps are important for turning this sign into a bound for finite regions. The expansion error is controlled relative to the mean squared perturbation. The spectral gap also gives a positive cost for restricting the plane projection to a region. This cost controls the mismatch between the local diagonal and its period average even for regions that cut across the period cells.

## Verification

The [paper](paper.md) gives an analytic proof, using [Mehler's formula](https://dlmf.nist.gov/18.18#E28) to sum the transitions between Landau levels. Run `python3 verify.py` with Python 3.9 or later and the standard library for an optional check. The script compares the original response and the positive representation through Taylor degree 32 at ten fillings using rational arithmetic. [Recorded output](check_output.txt) · [Work log](log.md) · [Licenses](LICENSE.md)

Physics Commons lists expert review. Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex with GPT-6 and a delegated Codex agent searched the literature, developed the proof, wrote the materials and ran the calculations. No independent human verification is claimed.
