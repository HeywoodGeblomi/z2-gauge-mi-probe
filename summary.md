# Internal mutual information and the spectral gap

Run with `python3 probe.py` in this directory (NumPy, SciPy, Matplotlib; about 45 s). All parameters are pinned at the top of the script. The main system is a periodic ring with \(L=14\), \(J=1\), and no external measurement (\(\gamma=0\)). Additional sizes are \(L=8,10,12,16\). Entropies are in nats. No sampling or truncation is used; the only numerical errors are floating-point and eigensolver errors.

## Result

At \(\gamma=0\), the vacuum mutual information distinguishes the gapped and critical regimes. In the gapped regime it decays approximately as the square of the leading correlator. Its spatial decay rate approaches the **inverse spatial correlation length**, not the energy gap itself. Euclidean-time correlators recover the energy gap directly. This is a diagnostic of the vacuum, not evidence that information or observation creates the gap.

| Model | \(\Delta_0=E_1-E_0\) | \(\xi^{-1}_{\infty}\) | \(m_C\) | \(m_{\rm MI}\) | \(m_{\rm MI}\), strictly local | Min. WVHC ratio |
|---|---:|---:|---:|---:|---:|---:|
| \(\mathbb Z_2\), \(g/J=0.5\) | 0.000016654 | 0.693147 | 0.000135 | 0.000309 | 1.607257 | 1.428742 |
| \(\mathbb Z_2\), \(g/J=1\) | 0.112318 | 0 | 0.059487 | 0.067781 | 0.918799 | 1.585583 |
| \(\mathbb Z_2\), \(g/J=1.5\) | 1.001233 | 0.405465 | 0.493361 | 0.484309 | 1.740917 | 1.298111 |
| \(\mathbb Z_2\), \(g/J=2\) | 2.000033 | 0.693147 | 0.814186 | 0.788437 | 2.235432 | 1.145230 |
| \(\mathbb Z_2\), \(g/J=3\) | 4.000000 | 1.098612 | 1.233817 | 1.186841 | 2.870129 | 1.059178 |
| XX chain | 0.450692 | 0 | 0.112634 | 0.128067 | 0.287635 | 1.403010 |

\(m_C\) and \(m_{\rm MI}\) are least-squares fits of \(-\log|C(d)|\) and \(-\frac12\log I(d)\) over \(d=2,3,4,5\). \(C(d)=\langle\sigma^z_0\sigma^z_d\rangle_c\) for \(\mathbb Z_2\) and \(\langle X_0X_d\rangle_c\) for XX. For the critical and XX cases, these fitted exponential rates are only effective slopes over a short window. At \(g/J=0.5\), the dual-spin mutual information saturates because the parity-symmetric ground state is a cat state; the thermodynamic \(\xi^{-1}\) in that row refers to the connected decay within a symmetry-broken phase.

## Model and duality

The periodic ladder has bottom links \(b_i\), top links \(t_i\), and rungs \(r_i\), with \(i\in\mathbb Z/L\mathbb Z\):
\[
B_i=Z_{b_i}Z_{t_i}Z_{r_i}Z_{r_{i+1}},\qquad
H=-J\sum_i B_i-g\sum_i X_{r_i}.
\]
This is an anisotropic Kogut–Susskind ladder: only the rung electric fields enter the primary Hamiltonian. The full isotropic Hamiltonian is checked separately below.

The primary dual representation is
\[
B_i\longleftrightarrow\sigma_i^z\sigma_{i+1}^z,\qquad
X_{r_i}\longleftrightarrow\sigma_i^x,
\]
\[
H=-J\sum_i\sigma_i^z\sigma_{i+1}^z-g\sum_i\sigma_i^x.
\]
Consistency requires \(\prod_i B_i=+1\). The product of the bottom Gauss laws gives \(\prod_i X_{r_i}=\prod_i\sigma_i^x=P\).

- \(P=+1\): charge-free ladder, with both longitudinal Wilson loops fixed to \(+1\).
- \(P=-1\): the same ladder with a static \(\mathbb Z_2\) charge at each end of rung 0.
- The primary \(\Delta_0\) is \(E_1-E_0\) in the union of these two sectors, i.e. the full \(2^L\) dual space. The ground state is in the charge-free even sector at every coupling studied. The first excited state is in the odd sector.
- Restricting to the charge-free even sector alone gives a different, two-particle gap: **2.09789, 0.89572, 2.28111, 4.19579, 8.14904** for \(g/J=0.5,1,1.5,2,3\).

An alternative, fully local dual representation uses
\[
\tau_i^x=B_i,\qquad \tau_i^z=X_{b_i},\qquad
K=X_{t_i}X_{b_i}.
\]
Gauss's law gives \(X_{r_i}=\tau_{i-1}^z\tau_i^z\) and \(X_{t_i}=K\tau_i^z\). \(K\) is conserved. The full Kogut–Susskind Hamiltonian with electric terms on all links is
\[
H_{\rm KS}=-J\sum_i\tau_i^x-g\sum_i\tau_{i-1}^z\tau_i^z
-g(1+K)\sum_i\tau_i^z.
\]
Thus the full isotropic ladder is a mixed-field Ising model in the \(K=+1\) sector, which contains its absolute ground state. In the \(K=-1\) sector it is a transverse-field Ising model, but this representation orders the electric fields at large \(g\). The two transverse-field representations are Kramers–Wannier duals and agree exactly in the sector where the relevant global products are \(+1\); their other periodic sectors differ. The open ladder was also checked: its full Kogut–Susskind Hamiltonian contains longitudinal and boundary fields.

## Explicit link-lattice verification

For \(L=4\), the periodic ladder has \(2^{12}=4096\) link states. The Gauss-law projector leaves 32 states; fixing both longitudinal holonomies leaves 8, matching one dual parity sector. Both parity sectors and all five couplings were compared, including every eigenvalue in each sector.

- Maximum eigenvalue difference over all periodic and open, rung-only and full Kogut–Susskind checks: **\(2.49\times10^{-14}\)**.
- Operator-intertwining residual: at most \(1.11\times10^{-16}\).
- Reduced-density-matrix difference between independently obtained link and dual ground states: at most \(6.67\times10^{-16}\).
- Independent Jordan–Wigner spectra for \(L=8\)–16 agree with the numerical spectra to \(1.57\times10^{-13}\).

## Which algebras were measured?

1. **Dual-spin algebra**, \(A=\{0\}\), \(B=\{d\}\): the full algebra of each dual qubit. \(\sigma_i^x=X_{r_i}\) is local and gauge invariant. A single \(\sigma_i^z\) is a string operator, and
   \[
   \sigma_0^z\sigma_d^z=\prod_{j=0}^{d-1}B_j
   \]
   is an extended Wilson loop. Therefore this is a gauge-invariant but **nonlocal** algebra. It is the natural dual-spin calculation, but it must not be described as mutual information between two strictly local gauge-invariant regions.
2. **Strictly local algebra**:
   \[
   \mathcal R_i=\operatorname{Alg}\{B_i,X_{r_i},X_{r_{i+1}}\}.
   \]
   Its center is generated by \(X_{r_i}X_{r_{i+1}}\), so \(\mathcal R_i\simeq M_2\oplus M_2\). Its entropy includes both the classical entropy of the center and the quantum entropy within each sector. These algebras commute and form a tensor product for \(d\ge2\). At \(d=1\) they do not commute, so no tensor-product mutual information is assigned. The fit uses \(d=2,3,4\).
3. **Classical plaquette algebra**: the diagonal algebra generated by \(B_i\), evaluated for every \(d\).
4. **Two-site dual regions**: \(A=\{0,1\}\), \(B=\{d,d+1\}\), stored in `results.json`.

The maximal gauge-invariant algebra supported on all four links of a plaquette was also checked directly against link operators. On an \(L=6\) ladder in the alternative representation, the maximal algebras at \(d=2\) share a central operator through Gauss's law, so their joint algebra is not a tensor product. At \(d=3\) they do form a tensor product, and the link and dual mutual informations agree: \(0.68309272559766\), with difference \(1.55\times10^{-15}\).

## Spatial decay, dispersion, and Euclidean time

The infinite-chain dispersion is
\[
\epsilon(k)=2\sqrt{g^2+J^2-2gJ\cos k},\qquad
\Delta_\infty=2|g-J|.
\]
Expanding \(\epsilon(k)^2=\Delta_\infty^2+v^2k^2+O(k^4)\) gives \(v=2\sqrt{gJ}\). Setting \(k=i\kappa\) gives the exact relation
\[
\xi^{-1}=\kappa=|\log(g/J)|
=\operatorname{arcosh}\!\left(1+\frac{\Delta_\infty^2}{2v^2}\right).
\]

| \(g/J\) | \(v\) | \(\Delta_\infty/v\) | \(\operatorname{arcosh}(1+\Delta_0^2/2v^2)\) | \(\xi^{-1}\) | \(m_{\rm MI}/m_C\) |
|---|---:|---:|---:|---:|---:|
| 1.5 | 2.4495 | 0.40825 | 0.40596 | 0.40547 | 0.9817 |
| 2 | 2.8284 | 0.70711 | 0.69316 | 0.69315 | 0.9684 |
| 3 | 3.4641 | 1.15470 | 1.09861 | 1.09861 | 0.9619 |

The fitted rates remain above the asymptotic values because of algebraic prefactors and finite-size effects. Going from \(L=14\) to \(L=16\) does not remove these deviations: at \(L=16\), \(m_{\rm MI}=0.50942,0.79988,1.18951\) for the three gapped couplings. The ratio \(m_{\rm MI}/m_C\) being close to 1 supports \(I(d)\sim C(d)^2\). The Wolf–Verstraete–Hastings–Cirac inequality itself is only a lower bound; it does not prove this scaling.

Strictly local operators preserve \(P\) and create pairs of excitations. Their correlations are expected to decay asymptotically at \(2\xi^{-1}\), and their mutual information at \(4\xi^{-1}\). The measured strictly local \(m_{\rm MI}\) is larger than \(2\xi^{-1}\) in the fitted window and varies strongly with distance, so these short chains do not establish that asymptotic rate precisely. The qualitative result is clear: **the extracted spatial rate depends on the chosen algebra**.

Euclidean rates below are \(-\partial_\tau\log C(\tau)\). The zero-momentum sum \(L^{-1/2}\sum_i\sigma_i^z\) isolates the lowest excitation; the local plaquette \(B_0\) sees only the even sector.

| Model | \(\tau\) | \(\Delta_0\) | Rate, \(\sum_i\sigma_i^z\) | Rate, \(B_0\) | Even-sector gap |
|---|---:|---:|---:|---:|---:|
| 0.5 | 4.767 | 0.000016654 | 0.0000167 | 2.38625 | 2.09789 |
| 1 | 10 | 0.1123176 | 0.1123176 | 0.895991 | 0.895716 |
| 1.5 | 9.988 | 1.0012332 | 1.0012332 | 2.282992 | 2.281110 |
| 2 | 5 | 2.0000333 | 2.0000333 | 4.351413 | 4.195785 |
| 3 | 2.5 | 4.0000002 | 4.0000002 | 8.830351 | 8.149044 |
| XX | 22.188 | 0.4506918 | — | 1.780168 | — |

For XX, the local operator \(X_0\) gives \(0.4506918\). Krylov evolution agrees with dense \(L=8\) diagonalization to \(1.95\times10^{-14}\) in the effective rates.

## Critical and ordered benchmarks

The XX benchmark is
\[
H_{\rm XX}=-\sum_i(X_iX_{i+1}+Y_iY_{i+1}),
\]
a \(c=1\) chain with global \(U(1)\) symmetry. It is **not** a \(U(1)\) gauge theory and not 4D Maxwell theory. Its gap is taken in the full Hilbert space; the ground state has magnetization zero, and the first excited states have magnetization \(\pm2\).

Using the chord distance \((L/\pi)\sin(\pi d/L)\), \(I\propto\chi^{-\alpha}\) fits the critical data much better than an exponential:

| Model | \(\alpha\) for \(I\) | Log-RMSE, chord power law | Log-RMSE, exponential |
|---|---:|---:|---:|
| Critical \(\mathbb Z_2\) | 0.5608 | 0.00028 | 0.03138 |
| XX | 1.0591 | 0.00475 | 0.05892 |

The critical \(\mathbb Z_2\) value is close to \(1/2\): the Ising order-parameter correlator decays as \(\chi^{-1/4}\), and mutual information scales as its square. Both critical gaps close approximately as \(1/L\): \(L\Delta_0=1.5724\) for critical \(\mathbb Z_2\) and \(6.3097\) for XX at \(L=14\).

At \(g/J=0.5\), the splitting between the two lowest states falls from \(1.456\times10^{-3}\) at \(L=8\) to \(3.874\times10^{-6}\) at \(L=16\). The next excitation is \(2.09789\) above the ground state at \(L=14\). In the parity-symmetric ground state, \(I\) stays near \(0.619\). An equal superposition of the two lowest states, with \(\langle\sigma^z\rangle=0.96468\), has decaying mutual information, with fitted \(m_{\rm MI}=1.5978\). That superposition is not an exact finite-\(L\) eigenstate. The labels "confined" and "deconfined" describe the electric-dominated and magnetic-dominated regimes of this narrow ladder; a one-dimensional ladder does not have the two-dimensional topological deconfined phase of the earlier torus.

## Wolf–Verstraete–Hastings–Cirac bound

The tested inequality is
\[
I(A:B)\ge\frac{|\langle M_AM_B\rangle-\langle M_A\rangle\langle M_B\rangle|^2}{2\|M_A\|^2\|M_B\|^2},
\]
equation (5) of Wolf et al., [arXiv:0704.3906](https://arxiv.org/abs/0704.3906). All nine pairs of dual Pauli operators, sixteen pairs of strictly local operators, and the classical plaquette pair were tested wherever the corresponding algebras form a tensor product. Across all five sizes, **1,970 checks gave zero violations**. Correlators below \(10^{-12}\), which vanish by symmetry, were recorded without a ratio; the inequality was still checked directly for these correlators. The overall minimum ratio was **1.05918**. Mutual information computed from entropies agrees with relative entropy to \(4.18\times10^{-15}\).

## Comparison with the November 25 test

The November 25 value \(\Delta_0=4.7755\) came from a different system: a \(3\times3\) \(\mathbb Z_2\) torus with electric terms on every link, at \(h=1\). Its lowest excitation was a torelon, while the plaquette channel started at \(7.096\). Monitoring plaquettes there produced a Liouvillian relaxation gap that was zero at \(\gamma=0\), peaked at about \(0.31\,\Delta_0\) on the \(2\times2\) torus, and decreased under stronger monitoring.

Here no monitoring is applied. The internal mutual information is a property of the stationary vacuum and tracks spatial correlations. It therefore avoids the external-measurement problem, but it does not reverse the earlier conclusion: the gap is already present without measurement.

## Physics and philosophy

- **Physics:** spectra, correlations, and mutual information are computed properties of a specified Hamiltonian and state. The relation between spatial and temporal decay depends on the lattice dispersion. Only in a Lorentz-invariant continuum with \(v=1\) does the inverse correlation length equal the mass.
- **Philosophy:** interpreting mutual information as regions "observing" each other is an interpretation. Nothing here establishes a causal direction from information to the mass gap, or a threshold at which observation creates it.
- **Scope:** this is a discrete \(\mathbb Z_2\) ladder in \(1+1\) dimensions. It is not evidence for or against the four-dimensional Yang–Mills existence and mass-gap problem.
- **Algebra dependence:** mutual information is unambiguous only after the two algebras are specified. Different choices of local or extended gauge-invariant algebras give different decay rates. Also, an upper bound on mutual information implies an upper bound on correlations; the converse requires controlling all observables.
