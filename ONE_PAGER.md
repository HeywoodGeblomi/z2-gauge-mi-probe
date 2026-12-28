# The vacuum didn't need an audience

**We tried to prove an observer creates the mass gap. The vacuum told us to get out of the way—and handed us a sharper diagnostic.**

### What died (and why that's good) — [Physics]
On November 25, external monitoring of a 3×3 ℤ₂ torus failed both locked criteria. The Hamiltonian gap, Δ₀ = 4.7755, was already there at monitoring rate γ = 0. Monitoring (γ > 0) produced only a relaxation rate that slid with γ and never locked onto Δ₀. A bad hypothesis died on schedule; a better question survived.

### What survived — [Physics]
Drop the external detector. In a Poincaré-invariant continuum vacuum, fix two gauge-invariant algebras on strictly spacelike-separated regions and ask how much each knows about the other:

**I(A:B) = S(ρ_AB ‖ ρ_A ⊗ ρ_B).**

Under standard split conditions this mutual information is UV-finite. It is gauge-invariant and unchanged when both regions undergo the same Poincaré transformation. Wolf–Verstraete–Hastings–Cirac (2008) give, for bounded observables,

**I(A:B) ≥ |⟨M_A M_B⟩ − ⟨M_A⟩⟨M_B⟩|² / (2 ‖M_A‖² ‖M_B‖²).**

Thus an upper bound on I bounds every connected correlator between those algebras.

### What the calculation shows — [Physics]
Exact diagonalization, periodic ring L = 14, J = 1, γ = 0:

| Model | Δ₀ | ξ⁻¹∞ | m_MI | m_MI, local |
|---|---:|---:|---:|---:|
| ℤ₂, g/J = 1 (critical) | 0.112 | 0 | 0.068 | 0.919 |
| ℤ₂, g/J = 1.5 (gapped) | 1.001 | 0.405 | 0.484 | 1.741 |
| ℤ₂, g/J = 2 (gapped) | 2.000 | 0.693 | 0.788 | 2.235 |
| ℤ₂, g/J = 3 (gapped) | 4.000 | 1.099 | 1.187 | 2.870 |
| XX chain (gapless) | 0.451 | 0 | 0.128 | 0.288 |

Here m_MI is the fitted slope of −½ log I(d) over d = 2–5 (d = 2–4 for local algebras). Gapped ℤ₂ data decay approximately exponentially. Critical ℤ₂ and XX data fit power laws in the chord distance far better; their exponential fits are merely short-window slopes, and their finite-size gaps close as L grows. The XX chain has a global U(1) symmetry; it is not a U(1) gauge theory.

At L = 4, the explicit link lattice with Gauss's law matches the dual spectrum to within 2.49×10⁻¹⁴. Across L = 8–16, **1,970/1,970** tested WVHC inequalities hold.

### Two traps we refuse to step in — [Physics]
1. **Space is not Euclidean time.** On this non-relativistic lattice, spatial decay tracks ξ⁻¹ = log(g/J), not Δ₀. The fitted rates still sit 8–20% above ξ⁻¹ because of prefactors and finite size. Euclidean-time decay of the zero-momentum dual-spin correlator recovers Δ₀ to at least seven significant digits for g/J ≥ 1. The two quantities coincide only in a Lorentz-invariant continuum with unit velocity.
2. **Name your algebra.** The dual-spin algebra includes extended Wilson loops. Strictly local plaquette algebras couple to pairs of excitations and lose mutual information faster. There is no algebra-free number to quote.

### Highest and best use — [Physics vs. Philosophy]
**Physics:** Use I(A:B) as an observer-free diagnostic distinguishing gapped from gapless vacua, and as a testbed for algebraic entanglement in gauge theories. The same dynamics produces the gap and the decay of information; this calculation establishes no causal arrow from one to the other.

**Philosophy:** If "field sensitivity as mutual observation" deserves a respectable formulation, this is it: correlations intrinsic to the vacuum, with no privileged observer. That reading is an interpretation, not an additional prediction.

**Scope:** This is a finite 1+1-dimensional ℤ₂ lattice gauge ladder; its primary Hamiltonian has electric terms only on the rungs. It is not 4D SU(3) Yang–Mills and proves nothing about the Jaffe–Witten existence and mass-gap problem.
