# Mutual-information probe for a finite ℤ₂ lattice gauge ladder

**v0.1**

This bundle computes ground-state mutual information, correlations, and spectral gaps of a periodic ℤ₂ lattice gauge ladder at zero external measurement (γ = 0). It compares the gapped, critical, and ordered regimes of the ladder with a critical XX chain. The calculation uses full finite Hilbert spaces, without Monte Carlo sampling or truncation. The main ring has L = 14 and J = 1; additional sizes are L = 8, 10, 12, and 16. A full run takes about 45 seconds on the original machine.

See [ONE_PAGER.md](ONE_PAGER.md) for an overview and [summary.md](summary.md) for the model definitions, conventions, and detailed results.

## Reproduce with Docker

From this directory:

```bash
docker build -t mutual-info-probe:v0.1 .
docker run --name mutual-info-run mutual-info-probe:v0.1
mkdir -p output
docker cp mutual-info-run:/app/results.json output/
docker cp mutual-info-run:/app/mi_vs_gap.png output/
docker rm mutual-info-run
```

The default container command runs `python probe.py`. To run the same calculation with the full verification checks:

```bash
docker run --rm mutual-info-probe:v0.1 ./run.sh
```

Or build, run, verify, and copy the verified outputs into this directory in one command:

```bash
./run.sh --docker
```

The image uses Python 3.13.5 and runs as a non-root user. Building requires network access to download the base image and Python packages; running the container does not.

## Reproduce with Python

Python 3.12 or newer is required by the pinned NumPy and SciPy releases. The reference environment is Python 3.13.5 with NumPy 2.5.5, SciPy 1.18.1, and Matplotlib 3.11.2.

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
PYTHON=python ./run.sh
```

`./run.sh` runs the calculation in a temporary directory and replaces `results.json` and `mi_vs_gap.png` only if every check passes. It exits nonzero unless:

- all recorded Wolf–Verstraete–Hastings–Cirac checks across the five lattice sizes pass (1,970; see below);
- every recorded link-versus-dual cross-check residual, including eigenvalue and reduced-density-matrix differences, is below 10⁻¹²;
- the analytic-spectrum and Euclidean-time checks pass, and the plot is a valid PNG;
- all results agree with `reference_results.json`, excluding runtime, using the cross-platform tolerances described below.

The wrapper also requires the dependency versions listed in `requirements.txt`. Use `./run.sh --check-only` to verify existing outputs without recomputing them. Running `python probe.py` directly regenerates both outputs next to the script without the additional wrapper checks.

### Cross-platform verification

Different CPU and BLAS implementations produce slightly different floating-point results. The reference comparison uses an absolute tolerance of 10⁻⁹ plus a relative tolerance of 10⁻⁷ for physical quantities. Discrete parameters and the structure of the output must match exactly. The link-versus-dual eigenvalue and density-matrix checks still require residuals below 10⁻¹², and every recorded WVHC ratio must still be at least 1.

Logarithmic slopes, fits, and WVHC ratios amplify small absolute errors when their inputs are small. At L = 14, these derived values are recomputed from their own inputs, and their comparison tolerances account for the differences in those inputs. Ratios and logarithmic fits involving values below 10⁻¹² in magnitude are not compared directly with the reference; the underlying values and the WVHC inequalities are still checked.

The probe records a WVHC ratio when |C| ≥ 10⁻¹², giving a stable total of 1,970 ratios. The initial release used 10⁻¹⁴ and recorded one additional ratio, at L = 16 and g/J = 2, for a correlator that vanishes by symmetry and whose roundoff lay near that threshold. The inequality itself is still checked for every correlator whose ratio is omitted. No reported spectral gap, mutual information, or decay rate changes because of this threshold.

The periodic XX ring has a unique ground state at zero magnetization for each tested size, L = 8, 10, 12, 14, and 16. This follows from the Jordan–Wigner boundary condition, which depends on the number of fermions. Some excited XX levels are degenerate, so the magnetization of an individual excited eigenvector depends on the basis chosen by the eigensolver. Their energies are compared directly; magnetization weights are compared as sums over the complete first excited multiplet, and the partially recorded second excited multiplet is checked for normalization and allowed magnetization sectors.

## Results and verification

In the reference data, the explicit L = 4 link-lattice Hamiltonian with Gauss's law agrees with the dual Hamiltonian to a maximum eigenvalue difference of 2.49×10⁻¹⁴. All 1,970 tested correlation bounds hold, with a minimum ratio of mutual information to the bound of 1.05918.

The primary ladder Hamiltonian is anisotropic: H = −J Σᵢ Bᵢ − g Σᵢ Xᵣᵢ, with electric terms only on the rungs. Its reported gap Δ₀ is taken over the union of the charge-free sector and a sector with static charges; the charge-free sector alone has a different gap. The full Kogut–Susskind Hamiltonian is included in the cross-checks. See [summary.md](summary.md).

Spatial mutual-information decay measures the inverse correlation length, which on this lattice differs from the energy gap. The dual-spin algebra contains extended Wilson loops; results for strictly local gauge-invariant algebras are reported separately. The XX benchmark has a global U(1) symmetry and is not a U(1) gauge theory.

## Scope

This is a finite 1+1-dimensional discrete ℤ₂ lattice gauge model. It is not four-dimensional SU(3) Yang–Mills, and it makes no claim to prove existence or a mass gap for the Jaffe–Witten problem. The finite lattice is not Poincaré-invariant; the corresponding continuum formulation uses mutual information between gauge-invariant algebras on separated spacetime regions. Mutual information is a diagnostic of the vacuum. These calculations do not show that observation or information creates a mass gap. Interpreting mutual information as regions observing one another is a philosophical interpretation.

## Files

| File | Contents |
|---|---|
| `README.md` | This guide |
| `ONE_PAGER.md` | One-page overview of the findings and their interpretation |
| `summary.md` | Detailed scientific summary |
| `probe.py` | Complete numerical calculation and plotting script |
| `run.sh` | Executable reproduction and verification wrapper |
| `verify.py` | Invariant checks and comparison against the reference data |
| `results.json` | Generated numerical results, parameters, and package versions |
| `reference_results.json` | Fixed copy of the original v0.1 numerical results |
| `mi_vs_gap.png` | Generated figure |
| `requirements.txt` | Pinned Python dependencies, including transitive dependencies |
| `Dockerfile` | Container build definition |
| `.dockerignore` | Restricts the Docker build context to the files needed to run and verify |
| `LICENSE` | MIT License |
| `SHA256SUMS` | SHA-256 checksums of the published calculation, results, figure, and summaries |
| `.github/workflows/ci.yml` | Python and Docker verification on GitHub Actions |

## References

- M. M. Wolf, F. Verstraete, M. B. Hastings, and J. I. Cirac, *Area laws in quantum systems: mutual information and correlations*, Phys. Rev. Lett. **100**, 070502 (2008), [arXiv:0704.3906](https://arxiv.org/abs/0704.3906).
- H. Casini, M. Huerta, and J. A. Rosabal, *Remarks on entanglement entropy for gauge fields*, Phys. Rev. D **89**, 085012 (2014), [arXiv:1312.1183](https://arxiv.org/abs/1312.1183).

## License

MIT License; see [LICENSE](LICENSE).
