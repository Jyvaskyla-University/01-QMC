# Reproducing the QMCPACK results of the water–methane FN-DMC benchmark

*Final report — generated from `results.csv` by `make_report.py` (all numbers below are computed from the data; literature values are taken from Della Pia et al., J. Chem. Phys. **163**, 104110 (2025) and its Supporting Information).*

## 1. Summary

The goal was to reproduce, with QMCPACK 4.4.0 on a local cluster, the fixed-node DMC interaction energy and total energies of the methane–water dimer that the paper obtained with eleven codes, for the four pseudopotential-localization schemes (locality approximation LA, T-move TM, determinant locality approximation DLA, determinant T-move DTM).

**Main results** (zero-time-step limit, 6 time steps 0.0025–0.08 a.u., interaction energy fitted directly):

| scheme | quadratic, 6 points [meV] | cubic, 6 points [meV] | quadratic, τ ≤ 0.04 [meV] | paper cross-code mean ± RMS scatter (Table S5) |
|---|---|---|---|---|
| LA | -19.9 ± 26.1 | 7.1 ± 37.7 | 3.6 ± 35.0 | -27.5 ± 7.1 (8 codes) |
| TM | -29.4 ± 1.9 | -27.4 ± 2.7 | -27.8 ± 2.5 | -27.1 ± 2.0 (9 codes) |
| DLA | -27.5 ± 2.0 | -27.1 ± 2.9 | -27.3 ± 2.6 | -29.1 ± 1.2 (9 codes) |
| DTM | -30.7 ± 1.9 | -26.6 ± 2.9 | -27.4 ± 2.6 | -27.9 ± 0.8 (4 codes) |

CCSDT(Q) reference: -26.6 meV (SI Section S3).  LA received only first-pass sampling, so its interaction energy is not informative (see Section 5.4).

**Conclusions in brief**

1. **The workflow reproduces the paper's total energies for the recommended schemes.** For DLA and DTM all six total energies lie within 1.1 cross-code standard deviations of the paper's means (largest |z| = 1.1); for TM within 2.6 (largest |z| = 2.6, the dimer).
2. **The interaction energies of TM, DLA and DTM agree with the paper and with CCSDT(Q) at the level of our precision (about 2 meV).** With the pre-planned quadratic fit they are -29.4 ± 1.9, -27.5 ± 2.0 and -30.7 ± 1.9 meV; the three values are mutually consistent (weighted mean -29.2 ± 1.1 meV, χ² = 1.3 for 2 degrees of freedom, assuming independent errors).
3. **The extrapolation model matters at the 1–4 meV level.** Cubic fits or excluding τ = 0.08 move the three values to −26.6…−27.8 meV (all within 0.5 σ of CCSDT(Q)), while the quadratic six-point fit moves DTM by 4.1 meV. This systematic is comparable to the statistical error and is reported separately in Section 5.2.
4. **Our statistical errors are small enough to resolve the paper's code-to-code scatter in the total energies** (2–4× smaller for TM/DLA/DTM) **but not in the interaction energy** (comparable to it: Section 5.3).
5. **LA is the problematic scheme, as in the paper.** Our LA totals lie 1.4–2.7 mHa below the paper's means (3–4 cross-code σ), one LA run shows population spikes, and the LA interaction energy extrapolation is unstable. LA was not sampled beyond the first pass.

## 2. Methodology

**System and reference setup (identical to the paper).** Water–methane dimer, water and methane monomers with the monomer geometries cut out of the dimer; geometries and the ccECP pseudopotential files are those published by the authors (github.com/zenandrea/DMC-reproducibility). Valence electrons: 16 (dimer), 8 (each monomer). Basis ccECP-cc-pVTZ. Single Slater determinant with LDA orbitals (Perdew–Zunger) from PySCF, computed with density fitting; the same determinant is used by all four schemes, so DLA and DTM do not depend on the Jastrow factor.

**Trial wave function.** One-body and two-body B-spline Jastrow factors (size 8, cutoffs 6 and 8 bohr) and a three-body polynomial electron–electron–nucleus term (cutoff 4 bohr), following the Nexus settings of the authors' QMCPACK input scripts.

**Jastrow optimization.** Linear method (`OneShiftOnly`), 1,000,000 samples per iteration, 24 iterations in two stages: one- and two-body parameters first (4 + 8 iterations, `variational_subset`), then all parameters including the three-body term (4 + 8 iterations). The optimization is run separately for DLA = yes (DLA, DTM) and DLA = no (LA, TM), because the localization changes the effective Hamiltonian already in VMC (the same choice the authors made). The wave function used for DMC is the lowest-energy parameter set among the second half of the iterations with variance/|E| < 0.04.

**DMC.** QMCPACK batched drivers: VMC to generate walkers, a short DMC at τ = 0.02 to remove the VMC→DMC transient, then production DMC. Six time steps τ = 0.0025, 0.005, 0.01, 0.02, 0.04, 0.08 a.u., imaginary time per block fixed at 0.5 a.u. (steps per block ∝ 1/τ), the first 20 blocks of each production run discarded, 1,600 walkers per run, ZSGMA branching cutoff, T-move variant `v1` for TM/DTM, `DLA` attribute for DLA/DTM. Scheme settings: LA = (DLA no, no T-move); TM = (no, v1); DLA = (yes, no T-move); DTM = (yes, v1).

**Sampling and replicas.** Each point (system, scheme, τ) for TM, DLA and DTM consists of one first-pass run (400 production blocks incl. equilibration) and four independent replicas of 7555 blocks, run with explicit non-overlapping random-number seeds (QMCPACK assigns one prime-number seed per thread starting at the seed offset; the replicas use offsets 42, 84, 126 and 168, verified in the logs to give disjoint prime ranges). LA has the first-pass run only. Replicas are combined with inverse-variance weights.

**Statistics and extrapolation.** Block energies are analysed with `qmca` (autocorrelation-aware errors). The interaction energy E(τ) = E_dimer − E_methane − E_water is formed at every time step (the errors of the three independent runs add in quadrature) and fitted with a weighted polynomial in τ; the intercept is the τ → 0 value, as in the paper's Section S5. The pre-specified analysis is the six-point quadratic fit; the cubic fit and the fit without τ = 0.08 are reported as sensitivity checks. Total energies are fitted the same way.

**Comparison with the paper.** The paper reports for every scheme the mean and the standard deviation *across codes* (its Eq. 4 includes each code's own statistical error). We compare against that spread; we also compare with QMCPACK's own published values (SI Tables S1–S4) using the same polynomial degree the authors used for each entry. A z-score uses the combined uncertainty z = Δ/√(σ_ours² + σ_ref²).

## 3. Computational setup

| item | value |
|---|---|
| QMC code | QMCPACK 4.4.0 (commit `2601d62e353934f1526cab1f67f30b6672b7c76f`), serial (non-MPI) OpenMP build, real, batched drivers |
| Toolchain | conda-forge GCC 15.3 against a glibc-2.17 sysroot (exact package set in `conda-linux-64.lock`), `-march=native` built on a compute node |
| Orbitals | PySCF 2.15.1 (conda lock), `basis=ccecp-ccpvtz`, `ecp=ccecp`, `xc=lda,pz`, density fitting; export with QMCPACK's `PyscfToQmcpack.py` and `convert4qmc -orbitals` |
| Analysis | Nexus 2.4.0 (`qmca`), Python 3.12.3, NumPy 2.5.4 |
| Cluster | Oberon (2 × Intel Xeon Gold 6148, 40 cores and ~376 GB per node), Slurm, partition `normal` (3-day limit, 12 nodes per job); one node and 40 OpenMP threads per job |
| Storage | project, runs and results on the work file system (`/n/work`); software on the home file system |
| Workflow code | `qmcflow` (generation, submission, status/lost detection, wavefunction selection, collection, fitting, planning), project `methane_water_dmc` |
| Reproducibility records | exact conda lock, pinned QMCPACK commit, checksums of geometries and pseudopotentials (`MANIFEST.sha256`), `VERSIONS.md` |
| Compute used | 288 DMC runs, 625 node-hours in total (≈ 24992 core-hours); longest run 17.3 h

Node-hours by scheme: LA 2 (18 runs), TM 244 (90 runs), DLA 134 (90 runs), DTM 245 (90 runs).  By system: dimer 353, methane 127, water 144.

## 4. Data quality and validation

| check | outcome |
|---|---|
| Completeness | 288 of 288 expected DMC runs finished (3 schemes × 3 systems × 6 time steps × 5 runs = 270, plus the 18 first-pass LA runs) |
| Variance/|E| of every run | between 0.014 and 0.026 (limit used: 0.04) |
| Replica consistency | 54 points with ≥ 3 runs: mean χ²_red = 1.05 (expected ≈ 1); 9% above 2, 2% above 3; worst: DLA water τ=0.0025 with χ²_red = 4.0 (n = 5) |
| Pull distribution of replicas | standard deviation 1.01 (expected 1), see Figure 4: the quoted error bars are realistic |
| Spike scan of block energies (`inspect --all`) | one run with spikes: LA methane τ = 0.005 (10 blocks, mean shift −4.25 mHa); its error bar (4.6 mHa) gives it negligible weight in the fit |
| Extrapolation quality (quadratic, 6 points) | χ²_red: LA 0.67, TM 0.40, DLA 0.19, DTM 1.34 |
| Sensitivity to the fit model | see Table 2 |

![replica pulls](figures/fig4_replica_pulls.png)

*Figure 4: normalised deviations of the replicas of each point from their weighted mean, compared with a unit normal distribution.*

## 5. Results

### 5.1 Time-step dependence

The interaction energy depends strongly on the time step, so the extrapolation is essential:

| τ [a.u.] | TM | DLA | DTM |
|---|---|---|---|
| 0.0025 | -29.0 ± 2.4 | -27.3 ± 2.5 | -30.4 ± 2.5 |
| 0.005 | -32.6 ± 2.3 | -29.4 ± 2.5 | -35.9 ± 2.4 |
| 0.01 | -35.7 ± 2.3 | -32.2 ± 2.5 | -42.0 ± 2.4 |
| 0.02 | -41.6 ± 2.4 | -34.0 ± 2.5 | -51.8 ± 2.5 |
| 0.04 | -51.7 ± 2.6 | -44.1 ± 2.6 | -63.5 ± 2.6 |
| 0.08 | -82.6 ± 2.7 | -70.5 ± 2.8 | -96.9 ± 2.8 |

(E_int in meV, errors from the weighted combination of replicas.) At the smallest time step the three schemes already lie within 3.2 meV of one another and close to their extrapolated values; at τ = 0.08 the bias reaches 70–97 meV, which is why the six-point quadratic fit is sensitive to that point.

![Eint vs tau](figures/fig1_eint_vs_tau.png)

*Figure 1: interaction energy per time step with the three extrapolations; the orange band is the paper's cross-code mean ± RMS scatter, the diamond is QMCPACK's published value.*

### 5.2 Interaction energy at τ → 0

**Table 2. Extrapolated interaction energy [meV] and fit quality**

| scheme | quadratic, 6 pts | χ²_red | cubic, 6 pts | χ²_red | quadratic, τ ≤ 0.04 | χ²_red | spread of the three fits |
|---|---|---|---|---|---|---|---|
| LA | -19.9 ± 26.1 | 0.67 | 7.1 ± 37.7 | 0.51 | 3.6 ± 35.0 | 0.50 | 27.0 |
| TM | -29.4 ± 1.9 | 0.40 | -27.4 ± 2.7 | 0.11 | -27.8 ± 2.5 | 0.14 | 2.0 |
| DLA | -27.5 ± 2.0 | 0.19 | -27.1 ± 2.9 | 0.26 | -27.3 ± 2.6 | 0.27 | 0.5 |
| DTM | -30.7 ± 1.9 | 1.34 | -26.6 ± 2.9 | 0.09 | -27.4 ± 2.6 | 0.16 | 4.1 |

**Table 3. Comparison with the paper** (z = Δ/√(σ_ours² + σ_ref²); positive Δ means ours is less bound)

| scheme | fit | ours [meV] | paper cross-code mean (RMS) | z | paper QMCPACK (S1) | z | CCSDT(Q) −26.6: Δ [meV] (Δ/σ_ours) |
|---|---|---|---|---|---|---|---|
| TM | quad, 6 pts | -29.4 ± 1.9 | -27.1 (2.0) | -0.8 | -24.5 ± 0.9 | -2.4 | -2.8 (-1.5 σ) |
| TM | cubic | -27.4 ± 2.7 | -27.1 (2.0) | -0.1 | -24.5 ± 0.9 | -1.0 | -0.8 (-0.3 σ) |
| TM | quad, τ≤0.04 | -27.8 ± 2.5 | -27.1 (2.0) | -0.2 | -24.5 ± 0.9 | -1.3 | -1.2 (-0.5 σ) |
| DLA | quad, 6 pts | -27.5 ± 2.0 | -29.1 (1.2) | +0.7 | -28.9 ± 0.3 | +0.7 | -0.9 (-0.5 σ) |
| DLA | cubic | -27.1 ± 2.9 | -29.1 (1.2) | +0.6 | -28.9 ± 0.3 | +0.6 | -0.5 (-0.2 σ) |
| DLA | quad, τ≤0.04 | -27.3 ± 2.6 | -29.1 (1.2) | +0.6 | -28.9 ± 0.3 | +0.6 | -0.7 (-0.3 σ) |
| DTM | quad, 6 pts | -30.7 ± 1.9 | -27.9 (0.8) | -1.4 | -29.0 ± 1.1 | -0.8 | -4.1 (-2.1 σ) |
| DTM | cubic | -26.6 ± 2.9 | -27.9 (0.8) | +0.4 | -29.0 ± 1.1 | +0.8 | -0.0 (-0.0 σ) |
| DTM | quad, τ≤0.04 | -27.4 ± 2.6 | -27.9 (0.8) | +0.2 | -29.0 ± 1.1 | +0.6 | -0.8 (-0.3 σ) |

**Mutual consistency of TM, DLA and DTM** (errors treated as independent): weighted mean -29.2 ± 1.1 meV (quadratic, χ² = 1.3), -27.0 ± 1.6 meV (cubic, χ² = 0.0), -27.5 ± 1.5 meV (τ ≤ 0.04, χ² = 0.0), all for 2 degrees of freedom. The central values of the three schemes span 3.2, 0.7 and 0.5 meV respectively, i.e. about the size of one statistical error. *Caveat:* DLA and DTM share the same optimized wave function and the same random-number seeds, and TM and LA likewise, so the errors of different schemes are positively correlated and the differences between schemes are better determined than the independent-error test suggests.

![summary](figures/fig2_eint_summary.png)

*Figure 2: extrapolated interaction energies (three fit models) against the paper's cross-code band, QMCPACK's published value and the CCSDT(Q) reference.*

### 5.3 Paper's cross-code spread versus our statistical errors

The paper's σ (Eq. 4) combines each code's statistical error with the deviation of its estimate from the mean, so it is an *upper bound* on the true code-to-code systematic difference. The ratio below shows whether our statistics are fine enough to resolve it.

| quantity | scheme | paper spread | our statistical error (quadratic fit) | ratio ours/paper |
|---|---|---|---|---|
| E_int [meV] | LA | 7.1 (RMS, Table S5) | 26.07 | 3.67 |
| E_int [meV] | TM | 2.0 (RMS, Table S5) | 1.85 | 0.93 |
| E_int [meV] | DLA | 1.2 (RMS, Table S5) | 1.98 | 1.65 |
| E_int [meV] | DTM | 0.8 (RMS, Table S5) | 1.94 | 2.42 |
| E_tot dimer [Ha] | LA | 6.8e-04 (Table S6) | 6.2e-04 | 0.92 |
| E_tot methane [Ha] | LA | 5.0e-04 (Table S6) | 4.4e-04 | 0.87 |
| E_tot water [Ha] | LA | 4.2e-04 (Table S6) | 3.2e-04 | 0.75 |
| E_tot dimer [Ha] | TM | 1.5e-04 (Table S6) | 5.0e-05 | 0.33 |
| E_tot methane [Ha] | TM | 8.0e-05 (Table S6) | 2.9e-05 | 0.37 |
| E_tot water [Ha] | TM | 1.2e-04 (Table S6) | 3.5e-05 | 0.29 |
| E_tot dimer [Ha] | DLA | 2.3e-04 (Table S6) | 5.3e-05 | 0.23 |
| E_tot methane [Ha] | DLA | 7.0e-05 (Table S6) | 3.0e-05 | 0.43 |
| E_tot water [Ha] | DLA | 1.7e-04 (Table S6) | 3.9e-05 | 0.23 |
| E_tot dimer [Ha] | DTM | 1.4e-04 (Table S6) | 5.3e-05 | 0.38 |
| E_tot methane [Ha] | DTM | 5.0e-05 (Table S6) | 3.0e-05 | 0.60 |
| E_tot water [Ha] | DTM | 9.0e-05 (Table S6) | 3.7e-05 | 0.41 |

For the total energies of TM, DLA and DTM our errors are 1.7–4.4 times smaller than the cross-code spread (23%–60% of it), so differences of that size are resolved; for LA the two are comparable. For the interaction energy our error (1.9–2.0 meV) is about the size of the paper's scatter for TM and DLA (2.0 and 1.2 meV) and larger than the DTM scatter (0.8 meV, from only four codes). Deviations below roughly 2 meV in E_int therefore cannot be attributed to the code or the scheme.

### 5.4 Total energies

**Table 4. Total energies at τ → 0 (quadratic fit) against the paper's cross-code means** (Ha)

| scheme | system | this work | paper mean (σ across codes) | Δ [mHa] | z (spread only) | z (combined) |
|---|---|---|---|---|---|---|
| LA | dimer | -25.327923 (6e-04) | -25.32521 (7e-04) | -2.71 | -4.0 | -2.9 |
| LA | methane | -8.084630 (4e-04) | -8.08264 (5e-04) | -1.99 | -4.0 | -3.0 |
| LA | water | -17.243014 (3e-04) | -17.24157 (4e-04) | -1.44 | -3.4 | -2.7 |
| TM | dimer | -25.321938 (5e-05) | -25.32155 (1e-04) | -0.39 | -2.6 | -2.5 |
| TM | methane | -8.081086 (3e-05) | -8.08100 (8e-05) | -0.09 | -1.1 | -1.0 |
| TM | water | -17.239771 (4e-05) | -17.23955 (1e-04) | -0.22 | -1.8 | -1.8 |
| DLA | dimer | -25.331599 (5e-05) | -25.33171 (2e-04) | +0.11 | +0.5 | +0.5 |
| DLA | methane | -8.084439 (3e-05) | -8.08445 (7e-05) | +0.01 | +0.2 | +0.1 |
| DLA | water | -17.246145 (4e-05) | -17.24619 (2e-04) | +0.04 | +0.3 | +0.3 |
| DTM | dimer | -25.314489 (5e-05) | -25.31433 (1e-04) | -0.16 | -1.1 | -1.1 |
| DTM | methane | -8.078551 (3e-05) | -8.07855 (5e-05) | -0.00 | -0.0 | -0.0 |
| DTM | water | -17.234806 (4e-05) | -17.23473 (9e-05) | -0.08 | -0.8 | -0.8 |

![totals](figures/fig3_total_energy_zscores.png)

*Figure 3: deviation of each total energy from the paper's cross-code mean in units of the paper's spread.*

**Table 5. Total energies against QMCPACK's own published values** (SI Tables S2–S4; our fit uses the same polynomial degree the authors used for that entry; Ha)

| scheme | system | degree | this work | paper (QMCPACK) | Δ [mHa] | z (combined) |
|---|---|---|---|---|---|---|
| LA | dimer | 3 | -25.328620 (1e-03) | -25.32592 (5e-05) | -2.70 | -2.8 |
| LA | methane | 3 | -8.085226 (6e-04) | -8.08340 (8e-05) | -1.83 | -3.0 |
| LA | water | 3 | -17.243759 (5e-04) | -17.24198 (7e-05) | -1.78 | -3.8 |
| TM | dimer | 3 | -25.321855 (7e-05) | -25.32176 (2e-05) | -0.09 | -1.2 |
| TM | methane | 2 | -8.081086 (3e-05) | -8.08116 (2e-05) | +0.07 | +2.1 |
| TM | water | 3 | -17.239741 (5e-05) | -17.23977 (2e-05) | +0.03 | +0.5 |
| DLA | dimer | 3 | -25.331796 (8e-05) | -25.33191 (3e-05) | +0.11 | +1.4 |
| DLA | methane | 2 | -8.084439 (3e-05) | -8.08449 (2e-05) | +0.05 | +1.4 |
| DLA | water | 3 | -17.246310 (6e-05) | -17.24630 (5e-05) | -0.01 | -0.1 |
| DTM | dimer | 3 | -25.314286 (8e-05) | -25.31443 (7e-05) | +0.14 | +1.4 |
| DTM | methane | 2 | -8.078551 (3e-05) | -8.07858 (2e-05) | +0.03 | +0.8 |
| DTM | water | 3 | -17.234777 (5e-05) | -17.23482 (3e-05) | +0.04 | +0.7 |

*Reading.* DLA and DTM reproduce the cross-code means to within 0.11 mHa at most (DLA) — far below the differences between schemes (about 6 mHa between DLA and DTM). TM sits -0.39 to -0.09 mHa below the mean in all three systems; the TM energy depends on the Jastrow factor, which differs between codes, and the offset is of the size of the paper's own TM spread (0.1–0.15 mHa) multiplied by 1–2.6. Against QMCPACK's published numbers (Table 5) the agreement is close for TM and DTM and within a few combined σ for DLA when the paper's fit degree is used; remaining differences are at the 0.05–0.3 mHa level and cancel largely in the interaction energy.

### 5.5 The locality approximation

LA received only the first-pass sampling (one run of 400 blocks per point), so its errors are 3e-04–6e-04 Ha for the three totals and 26 meV for the interaction energy. Within that precision: (i) the LA total energies are -2.7, -2.0, -1.4 mHa relative to the paper's means (|z| = 4.0, 4.0, 3.4 in units of the cross-code spread), all in the same direction; (ii) the interaction energy extrapolation is unstable (quadratic -20 ± 26, cubic 7 ± 38, τ ≤ 0.04 4 ± 35 meV), i.e. it carries no information at this precision; (iii) one run (methane, τ = 0.005) shows a population excursion of six or more consecutive blocks about 0.1–0.3 Ha below the median, a known pathology of this non-variational scheme. These observations are consistent with the paper's conclusion that LA does not give reproducible results across codes and with QMCPACK's own published LA interaction energy (−17.5 ± 1.6 meV) lying away from the other codes. They do not by themselves establish the QMCPACK LA value, which would require sampling comparable to the other schemes.

## 6. Conclusions

1. **Reproducibility is confirmed for the recommended schemes at the precision reached.** With one code (QMCPACK), a locally built toolchain and Jastrow factors optimized independently of the authors' runs, the zero-time-step total energies for DLA and DTM agree with the eleven-code means to within ≈ 1.1 cross-code standard deviations, and TM to within ≈ 2.6. The interaction energies of TM, DLA and DTM (-29.4 ± 1.9, -27.5 ± 2.0 and -30.7 ± 1.9 meV in the pre-planned quadratic fit) are within 1.4 σ of the paper's cross-code means and within 2.1 σ of CCSDT(Q) in the worst case, and all three are mutually consistent.
2. **The interaction-energy result is limited by statistics and by the extrapolation model, not by the code.** The statistical error (≈ 2 meV after extrapolation) equals the paper's code-to-code scatter, and the choice between a six-point quadratic fit and a cubic or truncated fit moves the central values by up to 4.1 meV. Quoting the three variants together (values between -30.7 and -26.6 meV) is the honest uncertainty; reducing it needs more sampling at τ ≤ 0.01 a.u. and, preferably, a time-step set without τ = 0.08.
3. **The ordering of the schemes cannot be resolved.** The paper reports cross-code means of −27.1 (TM), −29.1 (DLA) and −27.9 meV (DTM); our central values differ from each other by 1–3 meV, which is within the statistical errors, so we neither confirm nor contradict small differences between TM, DLA and DTM.
4. **LA remains unreliable.** The QMCPACK LA totals deviate from the other codes by several cross-code σ and show instabilities; this supports the paper's recommendation to avoid LA, but our LA statistics are insufficient for a quantitative statement.
5. **Methodologically**, the combination of explicit, non-overlapping seeds, independent replicas with inverse-variance combination, and an equal-sampling design over six time steps produced realistic error bars (replica χ²_red = 1.05) and a predictable compute cost (625 node-hours observed against 659 planned).

### Limitations

- One geometry, basis set, pseudopotential and nodal surface (LDA, density-fitted orbitals); the fixed-node error is common to all schemes and to the paper.
- The paper's σ is a cross-code standard deviation, not the error of a mean; z-scores against it are indicative, not formal tests. The comparison with CCSDT(Q) uses statistical errors only (the reference has its own uncertainty and the paper's FN-DMC averages agree with it).
- Errors of different schemes are correlated through shared wave functions and seeds (Section 5.2); the consistency χ² of TM/DLA/DTM assumes independence.
- No size-consistency test was run (the 11 Å separated dimer is prepared in the project but was not computed).
- LA has first-pass statistics only. The `max_seconds` clean-stop of the batched drivers was configured but never needed (all runs finished within their limits).
- The six-point quadratic fit includes τ = 0.08 where the interaction-energy bias is 70–97 meV; the polynomial model may be inadequate there (Section 5.2).

## 7. Challenges encountered and how they were resolved

| area | problem | resolution |
|---|---|---|
| Software on an old system | CentOS 7 (glibc 2.17): no QMCPACK module, system GCC far too old for QMCPACK 4.4.0 (C++17), pip could not install current NumPy/h5py/PySCF wheels (it tried to compile NumPy and failed), system `git` too old for `git -C`, Nexus 4.4.0 (needed for `qmca`) requires Python ≥ 3.10 | user-space micromamba with an exact conda lock built against a glibc-2.17 sysroot; only Nexus installed with pip (`--no-deps`); scripts written for old git; verified that the compiled binary needs at most glibc 2.16 |
| Portability of binaries | QMCPACK adds `-march=native`, tying a binary to the CPU it was built on | build on a compute node of the target cluster; documented an optional portable `-march` |
| Input generation | the first production submission put all three pseudopotentials in every input; QMCPACK aborts when an element is absent (`Ion species C is not found`), so the methane and water optimizations failed after one second | pseudopotential blocks are now generated per system from the structure file; `doctor` checks coverage |
| Wave-function bookkeeping | each optimized `.opt.xml` needs its `.vp.h5` companion; the last iteration has no energy estimate; DMC warm-up counts toward the requested steps | automated selection of the best parameter set (lowest energy with variance/|E| < 0.04, second half of the iterations), copying both files |
| File systems | home directory on a slow NFS mount | project and run directories moved to the work file system; jobs never depend on absolute home paths except the read-only software |
| Scheduling | account limit of about 12 simultaneous one-node jobs and a 3-day wall limit: the campaign takes days | jobs are one node each and independent; `plan` converts a target error into replicas and block counts; nothing is rewritten once submitted |
| Random numbers | QMCPACK seeds from the clock (second resolution) and gives each thread one prime starting at the seed offset, so simultaneous jobs or close offsets share streams | explicit seeds spaced by ranks × (threads + 2) = 42; logs confirm disjoint prime ranges for the replicas (offset 42: primes 193–433; offset 84: 443–701) |
| Failure cascade | a broken node (compute-1-14: 118 of 170 failures) made every job exit within a second; because the account limit frees a slot at each failure the whole queue tail (84 jobs) was consumed twice; a later batch also failed with exit 127 because it was submitted from a shell without the software environment | `lost`/`status` classify runs (finished, running, queued, stopped, failed, lost) and `lost --nodes` groups failures by node and exit code; jobs now source the environment themselves, check for `qmcpack`/`qmca` first, pause on failure, and the node is excluded; `submit --retry-lost` resets only runs without output |
| Silent fallback | when `qmca` was missing a job used a different wavefunction without saying so | `pickwf` now stops unless a fallback is explicitly allowed |
| Statistical cost | millihartree-level total energies are easy, meV-level interaction energies are expensive (≈ 22 meV per run and time step) | equal-sampling design over time steps (the mathematical optimum would use only three time steps and leave no model check), replicas with independent seeds, 624.8 node-hours in total |
| Unstable scheme | the locality approximation produced a population excursion in one run | detected with a robust spike scan; blocks are never deleted (that would bias the mean); the run has negligible weight in the fit |

## 8. How to reproduce

```bash
sbatch scripts/bootstrap.sbatch                       # software (conda lock + QMCPACK 4.4.0 build)
source $PREFIX/activate.sh; python3 -m qmcflow doctor
python3 prepare_orbitals.py --qmcpack-src $QMCPACK_SRC --convert4qmc $(which convert4qmc)
python3 -m qmcflow prepwf
python3 -m qmcflow generate --cluster oberon_nompi && python3 -m qmcflow submit --cluster oberon_nompi
python3 -m qmcflow collect && python3 -m qmcflow fit --totals --deg 2
python3 report/make_report.py --csv results.csv --project .       # this document
```

Settings of the first pass: 400 blocks per run, one run per point; second pass: `replicas = 5`, `blocks = 7555`, schemes TM, DLA, DTM.

## References

- F. Della Pia, B. X. Shi, Y. S. Al-Hamdani, D. Alfè, et al., *Reproducibility of fixed-node diffusion Monte Carlo across diverse community codes: The case of water–methane dimer*, J. Chem. Phys. **163**, 104110 (2025); Supporting Information (Tables S1–S6); data repository github.com/zenandrea/DMC-reproducibility.
- J. Kim et al., QMCPACK, J. Phys.: Condens. Matter **30**, 195901 (2018); P. R. C. Kent et al., J. Chem. Phys. **152**, 174105 (2020).
- M. C. Bennett et al., J. Chem. Phys. **147**, 224106 (2017) (ccECP); Q. Sun et al., PySCF.
