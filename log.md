# Verification notes, 27 December 2026

## Provenance

The strict ordering of successive velocities is our question. We checked arXiv by author and by combinations of Josephson, phase-lock, Shapiro, adjacencies, Bessel, spacing, Jacobi matrix, Heun and isomonodromy; we also used Crossref and catalog searches. An additional OpenAlex request was rate limited and gives no negative evidence. We did not find the strict fixed-frequency comparison posed or resolved. The search is not exhaustive.

The references and version-specific numbering are in §24. In particular:

* [B, Theorem 3.3 and (3.3)–(3.5)](https://arxiv.org/abs/1509.01725v4) contains the gauged equation. [H, Theorem 5.5](https://arxiv.org/abs/1609.00244v3) supplies the entire-solution version. We use [F, Theorem 1.4](https://arxiv.org/abs/2011.07839v5) to fix the lift at identity monodromy.
* The finite Jacobi matrix in [P, (1.9)](https://arxiv.org/abs/2402.11236v3) is for polynomial solutions. The compact operator used here on the half-line has infinitely many positive eigenvalues for each fixed frequency.
* [G, §1](https://arxiv.org/abs/2308.04310v1) distinguishes existence and landing of curves, projection, and the isomonodromic return. Our graph and return arguments concern those issues, not the requested derivative comparison. [L, Theorem 1.2](https://arxiv.org/abs/2607.26158v3) describes the limit vertices, without a sign test for consecutive velocities at arbitrary frequency.
* The transport calculation uses the frequency and amplitude columns of [T, Table 2](https://arxiv.org/abs/2611.09931v1), not the repeated printed entry in the second column. The sign at a return in the extended model is accounted for explicitly. The original sinusoidal junction at the returned parameters is recovered by identifying the two signs.

## Checks

1. Re-derived both the scalar recurrence and the constant-coefficient relation. At zero b that relation is not used. The Bessel limit is taken spectrally. The ℓ = 0 case in the moving barrier was checked separately for possible escape through the end of the angular chart.
2. The oscillator calculation includes cubic mixing, the fourth derivative from the discrete shifts and the parameter multiplying the kinetic energy. An independent sum of number-state paths reproduces the coefficient in §11. The proof counts levels by compactness and controls the slope error separately; it does not differentiate a mere first-order asymptotic equivalence.
3. Four-site compression reverses the first comparison for ℓ = 0 near zero b. Its slopes at b = 0 are about 1.17452 and 1.82366. At b = 1/400 the checked infinite problem instead gives a positive slope difference about 0.499674. This prompted special attention to the omitted row of the residual and the Schur correction to the final pivot.
4. The full interval test used 1,960 certified cells over the twelve label pairs. The 70-digit backward checks at 90 and 140 sites agreed to better than 50 decimal places and lay inside the certified enclosures. Determinants in this auxiliary calculation are rescaled to avoid an artificially large absolute root-finder residual. Ten invalid inputs and a separate ambiguous-tail case were rejected. The high-precision diagnostics do not rigorously bound truncation.
5. The phase ODE checks use 16 closure amplitudes and 25 initial phases each. The return calculation starting at the first closure for step two at frequency 0.7 checks six subsequent crossings. See §23 for residuals and limitations.

The development file contains selected public research excerpts, drafts and checks, not a complete transcript. No code verifies the proposed all-label, all-frequency result.
