# Tasks

## 1. Literature and inputs

- [ ] 1.1 Via `bibliography-manager`: add INSPIRE-HEP BibTeX entries and arXiv/source extracts for the Lepage–Brodsky hard-scattering and counting-rule papers, the hadron-helicity-conservation papers, and distribution-amplitude and decay-constant inputs (pion, kaon, $\eta^{(\prime)}$, vectors) with Gegenbauer coefficients; verify `bibliography.bib` contains each key and `memory/extracts/<key>/INDEX.md` exists.
- [ ] 1.2 Record the factorization formula, counting rules and helicity rule as `literature` records in `memory/alp/pqcd/` with `INDEX.md` files in the new folder and in `memory/alp/INDEX.md`; verify all index links resolve and front matter has the six required keys.

## 2. Counting and selection rules

- [ ] 2.1 Via `coder`: a script that derives $\mathcal{M}\propto m_a^{4-N}$ and $\Gamma\propto m_a^{3-2N+2n}$ by dimensional analysis for arbitrary $(N_i)$ and checks $[\Gamma]=1$ for the $3P$, $\gamma PP$, $VPP$, $4P$ and baryon-pair cases; add the pairing derivation record and verify the script runs with its stated invocation.
- [ ] 2.2 Via `coder`: a helicity-counting script establishing, for the invariant couplings $c_{GA}$, $c_q^{AP}$ and $c_q^{VS}$, which gives leading-power amplitudes for pseudoscalar and vector channels; verify with a table of allowed/suppressed channels and tests for $a\to VV$ transverse helicities.
- [ ] 2.3 Via `coder`: a flavour-projection script, written in terms of $c_{GA}$, $c_q^{AP}$ and $c_q^{VS}$ and reusing the existing ChPT flavour invariants, to show that the pQCD flavour structure lies in the same span and vanishes for channels forbidden by charge, parity, $C$, $G$-parity, isospin and strangeness; verify with tests on $a\to\pi\pi$, $a\to3\pi$, $a\to K\bar K\pi$ and a $G$-parity-forbidden case.

## 3. Hard-scattering amplitude

- [ ] 3.1 Via `coder`: symbolic LO $T_H$ for $a\to P_1P_2P_3$ with generic $c_{GA}$, $c_q^{AP}$, $c_q^{VS}$ (diagram generation, colour factors, gauge-independence check); verify gauge independence, field-redefinition invariance (only $c_{GA}$, $c_q^{AP}$, $c_q^{VS}$ appear) and symmetry zeros pass in the test file.
- [ ] 3.2 Via `coder`: convolution with distribution amplitudes (asymptotic and Gegenbauer-truncated) with endpoint behaviour diagnosed; verify the convergence test and that the amplitude scales as the rule in 2.1.
- [ ] 3.3 Extend to one channel with a vector or photon ($a\to VPP$ or $a\to\gamma PP$) and to the scaling-only fallback for a baryon pair; verify against the counting rule and document the baryon limitation.
- [ ] 3.4 Write the derivation records (`analytical-derivation`) for 3.1–3.3 with each input linked to its memory record, including the definitions of $c_{GA}$, $c_q^{AP}$, $c_q^{VS}$; verify with the repository front-matter and index checks.

## 4. Widths, matching and validation

- [ ] 4.1 Via `coder`: phase-space integration of the pQCD amplitude reusing the existing three-body and four-body integrators and conventions; verify that the output reproduces the scaling slope of 2.1 and agrees with the chosen ChPT reference in normalization conventions.
- [ ] 4.2 Via `coder`: the matching routine (amplitude-level and width-level) with the transition region reported; verify continuity or reported discontinuity on $a\to3\pi$ using the existing ChPT result.
- [ ] 4.3 Via `coder`: uncertainty budget (DA parameters, scale, helicity-violating/power corrections, endpoint/soft overlap, matching region); verify each line varies independently in the test.
- [ ] 4.4 Via `coder`: inclusive partonic width and the exclusive-versus-inclusive duality check; verify the flag triggers in a constructed case where the exclusive sum exceeds the inclusive value.
- [ ] 4.5 Worked results for $a\to3\pi$ and one strange channel, in a `numerical` record that states inputs, units, matching range and the lowest $m_a$ at which the method is usable; verify the invocation in the record reproduces the tabulated numbers.

## 5. Integration

- [ ] 5.1 Cross-check against the $a\to\gamma\gamma$ and existing $a\to3P$ results, update `memory/README.md`, `memory/alp/INDEX.md`, and the high-energy beads (`alp-0m9.3`, `alp-0m9.4`, `alp-6os.2`) with the findings; verify all indexes link-check and the test suite passes.

## Workflow follow-up

- Review the completed change and archive it once the repository's review requirements are met.
