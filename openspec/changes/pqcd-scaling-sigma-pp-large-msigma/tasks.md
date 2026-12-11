# Tasks

## 1. Literature and inputs

- [x] 1.1 Delegate to the bibliography-manager: add INSPIRE BibTeX entries to `bibliography.bib` and extracts under `memory/extracts/<bibtex-key>/` for the exclusive-process counting rules, the pQCD pion form factor, and the scalar (twist-three) form factor of pseudoscalar pairs. Verify: each key is in `bibliography.bib` and has an indexed extract stating the counting rule used.
- [x] 1.2 Record the inputs for the width asymptotics (vertex $g_{ij}$, $N(m^2)$, input constants) with links to the existing records. Verify: a memory record with front matter lists each input and its source.

## 2. Chiral asymptotics

- [x] 2.1 Coder: script deriving the $1/m_\sigma$ expansion of $\Gamma$ for the charged channels, with a unit test comparing it with the exact width at $m_\sigma\ge10^3m_K$. Verify: `.venv/bin/python -m unittest` on the new test passes.
- [x] 2.2 Coder: script deriving the leading power, coefficient and first correction for the neutral channels from the closed-form vertex, with a unit test against the exact width. Verify: test passes; the memory record states the result and its weak-mixing validity.

## 3. pQCD-like scaling

- [x] 3.1 Derive the exponent of $m_\sigma$ of the scalar form factor from the extracts of 1.1, with the helicity selection and twist argument, as a symbolic power-counting script and a step-by-step record; if the sources leave alternatives, record each exponent. Verify: every factor in the exponent is cited or labelled an assumption in the record.
- [x] 3.2 Write the pQCD-like width with free constant $C$ and fixed or symbolic $\alpha_s$. Verify: a unit test checks the dimension and the power of $m_\sigma$ symbolically.

## 4. Comparison and plot

- [x] 4.1 Derive the indicative crossing scale $m_\sigma^\times(\kappa_u,C)$ per channel class and its sensitivity to $C$; compare with the unitarity bound and $\Lambda_{\rm QCD}$; state in the record that it is not a validity boundary and that the intermediate region is not modelled. Verify: symbolic solution checked by substitution in a unit test; record states the result with status `mixed`.
- [x] 4.2 Add the optional labelled asymptotic scaling line to `sigma_PP`, not joined to the chiral curve. Verify: default call reproduces the current `plots/murayama_sigma2P.pdf` data (test on the returned curves) and the optional call runs.
- [x] 4.3 Update the `INDEX.md` of the new subfolder and of every parent. Verify: all relative links resolve and each entry has a one-line description.

## Workflow follow-up

- Propose a commit message after the apply workflow; archiving is a separate step.
