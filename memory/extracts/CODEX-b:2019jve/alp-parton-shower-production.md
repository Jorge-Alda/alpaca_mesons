---
title: ALP emission in the parton shower and hadronisation at the LHC
status: literature
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [CODEX-b:2019jve]
provenance: literature
---

# ALP emission in the parton shower and hadronisation at the LHC

Source: [@CODEX-b:2019jve], arXiv source `EoI.tex`, ALP subsection (`sec:alps`); equation number from the arXiv PDF.

- Four mechanisms: emission in the parton shower, hadronisation via mixing, hadron decays via mixing, and flavour-changing $B$, $K$ decays. [@CODEX-b:2019jve]
- $P_{g\to ag}(t,z)=\pi\alpha_sc_G^2\frac{t}{\Lambda^2}\left(1-\frac{m_a^2}{t}\right)^2$, $t=Q^2$ (Eq. (4) of that subsection), for $\mathcal L\supset\frac{4\pi\alpha_sc_G}{\Lambda}aG\tilde G$. The measure with which $P$ is integrated is not written in the source. [@CODEX-b:2019jve]
- No soft or collinear enhancement; the ALP can take an $\mathcal O(1)$ fraction of the parton energy. Interference between emissions from adjacent legs is neglected although not negligible. [@CODEX-b:2019jve]
- For quark couplings the shower emission is suppressed by $m_q^2/\Lambda^2$; for gluon couplings it is not. [@CODEX-b:2019jve]
- Implemented by re-decaying partons of the PYTHIA 8 time-like shower history; space-like showers are neglected. Hadron decays containing $\pi^0,\eta,\eta'$ get a copy with the ALP, rescaled by mixing factor and phase space. [@CODEX-b:2019jve]
- Shower emission matters most for transverse detectors. It is not included for forward experiments, where a more complete treatment is needed; the effect there is expected to be at most $\mathcal O(1)$. The authors announce further details in later work. [@CODEX-b:2019jve]
