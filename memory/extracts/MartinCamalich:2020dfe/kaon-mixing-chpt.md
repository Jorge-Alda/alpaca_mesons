---
title: Chiral kaon mixing from QCD axion exchange
status: literature
created: 2026-12-03
updated: 2026-12-03
bibtex_keys: [MartinCamalich:2020dfe]
provenance: literature
---

# Chiral kaon mixing in Sec. IV.A

The source uses relativistically normalized meson states and the phase convention $CP|P^0\rangle=-|\bar P^0\rangle$ (Sec. IV, immediately before Sec. IV.A). Its flavor-violating couplings enter through a double insertion of the axion–quark interaction. The chiral spurions are $\mathcal M_q=O(p^2)$ and $\chi_{S,P}=O(p^2)$, with one inverse flavor scale per $\chi_{S,P}$ insertion; the calculation keeps two inverse-scale insertions and chiral order through $p^4$ [@MartinCamalich:2020dfe, Sec. IV.A].

The LO Lagrangian uses $s=\mathcal M_q+\chi_S a$, $p=\chi_P a$, while the NLO terms relevant to the mixing are

$$
\mathcal L^{(4)}\supset B_0^2 f^2\left[\alpha_0\operatorname{Tr}(\chi U^\dagger)\operatorname{Tr}(\chi^\dagger U)+\alpha_1\operatorname{Tr}\left((\chi U^\dagger)^2+(\chi^\dagger U)^2\right)\right],
$$

where $\chi=\chi_S+i\chi_P$ excludes the axion field. The source states that $\alpha_0$ and $\alpha_1$ are unknown low-energy constants of size $f^2/\Lambda_\chi^2$ [@MartinCamalich:2020dfe, Eq. \texttt{eq:coupl:NLO}, Sec. IV.A].

At the level of trace structures, the mixed product has the identity

$$
\operatorname{Tr}(\chi U^\dagger)\operatorname{Tr}(\chi^\dagger U)=\frac14\left(\langle\chi_+\rangle^2-\langle\chi_-\rangle^2\right),
$$

when $\chi_\pm$ are formed from the same spurion $\chi$ and its conjugate. Thus the $\alpha_0$ operator has the same trace structure as the difference of the $L_6$ and $L_7$ operators. This is only an operator identity: the source's $\alpha_0$ multiplies products of the flavor-changing axion-coupling spurions and is an independent counterterm for the mixing calculation. It is not the ordinary strong-interaction $L_6-L_7$ coefficient or a matching relation for those constants [@MartinCamalich:2020dfe, Eqs. \texttt{eq:coupl:NLO} and \texttt{eq:coupl:NLO:expand}].

After expanding the LO and NLO terms in meson fields and retaining only mixing-relevant terms, the source gives the axial-coupling amplitude

$$
M_{12}^A=\left(\frac{f_K}{F_{ds}^A}\right)^2\frac{m_K}{2}\left[1-\frac{2m_K^2}{f_K^2}(\alpha_0+2\alpha_1)+\frac{8}{3}\frac{m_K^2}{16\pi^2f_K^2}\left(1-\log\frac{m_K^2}{\mu^2}\right)\right].
$$

The first term is tree-level axion exchange. The chiral logarithm is a loop correction, and the NLO counterterms from the $\alpha_i$ structures cancel its scale dependence. The expression assumes the stated chiral expansion and uses $\mu=m_K$ in numerical estimates to reduce the logarithm [@MartinCamalich:2020dfe, Eq. \texttt{eq:chiral_axial}].

For vector couplings, the source reports a one-loop contribution with both dispersive and absorptive parts,

$$
M_{12}^V-i\frac{\Gamma_{12}^V}{2}=\left(\frac{f_K}{F_{ds}^V}\right)^2\frac{m_K}{2}\left(1-\frac{m_\pi^2}{m_K^2}\right)^2\left[\frac{m_K^2}{32\pi^2f_K^2}\left(I_0(z_\pi)+\frac13 I_0(z_\eta)\right)+\frac{2m_K^2}{f_K^2}(\alpha_0-2\alpha_1)\right],
$$

with $I_0(z)=2-\log(m_K^2/\mu^2)-z\log z-(1-z)\log(z-1-i0^+)$ and $z_\phi=m_\phi^2/m_K^2$. The absorptive part comes from the discontinuity of $I_0(z_\pi)$ associated with the on-shell pion–axion intermediate state [@MartinCamalich:2020dfe, Eq. \texttt{eq:chiral_vector}].

Under the simplification $\alpha_0=\alpha_1=0$, the source quotes

$$
\frac{\Delta m_K}{m_K}=0.028(6)\,\mathrm{GeV}^2\,\operatorname{Re}\left[\frac{1}{(F_{ds}^A)^2}\right]+0.0018(18)\,\mathrm{GeV}^2\,\operatorname{Re}\left[\frac{1}{(F_{ds}^V)^2}\right],
$$

using $\Delta m_K=2\operatorname{Re}M_{12}$. The axial result is tree plus the estimated chiral correction; the vector result is loop-generated and carries an order-100% uncertainty from the omitted counterterms [@MartinCamalich:2020dfe, Eq. \texttt{eq:KKbaraxion}].

For indirect CP violation, the source defines $C_{\epsilon_K}=|\epsilon_K^{\rm SM+a}|/|\epsilon_K^{\rm SM}|$ and uses

$$
\epsilon_K=e^{i\phi_\epsilon}\sin\phi_\epsilon\left(\frac{\operatorname{Im}M_{12}}{\Delta m_K}+\xi\right),\qquad \xi\simeq\frac{\operatorname{Im}\Gamma_{12}}{\Delta\Gamma_K}.
$$

It takes $\Delta m_K=m_L-m_S$, $\Delta\Gamma_K=\Gamma_S-\Gamma_L$, and $\phi_\epsilon=\arctan(2\Delta m_K/\Delta\Gamma_K)$ from experiment, and quotes, for $\alpha_0=\alpha_1=0$,

$$
\delta C_{\epsilon_K}=\operatorname{Im}\left[\left(\frac{2.5(2)\times10^7\,\mathrm{GeV}}{F_{ds}^A}\right)^2+\left(\frac{5(5)\times10^5\,\mathrm{GeV}}{F_{ds}^V}\right)^2\right].
$$

The vector estimate has an additional stated uncertainty: the source notes an approximately $1:100$ cancellation between its $\operatorname{Im}M_{12}^V$ and $\operatorname{Im}\Gamma_{12}^V$ pieces [@MartinCamalich:2020dfe, Eq. \texttt{eq:axion:CeK} and its footnote].

## Comparison boundary

The source's $\alpha_0$ term is an independent local counterterm quadratic in the flavor-changing coupling spurions; the source's mixing-relevant expansion gives a local $\Delta S=2$ two-kaon operator at order $(1/F_{ds})^2$ [@MartinCamalich:2020dfe, Eqs. \texttt{eq:coupl:NLO} and \texttt{eq:coupl:NLO:expand}]. Its coefficient cannot be identified with the ordinary strong $L_6-L_7$ constants from trace structure alone. In the current theory, the displayed strong $L_6,L_7$ terms dress the tree-level ALP-exchange vertices through the ALP-dependent mass spurion; with the restricted source choice, the quadratic $L_7$ trace in that tree-level exchange vanishes. Keeping the ALP dependence of the strong spurion to second order can also produce an $a^2K^2$ vertex, but without external ALPs this contributes through an ALP contraction and is a distinct diagram from the two-vertex tree exchange. The previous zero-$L_7$ result therefore describes only the specified tree-level exchange and its stated strong-operator corrections. A comparison including the paper's independent $\alpha_i$ counterterms is an enlarged mixing calculation; it does not follow by replacing $\alpha_0$ with the strong $L_6-L_7$ constants [@MartinCamalich:2020dfe, Sec. IV.A].
