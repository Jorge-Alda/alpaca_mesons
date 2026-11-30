---
title: Dimensional (quark-counting) rule for fixed-angle elastic scattering
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Matveev:1973ra]
provenance: literature
---

Source: [@Matveev:1973ra], Eqs. (1)-(9), Table I and the discussion after Eq. (9) (PDF pages 1-4; text read from page images because the text layer is noisy). The paper uses the quark model and the principle of automodellism (scale invariance); QCD is not used.

# Result

For elastic scattering $a+b\to a+b$ at $-t,\,s\to\infty$ with $t/s$ fixed, with $n_a$, $n_b$ the numbers of constituent quarks of $a$ and $b$ [@Matveev:1973ra, Eq. (1)]:

$$\frac{d\sigma}{dt}(ab\to ab)\;\longrightarrow\;\frac{1}{s^{\,2(n_a+n_b-1)}}\,f_{ab}(t/s).$$

Table I of [@Matveev:1973ra] (powers of $1/s$ in $d\sigma/dt$): $pp\to pp$: $s^{-10}$; $\pi p\to\pi p$: $s^{-8}$; $\pi\pi\to\pi\pi$: $s^{-6}$; $ep\to ep$: $s^{-6}$; $e\pi\to e\pi$: $s^{-4}$; $ee\to ee$: $s^{-2}$. Here $n_p=3$, $n_\pi=2$, and the electron counts as structureless, $n_e=1$.

In terms of the total number $N_{\rm tot}=2(n_a+n_b)$ of constituents of all four external particles, the same law reads $d\sigma/dt\propto s^{\,2-N_{\rm tot}}$ (this restatement is arithmetic, not written in the paper). This agrees with the form in [@Chernyak:1983ej, Eq. (1.4)] and [@Lepage:1980fj, Eqs. (5.1)-(5.2)].

# Derivation (dimensional analysis plus scale invariance)

1. At very large momentum transfer, particle $a$ is assumed to behave as a state of $n_a$ constituent quarks, $|a\rangle=\mathcal{N}_a^{1/2}|n_a\text{ quarks}\rangle$ [@Matveev:1973ra, Eq. (2)].
2. A one-particle state in relativistic normalization has mass dimension $[|1\rangle]=m^{-1}$, which gives $[\mathcal{N}_a]=m^{2(n_a-1)}$ [@Matveev:1973ra, Eq. (3)].
3. With $d\sigma/dt=|\langle ab|T|ab\rangle/s|^2$, one has $d\sigma/dt=(\mathcal{N}_a\mathcal{N}_b)^2F_{ab}(s,t)$ with $[F_{ab}]=m^{-4(n_a+n_b-1)}$ [@Matveev:1973ra, Eqs. (4)-(6)].
4. Automodellism hypothesis: at large $s,-t$ with $t/s$ fixed, every dimensional constant is contained in $\mathcal{N}_a,\mathcal{N}_b$. Hence $F_{ab}$ depends only on $s,t$ and is homogeneous under $s\to\lambda^2 s$, $t\to\lambda^2 t$: $F_{ab}(\lambda^2 s,\lambda^2 t)=\lambda^{-4(n_a+n_b-1)}F_{ab}(s,t)$, which gives Eq. (1) [@Matveev:1973ra, Eqs. (7)-(9)].

# Assumption and corrections

- Assumption: only the minimal valence configuration (Fock state) contributes. Additional $q\bar q$ pairs in the Fock expansion of a hadron change the cross section by a relative factor of order $s^{-4n_{q\bar q}}$, with $n_{q\bar q}$ the number of additional pairs [@Matveev:1973ra, after Eq. (10)].
- In parton models where the number of constituents grows with $s$, the paper gives only a lower bound, $d\sigma/dt>C(\theta)\exp[-(2/\mu)\sqrt{s}\ln s]$ [@Matveev:1973ra, Eq. (12)]; this is not a power law and is not used for the counting rule.
- The rule involves no $\alpha_s$ factors and no logarithms: they are not part of this derivation (see [@Lepage:1980fj] and [@Chernyak:1983ej] for the QCD version).

Related: [form-factor-counting.md](form-factor-counting.md).
