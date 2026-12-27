# Static errors when the discounted lifetime stays bounded

This supplements [PROOF](PROOF.md) for the exchange and reset target in every fixed dimension. Use the same system, auxiliary jumps, initial vacuum and \(Q\). Write
\[
 s_i(t)=(e^{tQ}{\bf1})_i,\qquad
 h_i=\eta\int_0^\infty e^{-\eta t}s_i(t)\,dt .
\]
All times below are slow times \(T=\omega^2 t_{\rm phys}\), except where physical time is specified.

**Claim.** Fix \(M,C<\infty\). Assume \(h_o\le M\eta\), \(0<\omega^2\le C\eta\), and let \(\eta\downarrow0\). From the maximally mixed system, two static errors suffice for a worst-case bias at least \(c\eta\), uniformly over all these graphs and all prescribed readout times, including any common probability law of times. One can take \(c>0\) depending only on the fixed bounds. The two errors replace every system site, independently at physical rate \(\eta\omega^2\), by the \(+1\) or the \(-1\) eigenstate of \(Z\) respectively. Each local generator has diamond norm at most \(2\eta\omega^2\). When \(2\eta\omega^2\le\delta\) these are admissible. The lower bound is at least of order \(h_o\) in this regime.

## 1. Uniform comparison on every fixed neighborhood

Write \(N_\pm\) for the sum of the single-site adjoint replacement generators at unit rate. For an observable \(B\) let \(A_B\) be the corrected observable of PROOF §3 with \(Z_i\) there replaced by \(B\). For any system Pauli string on at most \(k\) sites,
\[
 \frac{d}{dT}\langle A_B\rangle_\pm
 =\langle {\cal L}^* B\rangle_\pm+\omega^2\langle V Z'_B\rangle_\pm
                   +\eta\langle N_\pm A_B\rangle_\pm .               \tag{1}
\]
The locality proof in PROOF applies with \(s_*=k+4b\). All constants below are uniform for fixed \(k\). In physical time \(u\),
\[
 (\partial_u+2)\langle U_B\rangle_\pm
   =\omega\langle VU_B\rangle_\pm+
                   \eta\omega^2\langle N_\pm U_B\rangle_\pm.
\]
The initial value is zero, so \(|\langle U_B\rangle_\pm|\le C_k\omega\) at all times. In particular \(|\langle A_B-B\rangle_\pm|\le C_k\omega^2\).

The target adjoint preserves the span of Pauli strings of degree at most \(k\). Its matrix on their expectation vectors has uniformly bounded absolute row sums. Each relevant swap permutes letters. Each reset replaces a nontrivial letter by its reset mean times identity. Those means lie in \([0,1]\). Thus the semigroup is substochastic on this list including the constant. Equivalently, follow at most \(k\) distinct letters backwards with the swap clocks until reset. A letter starting at \(i\) survives for time \(t\) with probability \(s_i(t)\). Acting on two expectation vectors from arbitrary system states, the row for \(B\) differs by at most
\(2\sum_{i\in\operatorname{supp}B}s_i(t)\), since outcomes with all letters removed agree.

Substitute the corrected expectation vector into the first term of (1). The forcing in every row is bounded by \(C_k'(\eta+\omega^2)\). On a final interval of length \(\ell\) the difference from the target evolution of the actual initial system vector on that interval is at most
\[
                   C_k''(\omega^2+\ell(\eta+\omega^2))
\]
by contraction. This argument does not restart the ancillas.

For each fixed radius \(R\), \(h_i\le C_R M\eta\) within distance \(R\) of \(o\). Indeed the resolvent equation gives
\(a_* h_j\le(\eta+2d+1)h_i\) on neighbors. Set \(\ell_0=\eta^{-1/2}\). Then
\(s_i(\ell_0)\le h_i/(1-e^{-\eta \ell_0})=O_R(\sqrt\eta)\).
For \(T\le\ell_0\) compare both trajectories to the target with the same input. Otherwise use just their last \(\ell_0\) units and the survival comparison above. It follows that for any bounded system observable on a fixed neighborhood, the two expectations differ by \(O_R(\sqrt\eta)\) uniformly over **all** times. Finite Pauli expansion suffices.

This also holds for bounded joint local observables. For each ancilla excitation projection \(n_j\), the adjoint damping gives \(-4n_j\), and the coupling contributes at most \(2\omega\sqrt{\langle n_j\rangle}\) in expectation by Cauchy–Schwarz. Replacements leave \(n_j\) unchanged. Starting in vacuum gives \(\langle n_j\rangle\le\omega^2/4\). Projecting a fixed finite set of ancillas onto vacuum changes bounded expectations by \(O_R(\omega)\), by the union bound and Cauchy–Schwarz on the off-diagonal blocks. The projected observable, with the vacuum block lifted by identities, is a system observable.

Write \(y_i^\pm=\langle A_{Z_i}\rangle_\pm\), \(z_i^\pm=\langle Z_i\rangle_\pm\) and \(u_i^\pm=(y_i^\pm-z_i^\pm)/\omega^2\). These \(u_i^\pm\) are bounded everywhere. Their differences tend to zero on each fixed neighborhood, uniformly in time. For the term \(\langle U_{Z_i}\rangle/\omega\) use its physical-time equation above, divided by \(\omega\). The forcing difference is \(O_R(\sqrt\eta+\omega\eta)\) by the joint-observable estimate and the initial difference is zero. All other terms follow directly.

## 2. Localization of the integrated gradient

Put \(p_i(t)=(e^{t(Q-\eta I)})_{oi}\) and \(f_i(t)=(b_i+\eta)p_i(t)\). These give the transient mass and joint density of stopping place and time for the killed walk. The mean stopping time is \(h_o/\eta\le M\). The expected graph distance from \(o\) at stopping is at most \(2dM\), by the jump count. Let \(H=-\sum_i p_i\log p_i\) and
\[
 D(t)=\sum_{ij\ {\rm edge}} a_{ij}
        (p_i-p_j)(\log p_i-\log p_j)
\]
with edges counted once. For \(t>0\),
\(H'=D+\sum_i f_i(1+\log p_i)\).
As \(H(\infty)=0\), \(H\ge0\) and \(b_i+\eta\le2\), we get
\[
 \int_L^\infty D(t)\,dt\le
          \sum_i\int_L^\infty f_i\log(2/f_i)\,dt .                  \tag{2}
\]
The possible endpoint at zero follows by continuity of entropy.

The right side is bounded uniformly and tends uniformly to zero as \(L\to\infty\). Indeed with \(r_i=\operatorname{dist}(i,o)\), the reference density proportional to \((1+t+r_i)^{-d-2}\) has bounded normalizing integral on these graphs by polynomial ball volume. One can instead use ambient lattice distance for the same conclusion. For the graph distance, summing on dyadic shells gives this bound directly. If \(m=\sum_i\int_L^\infty f_i\), relative entropy and Jensen bound the right side by
\[
 m\left(C_d+\log(1/m)+(d+2)\log(1+(1+2d)M/m)\right).
\]
Use \(m\le M/L\) on the tail.

By \((x-y)\log(x/y)\ge2(x-y)^2/(x+y)\), Cauchy–Schwarz and \(\int \sum p_i\le M\), the measures
\[
 (p_i(t)\,dt)_i,\qquad
 (b_i p_i(t)\,dt)_i,\qquad
 (a_{ij}|p_i(t)-p_j(t)|\,dt)_{ij}
\]
have bounded mass. The second and third have uniformly vanishing time tails, by (2) and the corresponding stopping probability. On any bounded time interval their spatial tails vanish uniformly by domination of the jump count by a rate \(2d\) Poisson process. We do **not** need uniform tail decay for the first measure.

## 3. Readout separation

Let \(\Delta\) denote the positive-replacement trajectory minus the negative one. In (1) with \(B=Z_i\),
\[
 N_\pm Z_i=\pm I-Z_i,\qquad
 \|N_\pm(A_{Z_i}-Z_i)\|\le C'\omega.
\]
Also \(VZ'_{Z_i}\) is obtained by a common linear map applied to the initial commutator \(VZ_i\). Split this initial commutator according to physical terms. The two endpoints of a swap edge give opposite terms because the swap preserves \(Z_i+Z_j\). Reset terms are supported at reset sites. The subsequent maps preserve the opposite signs and the resulting summands have bounded norm and support within a fixed radius of that edge or site. Use the positive lower bounds \(a_*,b_*\) to factor out \(a_{ij},b_i\). Consequently (1) gives
\[
 \partial_T\Delta y_i=((Q-\eta I)\Delta y)_i+2\eta+
 \omega^2\left(\sum_{j\sim i}a_{ij}F_{ij}+b_i g_i\right)+e_i,
 \qquad |e_i|\le C'(\eta\omega+\eta\omega^2).                       \tag{3}
\]
Here \(F_{ij}=-F_{ji}\). Include \(-Q\Delta u\) inside the parentheses and absorb \(+\eta\omega^2\Delta u\) into \(e\). All \(F,g\) are uniformly bounded and tend to zero uniformly in time on fixed neighborhoods, by §1.

The initial difference vanishes. Integrate (3) against \(p\). Antisymmetry pairs \(F\) with the edge gradient. By §2 the integral of the parenthesis is \(o(1)\), uniformly over the upper integration limit, by cutting to a fixed space-time box and then taking the local limit. The contribution from \(e\) is \(o(\eta)\) by bounded total lifetime. Returning to the actual spins costs \(\omega^2\Delta u_o=o(\eta)\). We conclude that
\[
       \Delta z_o(T)=2\eta\int_0^T e^{-\eta t}s_o(t)\,dt+o(\eta)
                \qquad\text{uniformly for all }T\ge0.                \tag{4}
\]

Since \(b_i\le1\), the integral is at least \(e^{-2}\min(T,1)\). A common law of readout times with \(\mathbb E\min(T,1)\ge m_*/4\) thus gives a separation at least \(e^{-2}m_*\eta/4\) for small \(\eta\). At least one bias is at least half that. For smaller truncated mean, the mixed input and the comparison in §1 for \(T\le1\) give \(|z_o^\pm(T)|\le T+O(\eta)\), by the probability of a target reset. Using the norm bound one after time one gives absolute average at most \(m_*/4+O(\eta)\), separated from the target. This proves the claim for fixed and randomized readouts, with just two time-independent single-site noise choices.
