# An all-dimensional criterion and matching scales for noisy exchange

Use the physical model, targets, initial ancillas and notation of [PROOF](PROOF.md). The noise budget per local term is \(\delta\). Define
\[
 h_o(\eta)=\eta\int_0^\infty e^{-\eta t}
             (e^{tQ}{\bf1})_o\,dt,\qquad \eta>0 .
\]
In this note the family can have arbitrary reset sets and rates obeying PROOF §1, in any fixed dimension. The constants in estimates do not depend on the number of sites, readout vertex, reset sets or time.

## 1. Bounds

Suppose \(0<\omega\le\rho\le1\), with \(0<\eta\le1\) such that \(2\rho^2\eta\le\delta\). The physical coupling can depend on the size. Start from the maximally mixed system. Apply **static, single-site depolarization** at physical rate \(\eta\omega^2\) on each system site. It is allowed since the diamond distance between channels is at most two. At every physical time \(s\), writing \(h=h_o(\eta)\), one has
\[
 m(o)-\langle Z_o\rangle_s\ \ge\
 m_*h-C\left[\rho h+\rho^2
       \left(1+\sqrt{\frac h\eta \log(2+h/\eta)}\right)\right].       \tag{6}
\]
This one-sided bound works also after any common averaging of times. It requires no noise on the ancillas.

Consequences include the following.

* Fix any \(A>0\). Allow \(0<\omega\le A\delta^{1/4}\). The following are equivalent in every dimension. The target spin relaxes uniformly. The quantity \(\sup_{\rm family}h_o(\eta)\) tends to zero as \(\eta\downarrow0\). There is a preassigned-time simulator guarantee with bias tending to zero uniformly, under the full bounded local error class. For necessity static single-site depolarization suffices, even allowing common randomization of the readout time.
* For the negative implication only, one can even allow \(\omega\le\rho(\delta)\), with \(\rho\ge\delta^{1/4}\) and \(\rho^6\log(2/\delta)=o(\delta)\).
* For fixed \(A>0\), on any instances where \(h_o(\sqrt\delta)/\sqrt\delta\to\infty\), the optimal worst-case error is of order \(h_o(\sqrt\delta)\). This includes examples with bounded readout distance and errors of orders \(\delta^{1/4}\) in dimension one, \(1/\log(2/\delta)\) in dimension two, and order one in dimension three and above. Section 5 also covers \(h_o(\sqrt\delta)=O(\sqrt\delta)\) with deterministic times and allowed time-dependent errors.

The coupling restrictions concern this refinement. The coherent obstruction for unbounded readout distance in PROOF §2 needs only a size-uniform finite bound at each fixed noise budget.

## 2. Walk entropy

Write \(p_i(t)=(e^{tQ})_{oi}\), \(s_o(t)=\sum p_i(t)\) and \(D(t)=\sum_{ij} a_{ij}(p_i-p_j)(\log p_i-\log p_j)\), summing each undirected edge once. For \(t>0\) all entries are positive by connectedness. Differentiation of \(-\sum p_i\log p_i\), followed by integration by parts, gives
\[
 \int_0^\infty e^{-\eta t}D(t)\,dt
 =\int_0^\infty\sum_i(\eta+b_i)e^{-\eta t}p_i(t)\log(1/p_i(t))\,dt
   -\int_0^\infty\sum_i b_i e^{-\eta t}p_i(t)\,dt .
\]
The entropy at zero vanishes by continuity. Work first on a finite graph and pass down to zero time by positivity of the dissipation.

The joint density \(f_i(t)=(\eta+b_i)e^{-\eta t}p_i(t)\) integrates to one. It is the law of the site and time of stopping by killing or a rate-\(\eta\) clock, whichever comes first. Its mean time is \(h/\eta\). Its mean lattice distance from \(o\) is at most \(2dh/\eta\), by integrating the jump intensity of the surviving walk. Put \(L=1+h/\eta\). Compare \(f\) by nonnegativity of relative entropy to the probability density proportional to \(\exp(-(t+|i-o|_1)/L)\) on time and the full lattice. Its normalizing integral is at most \(C_d L^{d+1}\) by geometric summation. Hence
\[
 \mathbb E_f[-\log f]\le C_d\log(2+h/\eta).
\]
Here \(\log(1/p_i)=-\log f_i+\log(\eta+b_i)-\eta t\), with the last two terms at most \(\log 2\) in sum. This proves the same upper bound for integrated dissipation.

Since \((x-y)(\log x-\log y)\ge 2(x-y)^2/(x+y)\), Cauchy–Schwarz, \(\sum_{ij}(p_i+p_j)\le2d\,s_o(t)\) and \(a_{ij}\ge a_*\) imply
\[
 \int_0^\infty e^{-\eta t}\sum_{ij}|p_i(t)-p_j(t)|\,dt
       \le C\sqrt{(h/\eta)\log(2+h/\eta)}.                           \tag{7}
\]
Moreover \(\int_0^\infty e^{-\eta t}\sum_{i\in P}p_i(t)dt\le1/b_*\) by the same stopping law. The joint-density comparison retains the dependence on the stopped lifetime. This sharper form was suggested in the independent review.

## 3. Local cancellation in the corrected equation

Let \({\cal N}=\sum_i({\cal R}_{i,I/2}-{\rm id})\) with the indicated single-site replacement, so the physical perturbation is \(\eta\omega^2{\cal N}\). Use \(U_i,W_i,Z_i',A_i\) of PROOF §3 and write \(z_i=\langle Z_i\rangle\), \(y_i=\langle A_i\rangle\). Those operator formulas hold for any \(\omega\), with size-uniform constants. In particular \(|\langle U_i\rangle|\le C(\omega+\eta\omega^2)\) follows from the scalar damping equation and its zero initial value. Thus
\[
 \|z-y\|_\infty\le C\omega^2,\qquad
 \|{\cal N}^*(A_i-Z_i)\|\le C\omega .
\]
In slow time \(T=\omega^2s\), \({\cal N}^*Z_i=-Z_i\). Equation (2) of PROOF becomes
\[
 \dot y=(Q-\eta I)y+(b_i m_i)_i
      +(Q-\eta I)(z-y)
      +\omega^2(\langle VZ'_i\rangle)_i
      +\eta(\langle{\cal N}^*(A_i-Z_i)\rangle)_i.                    \tag{8}
\]
The input gives \(y(0)=0\).

Two terms need their spatial structure. The \(Q(z-y)\) term is a divergence of antisymmetric edge quantities of magnitude at most \(C\omega^2\), plus pin terms of magnitude at most \(C\omega^2\) at the resets. The same holds for \(\omega^2\langle VZ'_i\rangle\). Indeed \(VZ'_i\) is obtained by applying one common linear map to \(VZ_i\), using the same \(P_0,R^{-1}\) and \(V\) at each stage in PROOF §3. The first commutator \(VZ_i\) is the sum of reset terms at \(i\) and edge terms \(V_{ij}Z_i\). On edge \(ij\) one has \(V_{ij}(Z_i+Z_j)=0\) because the swap preserves the total spin. Thus opposite ends give exactly opposite operators after the common linear map. Each individual contribution still has norm bounded by an absolute local constant by the support and norm argument of PROOF §3. Other contributions in the last two error groups of (8), namely \(-\eta(z-y)\) and the last term, are bounded by \(C\eta\omega\).

Put \(w'=(Q-\eta I)w+(b_i m_i)_i,\ w(0)=0\). By Duhamel and the exact edge cancellation, divergences in (8) contribute at most \(C\omega^2\) times the left side of (7) to \(|y_o(T)-w_o(T)|\). The pin terms contribute at most \(C\omega^2/b_*\). The remaining source contributes at most \(C\omega h\) since the discounted survival integrates to \(h/\eta\). These estimates hold at every \(T\).

Finally \(w\) increases componentwise, with
\[
       m-w(\infty)=\eta(\eta I-Q)^{-1}m\ge m_* h(\eta)
\]
componentwise, where \(m\) denotes the vector \(m(i)\) and \(h(\eta)\) the vector of clock probabilities. The readout discrepancy costs another \(C\omega^2\). This proves (6).

## 4. Uniform criterion and examples

The target relaxation criterion follows from the bounds \(m_*s_o(T)\) and \(2s_o(T)\) of PROOF §2 and the inequalities
\[
 (1-e^{-1})s_o(1/\eta)\le h_o(\eta)\le\eta T+s_o(T).
\]
For the negative implication take \(\eta=\delta/(2\rho^2)\). In the stated larger coupling regime the subtracted term in (6) tends to zero uniformly even using \(h\le1\). Lack of uniform relaxation means \(\sup h_o(\eta)\) stays bounded below. For \(A<1\) one can increase the cap to \(\delta^{1/4}\) in this negative implication. For the positive direction use any fixed \(a\in(0,\min(A,1)]\), \(\omega=a\delta^{1/4}\). Equation (3) of PROOF holds with error scales \(\omega^2+\delta/\omega^2=O_a(\sqrt\delta)\) in the source and \(O_a(\sqrt\delta)\) on readout. This follows by the identical local correction with \(\delta=a^{-4}\omega^4\). Use slow time \(T=1/\sqrt\delta\), or physical time \(s=1/(a^2\delta)\), as in PROOF (4). The upper bound is \(C_a h_o(\sqrt\delta)\) since \(s_o(t)\ge e^{-t}\) implies \(h_o(\eta)\ge\eta/(1+\eta)\).

For a fixed \(A>0\), take \(\rho=A\delta^{1/4}\) for small \(\delta\). Then \(\eta=\sqrt\delta/(2A^2)\) and \(\rho^2=2A^4\eta\). Rescaling the rate by a fixed factor changes \(h_o\) by at most a fixed factor, since it is the expectation of \(1-e^{-\eta\tau_{\rm kill}}\). Dividing (6) by \(h\), the error is bounded by
\[
 C_A\left[\rho+\frac{\eta}h+
                \sqrt{\frac\eta h\log(2+h/\eta)}\right].
\]
It tends to zero when \(h/\eta\to\infty\).

For examples take lattice cubes centered at the sole pin \(o\), all rates one. With \(Q_0\) the generator without killing and \(G_\eta=(\eta I-Q_0)^{-1}_{oo}\), the rank-one resolvent identity gives \(h_o(\eta)=1/(1+G_\eta)\). At fixed \(\eta\) this converges as the cube grows to the corresponding value for the full lattice. Couple the walks until the boundary and use dominated convergence in the discounted return integral. Fourier transformation on the full lattice gives
\[
 G_\eta=(2\pi)^{-d}\int_{[-\pi,\pi]^d}
           \frac{dk}{\eta+2\sum_{j=1}^d(1-\cos k_j)}.
\]
The denominator is comparable to \(\eta+|k|^2\). Radial integration gives orders \(\eta^{-1/2},\log(2/\eta),1\) in dimensions one, two, and at least three respectively. Taking arbitrarily large finite cubes for each \(\eta\) gives the lower examples. The corresponding uniform upper bounds in low dimensions follow from PROOF §4. Thus bounded distance alone fails to give even target uniform relaxation in dimension three and above.

## 5. A direct finite-time lower bound for the remaining scale

For a deterministic readout and time-dependent local errors, a two-choice final perturbation supplies a lower bound \(c_A\sqrt\delta\) on any graph. Here \(\rho=A\delta^{1/4}\) and \(\eta=\sqrt\delta/(2A^2)\) as above. During the final slow interval of fixed short length \(\ell\), replace only the measured spin at slow rate \(\eta\) by either \(+Z\) or \(-Z\) pure states. Use zero perturbation before the interval. Denote the two slow generators on the interval by \(D_\pm\), and the two replacement channels by \(R_\pm\). Equations (2) and the local norm bounds in PROOF give
\[
 \|A_o-Z_o\|\le C\omega,\qquad
 \|D_\pm^* A_o\|\le C,\qquad
 \|e^{tD_\pm^*}Z_o-Z_o\|\le C'(t+\omega).
\]
The last bound follows by integrating on \(A_o\) and applying contraction twice. Choose \(\ell>0\) small, then \(\delta\) small, so the last bound is below \(\min(1/2,m_*/2)\) for \(t\le\ell\). If the whole slow time is shorter than \(\ell\), even the clean evolution from the mixed state has bias at least \(m_*/2\). Otherwise
\[
 (R_+^*-R_-^*)e^{tD_+^*} Z_o\succeq I,\qquad 0\le t\le\ell ,
\]
because at zero this is \(2I\) and the map norm is at most two. Duhamel and unital positivity for \(D_-^*\) give a difference of at least \(\eta\ell\) between the two outputs from their common input. At least one absolute error is at least \(\eta\ell/2\). Together with (6) for \(h/\eta\) above a sufficiently large fixed constant this proves matching order \(h_o(\sqrt\delta)\) on every graph for the time-dependent class. The static noise proof of the all-dimensional uniform criterion did not use this last step.

For the stronger static version see [STATIC](STATIC.md). It treats \(h_o(\eta)\le M\eta\) for any fixed \(M\), \(0<\omega^2\le C_*\eta\), using two time-independent system-only single-site reset choices. Its proof also permits common random readout times. Together the two proofs give a lower bound \(c_A h_o(\sqrt\delta)\) on **every** graph even for the static noise class. Use (6) above a fixed sufficiently large threshold \(M\) for \(h/\eta\), and STATIC below it, with \(C_*=2A^4\).
