# Boundary reset and exchange give a fixed-time criterion for noisy analog simulation

For PC-006855 we give a class with an exact obstruction at every readout time. We also give a necessary and sufficient geometric condition in dimensions one and two. The obstruction holds for the physical simulator with damped qubits, starting from a fixed product of maximally mixed system qubits and vacuum ancillas. A single static coherent perturbation makes the measured spin unbiased at every time. All target rates in the bulk can be independent of system size.

## 1. Setting and result

Take any finite connected nearest-neighbor subgraph of \(\mathbb Z^d\), with boundary or interior resets on a nonempty subset \(P\). At rate \(a_{ij}\in[a_*,1]\), \(a_*>0\), swap the qubits at the ends of each edge \(ij\). At rate \(b_i\in[b_*,1]\), \(b_*>0\), replace the qubit at \(i\in P\) by
\[
       \sigma_i=(I+m_i Z)/2,\qquad 0<m_*\le m_i\le m^*<1.
\]
Write \(b_i=0\) outside \(P\), and set \(b_i m_i=0\) there. The jumps are
\[
    l_{ij}=\sqrt{a_{ij}}\,S_{ij},\qquad
    l_{i,uv}=\sqrt{b_i\langle u|\sigma_i|u\rangle}\,|u\rangle_i\langle v|,
                    \quad u,v\in\{0,1\},
\]
where \(S\) is SWAP. There is no target Hamiltonian. We measure \(Z_o\) at a designated single vertex. The graphs may all be rooted at the same origin. Put \(D=\operatorname{dist}_{\rm graph}(o,P)\).

Use the simulator of Kashyap et al., arXiv:2404.11081v2, equations (2) and (5). In physical time its generator on states is
\[
 {\cal G}_{\omega,\delta}
   =4\sum_j {\cal D}_{s_j}
     -i\omega\left[\sum_j(l_j s_j^\dagger+l_j^\dagger s_j),\,\cdot\,\right]
     +\delta{\cal N},\qquad s_j=|0\rangle_j\langle1|.
\]
The ancillas start in vacuum. The local terms of \({\cal N}\) have diamond norm at most one, bounded support and bounded incidence, and can act on system and ancillas. The upper bound also allows time-dependent noise of this type. We consider the bias of a direct measurement of the local observable, as in the question. No claim about estimating it by solving the target equations on a classical computer is intended.

**Theorem.** Each target has a unique faithful stationary state with measured value \(m(o)\in[m_*,m^*]\). For any family of these models in \(d=1,2\), the following properties are equivalent.

1. The distances \(D\) are uniformly bounded.
2. \(Z_o\) relaxes under the target with an envelope tending to zero uniformly in system size and initial state.
3. The noisy simulator can estimate \(m(o)\) at a deterministic preassigned physical time with worst-case bias tending to zero uniformly in system size. This holds from all initial system states. For necessity it suffices to require the guarantee from the maximally mixed system state.

For the negative direction the simulator coupling can depend on the size and noise level with any finite size-uniform upper bound at each fixed \(\delta>0\). This includes the usual weak-coupling regime \(0<\omega\le1\). The time may depend on the size and be arbitrarily long. In the unbounded-distance case, properties 2 and 3 both fail in **every** dimension. The bias in property 3 can be at least \(m_*\) at all physical times, even for a randomly sampled time or a time average.

For the positive direction choose
\[
                  \omega=\delta^{1/4},\qquad t_{\rm phys}=\delta^{-1},
                       \qquad 0<\delta\le1.
\]
The bias is \(O(\delta^{1/4})\) in one dimension and \(O(1/\log(2/\delta))\) in dimension two, with computable constants. Section 4 gives an explicit finite-graph bound in any dimension.

When all \(m_i=m\), the targets are reversible with real spectrum under the stationary inner product. On a chain with one reset, both conclusions of the criterion occur for this same family of generators, according to the distance of the observation site from the reset. The gap tends to zero even for a family with certified fixed-time readout.

## 2. Target and exact obstruction

Use independent Poisson clocks for the swaps and resets. By tracking a label backward from a given site, its state is inherited from the initial system only if its path sees no reset. The path is a continuous-time random walk with symmetric rates \(a_{ij}\), killed at rates \(b_i\). Set
\[
    (Q f)_i=\sum_{j\sim i}a_{ij}(f_j-f_i)-b_i f_i,\qquad
    s_i(T)=(e^{TQ}{\bf1})_i .
\]
Here \(s_i(T)\) denotes survival, distinct from the ancilla lowering operators. For every finite graph \(Q\) is strictly negative definite by its quadratic form. At time \(T\) the probability that any output label still depends on the input is at most \(\sum_i s_i(T)\), tending to zero. On the complementary event the conditional channel prepares a product of the reset states, regardless of any initial entanglement. Thus the limiting state exists, is unique and lies in the convex hull of such product states. It is faithful. The single-site stationary spin \(m(i)\) is the mean of \(m_j\) at the killing vertex, and \(Qm(\cdot)+(b_jm_j)_j=0\).

If the reset states coincide, their common product is stationary. Each swap conjugation and each adjoint replacement map is self-adjoint for the inner product \(\operatorname{Tr}(\sigma^{\otimes n} A^\dagger B)\), by invariance and the product factorization. The gap is exactly the smallest eigenvalue of \(-Q\). The centered magnetizations span an invariant subspace with matrix \(Q\). The coupling bound above gives trace distance at most \(2\sum_i s_i(T)\) for arbitrary inputs, excluding a slower exponential rate in any mode. For a chain of \(n\) sites with one reset of rate one, the constant test vector already bounds this gap by \(1/n\).

The target spin vector obeys \(\dot z=Qz+(b_jm_j)_j\). Its error is at most \(2s_o(T)\). From the maximally mixed state it is at least \(m_*s_o(T)\), since the initial spin vector is zero. At fixed \(T\) reaching a reset takes at least \(D\) steps, and the number of jumps is dominated by a Poisson variable of mean \(2dT\). This excludes any uniform envelope when the distances are unbounded.

We now work directly with the physical generator. Fix a graph with \(D>0\). Let
\[
 \theta_i=\frac{\pi}{2}\min\{\operatorname{dist}_{\rm graph}(i,P)/D,1\},
 \qquad R_i=\exp(-i\theta_i Y/2),\qquad {\cal U}=\bigotimes_i R_i .
\]
Conjugate the entire clean simulator by \({\cal U}\) on the system only. The reset couplings and ancilla damping are unchanged. The edge interaction
\(\omega\sqrt{a_{ij}}S_{ij} X_{ij}^{\rm anc}\) changes by a Hermitian operator of norm at most \(\omega|\theta_i-\theta_j|\). Indeed the same rotation at both ends commutes with the swap. Conjugating by the remaining relative rotation changes a norm-one operator by at most twice the distance of that rotation from identity. Thus the change of the generator on each edge has diamond norm bounded by
\[
                            \pi\omega/D.                              \tag{1}
\]
It is exactly an allowed coherent error when \(D\ge\pi\omega/\delta\). If one imposes a bound on the sum of strengths incident on each site, increase the required distance by the maximum incidence. On a chain with one reset at the end opposite the readout, the angle increment is constant. All perturbed edges then use the same local coupling change.

From the maximally mixed initial system, the clean reduced system state commutes with joint \(Z\)-rotations at all times. In fact each edge coupling is invariant. For each reset matrix unit the system rotation gives a phase. Assign the opposite phase to \(s_j^\dagger\) by a rotation of its individual ancilla. This preserves both damping and the initial vacuum, proving the symmetry. In particular all clean transverse spin means vanish.

The mixed input is also invariant under \({\cal U}\). Consequently the noisy trajectory is precisely the clean one conjugated by \({\cal U}\). At \(o\) this turns \(Z\) into a transverse observable, so
\[
              \langle Z_o\rangle_{\rm noisy}(t_{\rm phys})=0
                    \quad\text{for every }t_{\rm phys}\ge0 .
\]
The output distribution on each fresh trial is a fair coin. This proves the obstruction, without invoking approach to a noisy stationary state or taking the weak-coupling limit. In particular, for every fixed noise budget and any size-uniform finite coupling bound, any family with unbounded \(D\) contains instances admitting this static perturbation. No uniform vanishing readout bias is possible.

The same rotation argument applies to other bulk interactions invariant under simultaneous spin rotations on each interaction support, provided the clean dynamics has the stated axial symmetry, the reset region stays fixed by the rotations, and the ideal readout stays separated from zero. A bounded-diameter term changes by \(O(1/D)\) times its strength, by factoring out a common rotation on its support.

## 3. A local equation for the noisy measured spins

For the positive result the observable evolves for a prescribed time without sampling an intermediate time. We use the local third-order correction in the proof of Kuang, Commons issue 6462, v1 README. That result uses an integrated expectation of a bounded local primitive. Here we apply the correction to the individual spins, whose equations close on a killed random walk. We give the proof to keep the time and error estimates explicit.

Write \({\cal G}^*=R+\omega V+\delta{\cal N}^*\) in Heisenberg form. For the observable \(B=Z_i\) lifted by identities define
\[
 U=-R^{-1}VB,\qquad W=-R^{-1}(1-P_0)VU,\qquad Z'=-R^{-1}VW,\qquad
 A_i=B+\omega U+\omega^2 W+\omega^3 Z'.
\]
Here \(P_0\) evaluates all ancillas in vacuum and tensors back the identity, and \(R^{-1}\) acts on the complementary space. Conjugation by the product of the ancilla \(Z\)'s gives odd parity to \(VB,VW\), so both inverse arguments have zero vacuum projection. Each individual off-diagonal ancilla factor has eigenvalue \(-2\) under \(R\), hence \(U=VB/2\). The identity \(P_0VU={\cal L}^*B\) follows by expanding the double commutator. Mixed ancillas give zero, and the vacuum block for one ancilla is \(l^\dagger B l-\{l^\dagger l,B\}/2\). Therefore
\[
 {\cal G}^* A_i=\omega^2{\cal L}^* Z_i+\omega^4 VZ'+\delta{\cal N}^* A_i .
                                                                        \tag{2}
\]
The symbol \(Z'\) denotes a correction, not a derivative.

Here are explicit norm constants. Take \(b\ge1\) bounding term support size for \(V,{\cal N}^*\), and \(q\ge1\) bounding the incidence for each sum on the augmented graph. Each term has completely bounded norm at most two and vanishes on identity. A sum of terms of support size at most \(s_*=1+4b\) incurs a factor at most \(D_0=2s_*q\) per application, in the sum of constituent norms. Each new term gains at most \(b\) sites. On each ancilla the expansion in \(I,s,s^\dagger,|1\rangle\langle1|\) uses coefficient maps of norm at most two by extracting blocks and taking a difference. These four operators are eigenvectors with eigenvalues \(0,-2,-2,-4\). On products, discard the zero mode and divide by the summed eigenvalues. Hence \(J_0=8^{s_*}\) bounds \(R^{-1}(1-P_0)\) without enlarging support. The four local applications in (2) fit inside \(s_*\). Use
\[
 u=D_0/2,\quad w=J_0D_0u,\quad z=J_0D_0w,\quad f=1+u+w+z.
\]
These bound the summed norms of \(U,W,Z',A_i\) for \(\omega\le1\).

Now take \(\omega=\delta^{1/4}\), \(\eta=\omega^2=\sqrt\delta\). At physical time \(s=0\) the expectation of \(U\) is zero. At all times
\[
     |(\partial_s+2)\langle U\rangle_s|\le D_0u(\omega+\delta).
\]
The equation holds almost everywhere for bounded measurable time-dependent noise. Integration gives \(|\langle U\rangle_s|\le D_0u\omega\). Thus \(y_i=\langle A_i\rangle\) differs from the measured \(z_i=\langle Z_i\rangle\) by at most \(C_0\eta\), \(C_0=D_0u+w+z\). At time zero they coincide. In the latter statement \(W,Z'\) also have zero vacuum projection.

In the slow variable \(T=\omega^2s\), (2) and \(\|Q\|_{\infty\to\infty}\le4d+1\) give
\[
 \dot y=Q y+(b_j m_j)_j+e(T),\qquad
 \|e(T)\|_\infty\le C_1\eta,\qquad
 C_1=D_0(z+f)+(4d+1)C_0 .
\]
By variation of constants and positivity of \(e^{TQ}\), for any initial system state
\[
 |\langle Z_o\rangle_{T/\omega^2}-m(o)|
 \le C_0\eta+2s_o(T)+C_1\eta\int_0^T s_o(v)\,dv .                       \tag{3}
\]
This estimate uses the noisy dynamics itself, including all ancillas. Its proof has no large-time expansion.

## 4. From walks to the criterion

Taking \(T=1/\eta\) in (3) gives the computable bias bound
\[
 C_0\eta+\left(\frac{2}{1-e^{-1}}+e C_1\right)h_o,\qquad
 h=\eta(\eta I-Q)^{-1}{\bf1}.                                           \tag{4}
\]
Indeed \(h_o=\eta\int_0^\infty e^{-\eta v}s_o(v)dv\) and \(s_o\) decreases. This is an observable-specific bound in any dimension, with the physical readout at \(s=1/\delta\).

Choose one nearest reset \(p\). Suppress every other killing event to get upper bounds. In the lattice cube of radius \(R>D\) centered at \(p\) in the maximum norm, consider the walk stopped at exit or killing at \(p\), whichever occurs first. Use the component containing \(o,p\). Set
\[
 L= b_*^{-1}+D/a_*,\qquad
 H_R=\sum_{k=0}^{R}\frac{1}{2d(2k+1)^{d-1}}.
\]
Then
\[
 {\mathbb P}_o(\text{exit before killing})\le L/H_R,\qquad
 {\mathbb E}_o(\text{stopped lifetime})\le L(2R+1)^d .                    \tag{5}
\]

Here are direct network proofs. Use edge conductances \(a_{ij}\), conductance \(b_p\) from \(p\) to ground, and connect exiting edges to a terminal of voltage one. The exit probability is the harmonic voltage, by conditioning on the next jump. If there is no exiting edge it is zero. Otherwise let \(I\) be the current into ground. Each edge current in absolute value is at most \(I\), by summing over a voltage level cut crossing it. A shortest path from \(o\) to \(p\) stays in the cube, so the voltage at \(o\) is at most \(LI\). Every radial cut between radii \(k\) and \(k+1\) carries current \(I\) and has total conductance at most \(2d(2k+1)^{d-1}\). Cauchy–Schwarz on these disjoint sets of edges bounds the total dissipated power below by \(I^2H_R\). The power equals the current \(I\) for unit terminal voltage. This proves the first inequality.

Ground both terminals and inject unit current at \(o\). The voltage vector equals the vector of expected occupation times before stopping, since the stopped generator is symmetric and its negative is the grounded conductance matrix. The maximum voltage is at \(o\). The same level cut argument bounds each edge current by one. The path to ground through \(p\) bounds the maximum by \(L\). Summing over vertices gives the second inequality.

The quantity \(h_o\) in (4) is the probability that an independent exponential clock of rate \(\eta\) rings before killing. Accordingly
\[
 h_o\le L\left[H_R^{-1}+\eta(2R+1)^d\right],\qquad
 s_o(T)\le L\left[H_R^{-1}+(2R+1)^d/T\right].
\]
Use (5) and a union bound, in the second case with Markov's inequality. Choose
\(R=D+1+\lceil\eta^{-1/(2d)}\rceil\), and replace \(\eta\) by \(1/T\) for the target bound. For bounded \(D\), \(H_R\) grows linearly in dimension one and logarithmically in dimension two. This proves the asserted rates and both positive implications. The same argument applies whenever the displayed sum over cut conductances has a uniform divergent lower bound and the exit regions have a known volume bound.

## 5. Scope

The obstruction uses the admitted unknown local coherent errors on the actual simulator. It applies to the direct expectation of a specified local spin and any averaging of that expectation over independently chosen times. It does not rule out a different protocol with calibrated control, a classical solution of the target, or noise restricted to a prescribed stochastic mechanism such as single-site depolarization. For the nonuniform negative result no bound on the readout time was imposed. A coupling that grows without bound with system size at fixed physical noise lies outside the criterion, as does a guarantee restricted to one specially chosen polarized initial state.

The criterion with bounded \(D\) is proved for dimensions one and two. In higher dimensions the sufficient condition (4) remains valid and unbounded distance remains an obstruction. A bounded distance by itself need not imply recurrent visits of the target walk to a reset in higher dimensions.
