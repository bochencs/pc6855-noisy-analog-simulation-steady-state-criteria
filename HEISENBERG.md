# A primitive Heisenberg chain with only system Hamiltonian errors

The obstruction in [PROOF](PROOF.md) can use any computational-basis product input, in particular the all-zero state. It can also be implemented with errors confined to the system bonds. Here is a single model exhibiting both features.

Use a chain of \(n\ge2\) qubits, Hamiltonian \(H=\sum_{j=1}^{n-1} S_{j,j+1}\), and one reset at site \(n\) at rate one to \(\sigma=(I+mX)/2\), with \(0<m<1\). Up to a constant and a choice of units, \(H\) is the homogeneous isotropic Heisenberg interaction. Take the four reset jumps in the real \(X\)-eigenbasis, as in PROOF §1. The measured spin is \(X_1\). The system starts in any state diagonal in the computational basis. The ancillas start in vacuum.

The unique stationary state is the faithful product \(\sigma^{\otimes n}\), so the desired answer is \(m\). In fact it is invariant by direct substitution. In the stationary inner product the Hamiltonian part of the Heisenberg equation is skew-adjoint and the dissipative part is a negative orthogonal projection. A purely imaginary eigenmode \(A\) must therefore have the form \(A_0\otimes I_n\), and must satisfy \([H,A]=\lambda A\). The coefficients of the three traceless Pauli matrices at site \(n\) give
\[
                 [X_{n-1},A_0]=[Y_{n-1},A_0]=[Z_{n-1},A_0]=0
\]
by \(2S=I+X\otimes X+Y\otimes Y+Z\otimes Z\). Thus \(A_0\) acts trivially there as well. Continue along the chain to obtain only scalars. Boundedness of the semigroup excludes Jordan blocks on the imaginary axis, proving relaxation and uniqueness.

There is no uniform envelope. Starting from the maximally mixed input, the chain without the reset stays maximally mixed. For the unreset Heisenberg evolution \(A(t)\) of \(X_1\), define \(c_j(t)\) as the supremum of \(\|[A(t),B_j]\|\) over one-site contractions. Differentiating the commutator, dropping the homogeneous commutator evolution by variation of constants, and using the Pauli expansion of each swap gives
\[
 c_j(t)\le 2{\bf1}_{j=1}+3\sum_{k\sim j}\int_0^t(c_j(s)+c_k(s))ds.
\]
Indeed the commutator of \(S_{jk}\) with \(B_j\) is a sum of three two-site products with factors of norm at most one. Iterating yields \(c_n(t)\le2\sum_{\ell\ge n-1}(12t)^\ell/\ell!\). Haar averaging unitaries at \(n\) gives a spin-independent approximation to \(A(t)\) within \(c_n(t)\). The reset dissipator vanishes on that approximation and has norm at most two. By Duhamel the change in the target expectation is at most \(2\int_0^t c_n(s)ds\), tending to zero as \(n\to\infty\) for each fixed \(t\).

For the clean physical simulator the system Hamiltonian occurs as \(\omega^2 H\). The clean reduced system need not be real for this Hamiltonian. To obtain an exact all-time obstruction from the maximally mixed input, use axial symmetry about \(X\) as in PROOF §2. Rotate site \(j\) about \(Z\) by \((n-j)\pi/(2(n-1))\). Only the system Hamiltonian changes. The error has diamond norm at most \(\pi\omega^2/(n-1)\) on each bond and is identical on all bonds. The input is invariant under these rotations. The noisy \(X_1\) expectation is the clean expectation of a transverse \(Y_1\) spin, hence zero at all times from the maximally mixed input.

For general computational-basis inputs use the two opposite twists. Since each twist preserves the input, the two resulting readouts are \(y(t)\) and \(-y(t)\), where \(y\) is the same clean transverse expectation. For any fixed time or any prescribed common distribution of times, at least one of the two static perturbations has absolute bias at least \(m\). This gives the same worst-case lower bound without assuming any symmetry of the clean trajectory.

For the purely dissipative exchange model of PROOF, with all reset axes and the readout changed from \(Z\) to \(X\), one can use just one twist even for these general inputs. Indeed all jumps have real matrices. Changing phases of the individual ancillas makes the coupling Hamiltonian purely imaginary, preserving the vacuum and the damping. The clean master equation now preserves real density matrices. The reduced system state is real, so the transverse \(Y\) expectation vanishes at every time.
