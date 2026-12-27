"""Small direct matrix and resolvent checks supplementing the analytic review."""
from functools import reduce

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags, eye, kronsum
from scipy.sparse.linalg import spsolve


def tensor(*factors):
    return reduce(np.kron, factors)


def verify_simulator():
    # Two system qubits followed by one exchange ancilla and four reset ancillas.
    identity = np.eye(2)
    s = np.array([[0.0, 1], [0, 0]])
    x, z = s + s.T, np.diag([1.0, -1])
    swap = np.eye(4)[[0, 2, 1, 3]]
    a, b, m = 0.7, 0.9, 0.45
    jumps = [np.sqrt(a) * swap]
    charges = [0]
    for u, v in np.ndindex(2, 2):
        jump = np.zeros((2, 2))
        jump[u, v] = np.sqrt(b * (1 + (-1)**u * m) / 2)
        jumps.append(tensor(jump, identity))
        charges.append(u - v)
    Z0, Z1 = tensor(z, identity, np.eye(32)), tensor(identity, z, np.eye(32))
    ancillas = [
        tensor(*([identity] * j + [s] + [identity] * (4 - j))) for j in range(5)
    ]
    h = sum(tensor(jump, lowering.T) for jump, lowering in zip(jumps, ancillas))
    h = h + h.T
    charge = (Z0 + Z1) / 2 + tensor(np.eye(4), sum(
        c * lowering.T @ lowering for c, lowering in zip(charges, ancillas)))
    theta = np.pi / 4
    twist = tensor(identity, np.array([[np.cos(theta), -np.sin(theta)],
                                      [np.sin(theta), np.cos(theta)]]), np.eye(32))

    def damping(B):
        out = np.zeros_like(B)
        for lowering in ancillas:
            l = tensor(np.eye(4), lowering)
            number = l.T @ l
            out += 4*l.T @ B @ l - 2*(number @ B + B @ number)
        return out

    def interaction(B):
        return 1j * (h @ B - B @ h)

    # The adjoint damping channel with z=exp(-2t) yields a polynomial in z
    # of degree at most 10. Five-point Gauss integrates its divided difference.
    nodes, weights = np.polynomial.legendre.leggauss(5)

    def integrated(B):
        base = tensor(B[::32, ::32], np.eye(32))
        ans = np.zeros_like(B)
        for r, w in zip((nodes + 1) / 2, weights / 2):
            evolved = B.copy()
            for j in range(5):
                L = 2**(2 + j)
                K = 2**(4 - j)
                slots = evolved.reshape(L, 2, K, L, 2, K)
                slots[:, 0, :, :, 1, :] *= r
                slots[:, 1, :, :, 0, :] *= r
                slots[:, 1, :, :, 1, :] *= r*r
                slots[:, 1, :, :, 1, :] += (1 - r*r) * slots[:, 0, :, :, 0, :]
            ans += (evolved - base) * w / (2*r)
        return ans

    U = integrated(interaction(Z0))
    W = integrated(interaction(U))
    V3 = integrated(interaction(W))
    w = 0.37
    A = Z0 + w*U + w*w*W + w**3*V3
    LZ = a*(Z1 - Z0) + b*(m*np.eye(128) - Z0)
    checks = {
        "axial charge": charge @ h - h @ charge,
        "rotated readout": twist.T @ Z1 @ twist + tensor(identity, x, np.eye(32)),
        "first correction": U - interaction(Z0)/2,
        "vacuum": (A - Z0)[::32, ::32],
        "corrected equation": damping(A) + w*interaction(A) - w*w*LZ - w**4*interaction(V3),
    }
    for name, diff in checks.items():
        residual = np.max(abs(diff))
        print(name, f"{residual:.3g}")
        assert residual < 5e-13
    assert 2*np.linalg.norm(w*(twist @ h @ twist.T - h), ord=2) <= np.pi*w


def verify_pinned_cubes():
    # Compare sparse killed-chain solves against unpinned product return kernels.
    for dimension, width in ((1, 81), (2, 21), (3, 11)):
        diagonal = np.full(width, 2.)
        diagonal[0] = diagonal[-1] = 1.
        offdiag = -np.ones(width - 1)
        line = diags([offdiag, diagonal, offdiag], [-1, 0, 1])
        eigenvalues, eigenvectors = eigh_tridiagonal(diagonal, offdiag)
        weights = eigenvectors[width // 2]**2
        values, masses, laplacian = eigenvalues, weights, line
        for _ in range(1, dimension):
            laplacian = kronsum(laplacian, line)
            values = np.add.outer(values, eigenvalues)
            masses = np.multiply.outer(masses, weights)
        size = width**dimension
        root = size // 2
        pin = np.zeros(size)
        pin[root] = 1
        for eta in [0.1, 0.01, 0.001]:
            killed = (laplacian + diags(pin) + eta*eye(size)).tocsc()
            h = spsolve(killed, eta*np.ones(size))[root]
            green = np.sum(masses / (values + eta))
            print(f"d={dimension} n={size} eta={eta} h={h:.10f}")
            assert abs(h - 1/(1 + green)) < 2e-11


if __name__ == "__main__":
    verify_simulator()
    verify_pinned_cubes()
