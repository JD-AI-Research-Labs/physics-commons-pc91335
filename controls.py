"""Numerical cross-checks of the dimension bounds, not a proof.

Run with Python 3 and NumPy. All matrices use the |a b i j> basis.
The ordered-pair QFI is evaluated directly on the density matrix.
The variational tests use the separate factors that generated the state.
"""
from math import sqrt

import numpy as np
from numpy.linalg import eigh, eigvalsh, norm, svd

TOL = 2e-9
CUT = 1e-12


def adj(a):
    return a.conj().T


def equal(a, b):
    np.testing.assert_allclose(a, b, atol=TOL, rtol=0)


def bounds(d):
    """Compare the smaller root in (1), the previous bound, and (10)."""
    s = sqrt(d)
    h, b = 1 + s, 1 / 12
    w0 = (h + sqrt(h*h - s))**-2

    def residual(w):
        return 2*sqrt(b + h*h*w) - 1 - b*(1 + 1/h) - s*w

    lo, hi = 0., w0
    assert residual(lo) < 0 < residual(hi)
    for _ in range(60):
        mid = (lo + hi) / 2
        if residual(mid) < 0:
            lo = mid
        else:
            hi = mid
    equal(residual(mid), 0)
    assert 0 < mid < w0
    equal((s + w0)/h, ((sqrt(s*s + s + 1) - 1)/s)**2)
    a0, b0 = 1 + 8/s, 5/(2*h)
    second_gap = (a0 + b0)**2 / (4*a0*(1 + a0)*h*h*s)
    if d == 10**12:
        assert abs(16*s**3*second_gap - 2) < 1e-4
        assert abs(16*s**3*w0/h - 4) < 1e-4
    return (s + mid)/h, s/h + second_gap


def probes(d):
    """Return column factors of PPT probes, including Pál et al.'s first family."""
    k = d*d
    s = sqrt(d)
    p = s/(s + 1)
    pal = np.zeros((4*k, k + d), complex)
    for i in range(d):
        pal[k + i*d + i, k + i] = sqrt((1 - p)/(2*d))
        for j in range(d):
            phase = np.exp(-2j*np.pi*i*j/d)
            pal[i*d + j, i*d + j] = sqrt(p/(2*k))
            pal[3*k + j*d + i, i*d + j] = phase * sqrt(p/(2*k))
            pal[2*k + j*d + j, k + i] = phase * sqrt((1 - p)/(2*k))
    yield "Pal", pal
    even = np.eye(4*k, 1)
    yield "zero odd", even
    yield "saturated", np.hstack([sqrt(.8)*pal, sqrt(.2)*even])
    h = s + 1
    eta = 2*s + .5
    alpha = (1 - 5/(4*eta))/eta
    cs = 4/alpha + 32 + 8/s
    odd_weight = 1/(8*s*cs + 1)
    mix = 1/(8*h*h)
    tilted = sqrt(1 - odd_weight)*even
    tilted[k] = sqrt(odd_weight)
    yield "tilted", np.hstack([sqrt(1-mix)*pal, sqrt(mix)*tilted])
    rng = np.random.default_rng(900 + d)
    shape = (2, d, 2*k)
    x, y = [rng.normal(size=shape) + 1j*rng.normal(size=shape) for _ in range(2)]
    prod = np.einsum("ail,bjl->abijl", x, y).reshape(4*k, -1)
    prod /= norm(prod, axis=0)
    yield "product", prod[:, :1]
    yield "mixed", np.hstack([sqrt(.7)*pal, sqrt(.3/(2*k))*prod])
    yield "full", np.hstack([sqrt(.95)*prod/sqrt(2*k), sqrt(.05/(4*k))*np.eye(4*k)])


def spectral_qfi(rho, k):
    lam, u = eigh(rho)
    assert lam.min() >= -TOL
    H = np.repeat([2, 0, 0, -2], k)
    H_eig = adj(u) @ (H[:, None]*u)
    den = lam[:, None] + lam
    num = (lam[:, None] - lam)**2 * abs(H_eig)**2
    return 2*np.sum(num[den > CUT] / den[den > CUT])


def check(d, name, U):
    k, s, h = d*d, sqrt(d), 1 + sqrt(d)
    rho = U @ adj(U)
    equal(np.trace(rho), 1)
    pt = rho.reshape(2, 2, d, d, 2, 2, d, d).transpose(0, 5, 2, 7, 4, 1, 6, 3)
    assert eigvalsh(pt.reshape(4*k, 4*k)).min() >= -TOL
    a = spectral_qfi(rho, k)/16
    assert a <= min(bounds(d)) + TOL
    odd = rho[k:3*k, k:3*k]
    q = np.trace(odd).real
    if name == "zero odd":
        equal([q, a], [0, 0])
        return
    if name in ("product", "mixed", "full", "tilted"):
        assert norm(rho[:k, k:3*k]) > CUT
        assert abs(np.trace(odd[:k, :k]) - q/2) > CUT
    t = q/(2*d*s)
    left, lam, right = svd(rho[:k, 3*k:])
    o = eigvalsh(odd).clip(min=0)
    nu, delta = 1 - q - 2*sum(lam), s*q - 2*sum(lam)
    assert min(nu, delta) >= -TOL
    assert norm((t - lam).clip(min=0))**2/t <= 2*delta + TOL
    assert norm((np.sqrt(o) - sqrt(q/d)).clip(min=0))**2 <= 2*delta/s + TOL
    if name in ("Pal", "saturated"):
        equal(delta, 0)
        assert a <= s/h + TOL
        if name == "Pal":
            equal(a, s/h)
        else:
            assert nu > .1

    # SVD puts T into [diag(sqrt(g)),0]. Use the same column basis for R and O.
    U = np.pad(U, ((0, 0), (0, max(0, k - U.shape[1]))))
    A, Y = U[:k], left @ right @ U[3*k:]
    # Evaluate the maximum in (6) on the support of the Gram matrix.
    loss = 1 - q - a
    mass, basis = eigh(adj(U) @ U)
    delta_eig = adj(basis) @ (adj(A) @ A - adj(Y) @ Y) @ basis
    den = mass[:, None] + mass
    equal(loss, 2*np.sum(abs(delta_eig[den > CUT])**2 / den[den > CUT]))

    l, root, v = svd(A + Y, full_matrices=True)
    T = adj(l) @ (A + Y) @ adj(v)
    R = adj(l) @ (A - Y) @ adj(v)
    Orows = U[k:3*k] @ adj(v)
    # Give each null row a fresh zero column shared by all factors.
    for i in np.flatnonzero(root <= CUT):
        T, R, Orows = [np.pad(matrix, ((0, 0), (0, 1))) for matrix in (T, R, Orows)]
        for matrix in (T, R, Orows):
            matrix[:, [i, -1]] = matrix[:, [-1, i]]
    equal(norm(R)**2, nu)
    rows = R / np.where(root > CUT, root, np.inf)[:, None]
    D, E = rows[:, :k], rows[:, k:]
    equal(D, adj(D))
    m, Q = eigh(D)
    inv = np.where(1 - m*m > CUT, 1 - m*m, np.inf)**(-.5)
    V = (Q*inv) @ adj(Q) @ E
    J = np.block([[D, E], [adj(E), -adj(V) @ D @ V]])
    equal(T @ J, R)
    assert max(abs(eigvalsh(J))) <= 1 + TOL
    assert norm(J)**2 <= 2*norm(rows)**2 + TOL
    z = norm(Orows @ J)**2
    assert 4*t*norm(rows)**2 <= nu + 8*delta + TOL
    assert z <= min(q, h*(nu + 10*delta)) + TOL
    assert loss*(nu + z) + TOL >= nu**2

    # Evaluate the filtered trial and the lower bound in section 5 separately.
    f = np.minimum(1, np.sum(abs(T)**2, axis=0)/(4*t))
    if name == "full":
        assert np.any((f > CUT) & (f < 1 - TOL))
    Z = J * np.maximum.outer(f, f)
    weighted = np.sum(abs(R)**2, axis=1) @ f[:k]
    linear = np.vdot(R, T @ Z).real
    cost = (norm(T @ Z)**2 + norm(R @ Z)**2)/2 + norm(Orows @ Z)**2
    trial = 2*linear - cost/h
    assert linear + TOL >= weighted >= nu - 2*delta - TOL
    assert h*loss + TOL >= trial >= weighted - 5*nu/(2*h) - 8*delta/s - TOL

    # Third trial, including the singular cases and an unsaturated PPT mixture.
    J0 = J.copy()
    J0[k:, k:] = 0
    eta = 2*s + .5
    alpha = (1 - 5/(4*eta))/eta
    cs = 4/alpha + 32 + 8/s
    cost0 = (nu + norm(R @ J0)**2)/2 + norm(Orows @ J0)**2
    assert cost0 <= (s + .75)*nu + cs*delta + TOL
    assert loss*cost0 + TOL >= nu**2
    if name == "tilted":
        assert 0 < 4*cs*delta < nu
        assert 1 - q - nu**2/(nu+q) > s/h + TOL
        assert a <= s/h + TOL


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks.")
    for d in (2, 3, 4, 5):
        for name, U in probes(d):
            check(d, name, U)
        print(f"d={d} passed seven probe checks")
    for d in (10, 100, 10_000, 10**8, 10**12):
        bounds(d)
    print("Additional dimension checks passed")
