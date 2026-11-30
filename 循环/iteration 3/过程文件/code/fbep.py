"""Finite-bandwidth unfolding of exceptional points: model and verification core.
Used by verify_all.py and extensions.py.

Locked model (see ../model.md):
  system amplitudes a (2 modes), auxiliary (reservoir pseudo-)modes c (m modes)
  EP criterion for the 2x2 Markov generator: q(A0) = 0 and N = A0 - z0 I != 0 (see Model.is_ep).
  i d/dt (a, c) = A_r (a, c),   A_r = [[B, sqrt(r) V], [sqrt(r) V^dag, -i r P/2]]
  B = h - i D (h Hermitian, D >= 0), V in C^{2 x m}, P = diag(rho) > 0, eps = 1/r.
Markov limit r -> infinity at fixed (B, V, P):  A0 = B - i S,  S = 2 V P^-1 V^dag.
Memory matrices:  T = 4 V P^-2 V^dag,  U = 8 i V P^-3 V^dag.
"""
import numpy as np

I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)


class Model:
    def __init__(self, B, V, rho, name=""):
        self.B = np.asarray(B, dtype=complex)
        self.V = np.asarray(V, dtype=complex).reshape(2, -1)
        self.rho = np.asarray(rho, dtype=float).ravel()
        self.name = name

    # Markov data and memory moments
    @property
    def S(self):
        return 2 * self.V @ np.diag(1 / self.rho) @ self.V.conj().T

    @property
    def T(self):
        return 4 * self.V @ np.diag(1 / self.rho**2) @ self.V.conj().T

    @property
    def U(self):
        return 8j * self.V @ np.diag(1 / self.rho**3) @ self.V.conj().T

    @property
    def A0(self):
        return self.B - 1j * self.S

    @property
    def z0(self):
        return np.trace(self.A0) / 2

    @property
    def N(self):
        return self.A0 - self.z0 * I2

    def q(self):
        """q(A0) = (tr A0)^2/4 - det A0, so that (lambda_+ - lambda_-)^2 = 4 q.

        q = 0 only means that the two eigenvalues of A0 coincide. A0 has an EP (a nontrivial Jordan
        block) iff q = 0 AND N = A0 - z0 I != 0; a scalar matrix has q = 0 but no EP. Use is_ep().
        """
        N = self.N
        return N[0, 0] ** 2 + N[0, 1] * N[1, 0]

    def is_ep(self, tol=1e-12):
        """True iff A0 has a second-order EP: |q(A0)| <= tol and ||N|| > tol (N nonzero, N^2 = 0)."""
        return bool(abs(self.q()) <= tol and np.linalg.norm(self.N) > tol)

    # finite bandwidth
    def Sigma(self, z, r):
        return r * self.V @ np.diag(1 / (z + 0.5j * r * self.rho)) @ self.V.conj().T

    def dSigma(self, z, r):
        return -r * self.V @ np.diag(1 / (z + 0.5j * r * self.rho) ** 2) @ self.V.conj().T

    def M(self, z, r):
        return z * I2 - self.B - self.Sigma(z, r)

    def F(self, z, r):
        return np.linalg.det(self.M(z, r))

    def dF(self, z, r):
        M = self.M(z, r)
        Mp = I2 - self.dSigma(z, r)
        # d det M = tr(adj(M) M'), adj of 2x2
        adj = np.array([[M[1, 1], -M[0, 1]], [-M[1, 0], M[0, 0]]])
        return np.trace(adj @ Mp)

    def d2Sigma(self, z, r):
        return 2 * r * self.V @ np.diag(1 / (z + 0.5j * r * self.rho) ** 3) @ self.V.conj().T

    def d2F(self, z, r):
        """F'' for the 2x2 case: d^2 det M = 2 det M' + tr(adj(M) M'')."""
        M = self.M(z, r)
        Mp = I2 - self.dSigma(z, r)
        Mpp = -self.d2Sigma(z, r)
        adj = np.array([[M[1, 1], -M[0, 1]], [-M[1, 0], M[0, 0]]])
        return 2 * np.linalg.det(Mp) + np.trace(adj @ Mpp)

    def full(self, r):
        m = self.V.shape[1]
        A = np.zeros((2 + m, 2 + m), dtype=complex)
        A[:2, :2] = self.B
        A[:2, 2:] = np.sqrt(r) * self.V
        A[2:, :2] = np.sqrt(r) * self.V.conj().T
        A[2:, 2:] = np.diag(-0.5j * r * self.rho)
        return A

    # predictions
    def c1(self):
        """First-order unfolding coefficient: (z+ - z-)^2 = 4 eps c1 + O(eps^2)."""
        return self.z0 * np.trace(self.N @ self.T)

    def c2(self):
        """Zero-contraction coefficient: r (z+ - z-) -> +- c2 when tr(NT) = 0."""
        T = self.T
        disc = np.trace(T) ** 2 - 4 * np.linalg.det(T)
        return self.z0 * np.sqrt(disc + 4 * np.trace(self.N @ self.U))

    def guesses(self, r):
        eps = 1 / r
        z0, T = self.z0, self.T
        c1 = self.c1()
        if abs(c1) > 1e-12:
            w = np.sqrt(eps * c1)
            mid = eps * z0 * np.trace(T) / 2
            return [z0 + mid + w, z0 + mid - w]
        # second order: y^2 - y z0 trT + z0^2 (det T - tr(NU)) = 0, w = eps y
        coeffs = [1, -z0 * np.trace(T), z0**2 * (np.linalg.det(T) - np.trace(self.N @ self.U))]
        ys = np.roots(coeffs)
        return [z0 + eps * y for y in ys]


class RootFindingError(RuntimeError):
    pass


def newton(f, df, z, tol=1e-13, maxit=200, ftol=1e-10, eps_f=1e-15):
    """Newton iteration with an explicit convergence test.

    Convergence (both required):
      (i)  step criterion within maxit iterations: |step| <= max(tol*max(1,|z|), 10*eps_f/|f'(z)|).
           The second term is the round-off limit of a root: f is evaluated with absolute error ~eps_f, so a
           root is determined only to ~eps_f/|f'|. Near a nearly coincident root pair |f'| is small and this
           floor dominates; requiring a smaller step would stall at round-off.
      (ii) residual |f(z)| <= ftol.
    Otherwise (zero or non-finite derivative, iteration cap reached without (i), or (ii) violated) raises
    RootFindingError. tol = 1e-13 is about 500 machine epsilons.
    """
    for _ in range(maxit):
        fz = f(z)
        d = df(z)
        if d == 0 or not np.isfinite(d):
            raise RootFindingError(f"zero or non-finite derivative at z={z}")
        step = fz / d
        z = z - step
        if abs(step) <= max(tol * max(1.0, abs(z)), 10 * eps_f / abs(d)):
            break
    else:
        raise RootFindingError(f"step-size criterion not met in {maxit} iterations at z={z}, |f|={abs(f(z)):.2e}")
    res = abs(f(z))
    if res > ftol:
        raise RootFindingError(f"residual |f|={res:.2e} exceeds ftol={ftol:.0e} at z={z}")
    return z


def slow_roots(model, r, split_tol=1e-7, ftol=1e-10):
    """The two slow roots of F(z) = det(z - B - Sigma_r(z)) near z0.

    Returns (z1, z2, unresolved).
    unresolved = True means: the two roots are NOT RESOLVED at working precision, i.e. the splitting implied
    by the local quadratic model at the critical point zc of F (root of F'), 2*sqrt(2|F(zc)|/|F''(zc)|),
    is below split_tol; then z1 = z2 = zc is returned. This is a numerical statement only. It does not
    certify an exact double root (e.g. alpha = 1 + 1e-10, r = 1e6 has a genuine splitting ~3e-8 that is
    reported as unresolved). Exact degeneracy must come from an independent argument, such as the
    scalar-self-energy theorem for E2 with alpha = 1.
    Because F is evaluated with absolute error ~1e-16, a coincident pair can only be resolved down to a
    splitting ~1e-8; split_tol = 1e-7 sits above that floor and below the smallest genuine splitting used in
    the paper (1.25e-6, E3 at r = 1e6). Otherwise both roots are found by Newton with deflation and polished
    on the undeflated F; every returned root has passed the convergence and residual tests in newton().
    """
    f = lambda z: model.F(z, r)
    df = lambda z: model.dF(z, r)
    d2f = lambda z: model.d2F(z, r)
    g = model.guesses(r)
    try:
        zc = newton(df, d2f, 0.5 * (g[0] + g[1]), ftol=1e-6)
        implied = 2 * np.sqrt(2 * abs(f(zc)) / abs(d2f(zc)))
        if implied < split_tol and abs(f(zc)) <= ftol:
            return zc, zc, True
    except RootFindingError:
        pass
    z1 = newton(f, df, g[0], ftol=ftol)
    # Deflated Newton only supplies a starting point for the second root: near a nearly coincident pair the
    # deflated function is ill-conditioned and its iteration may stall at round-off, so it is run without a
    # convergence requirement. The returned z2 is certified only by the strict Newton polish on the
    # undeflated F below (step-size AND residual tests).
    f2 = lambda z: f(z) / (z - z1)
    df2 = lambda z: (df(z) * (z - z1) - f(z)) / (z - z1) ** 2
    z2 = g[1]
    for _ in range(60):
        d2 = df2(z2)
        if d2 == 0 or not np.isfinite(d2):
            break
        step = f2(z2) / d2
        z2 = z2 - step
        if abs(step) < 1e-13 * max(1.0, abs(z2)):
            break
    z2 = newton(f, df, z2, ftol=ftol)
    if abs(z2 - z1) < 0.1 * split_tol:
        raise RootFindingError(f"deflation returned the same root twice at r={r}")
    return z1, z2, False


# ---------------------------------------------------------------- examples
def common_aux(d=-1.0, eta=1.0):
    """E1: two cavities + one common auxiliary (pseudo)mode; Markov limit = phase-1 common-channel model
    with J = k = 1, gamma = 1/2, delta = d (local losses 2 +- eta)."""
    B = np.array([[d / 2 - 1j * (2 + eta), 1], [1, -d / 2 - 1j * (2 - eta)]], dtype=complex)
    V = np.array([[0.5], [0.5]], dtype=complex)
    return Model(B, V, [1.0], name="common")


def independent_memory(alpha):
    """E2: independent auxiliary baths with memory-time ratio alpha (rho = (1, alpha))."""
    B = sx - 1j * np.diag([3.0, 1.0])
    rho = np.array([1.0, alpha])
    V = np.diag(np.sqrt(rho) / 2).astype(complex)
    return Model(B, V, rho, name=f"independent_alpha={alpha}")


def zero_contraction(rho_p=1.0, rho_m=2.0):
    """E3: two auxiliaries coupled to sigma_y eigen-combinations; S = I/2 but T non-scalar, tr(NT)=0."""
    B = sx - 1j * np.diag([3.0, 1.0])
    vp = np.array([1, 1j]) / np.sqrt(2)
    vm = np.array([1, -1j]) / np.sqrt(2)
    rho = np.array([rho_p, rho_m])
    c = rho / 4
    V = np.column_stack([np.sqrt(c[0]) * vp, np.sqrt(c[1]) * vm])
    return Model(B, V, rho, name="zero_contraction")
