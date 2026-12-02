"""Four-ring manuscript checks. Run with Python 3 and NumPy. Frequencies use J=1."""
import numpy as np
from audit import clean, reconstruct, fields


def second_order():
    z = -2.5j
    nilpotent = np.array([[-1j, 1], [1, 1j]])
    for widths in [(30, 60), (60, 30), (40, 40), (300, 600)]:
        moments = 1 / np.array(widths)
        h = moments[0] - moments[1]
        total = moments.sum()
        mat = np.diag(moments)  # epsilon times T in the general theorem
        square = mat @ mat
        nt = np.trace(nilpotent @ mat)
        discriminant = total**2 / 4 - np.linalg.det(mat)
        curvature = 4 * z**2 * np.trace(nilpotent @ (2j * square))
        pencil = (4 * z**2 * discriminant
                  + 4 * z * (2 * np.trace(nilpotent @ square) - total * nt / 2)
                  + nt**2)
        np.testing.assert_allclose([curvature, pencil],
                                   [-50 * total * h, -15 * total * h - 29 * h**2 / 4],
                                   atol=1e-14)
        print('widths, second-order gap:', widths, (4*z*nt + curvature + pencil).real)


def field_jacobian(tones, detunings=(0., 0.)):
    # Derivatives of S=I-i Z^{-1} with respect to b, q, d, J and port scales.
    b = np.array([-3j, -1j])
    q = np.array([7.5, 15.])
    d = -np.array(detunings) + 1j*np.array([15., 30.])
    blocks = []
    for w in tones:
        diag = w - b - q/(w+d)
        z = np.diag(diag) - np.array([[0, 1], [1, 0]])
        chi = np.linalg.inv(z)
        dz = np.zeros((13, 2, 2), complex)
        for j in range(2):
            dz[j, j, j] = -1
            dz[2+j, j, j] = -1j
            dz[4+j, j, j] = -1/(w+d[j])
            dz[6+j, j, j] = q[j]/(w+d[j])**2
            dz[8+j, j, j] = 1j*dz[6+j, j, j]
            dz[11+j, j, j] = diag[j]
            dz[11+j, 0, 1] = dz[11+j, 1, 0] = -0.5
        dz[10, 0, 1] = dz[10, 1, 0] = -1
        ds = (1j * chi @ dz @ chi).reshape(13, 4).T
        blocks.extend((ds.real, ds.imag))
    grad = np.zeros(13)
    sign = np.array([10., -10.])
    grad[4:6] = sign * (1/d**2).real
    grad[6:8] = sign * (-2*q/d**3).real
    grad[8:10] = sign * (-2j*q/d**3).real
    return np.vstack(blocks), grad


def information():
    for tones, detunings, rank in [
        ([-5, 0, 5], (0., 0.), 11), ([-16, -5, 5], (0., 0.), 13),
        ([-5, 0, 5], (.22, -.16), 13), ([-16, -5, 5, 16], (0., 0.), 13),
        ([-25, -5, 5, 25], (0., 0.), 13)
    ]:
        jac, grad = field_jacobian(tones, detunings)
        _, _, vt = np.linalg.svd(jac, full_matrices=False)
        assert np.linalg.matrix_rank(jac) == rank
        print('field Jacobian rank at tones and detunings:', tones, detunings, rank)
        if rank < 13:
            assert np.linalg.norm(vt[rank:] @ grad) > 1e-5
            known_j = np.delete(jac, 10, axis=1)
            assert np.linalg.matrix_rank(known_j) == 11
            null = np.linalg.svd(known_j, full_matrices=False)[2][-1]
            assert abs(null @ np.delete(grad, 10)) > 1e-5
        else:
            print('grid, detunings, unknown-loading bound:', tones, detunings,
                  1e-4 * np.linalg.norm(grad @ np.linalg.pinv(jac)))


def column_drift(step):
    # Only the frequency of inner ring 2 changes, after measuring column 1.
    first = clean((30, 30))
    second = clean((30, 30), bare=(-3j, step-1j))
    first[:, :, 1] = second[:, :, 1]
    return reconstruct(first)[0]


def budgets():
    lo, hi = 0., 0.01
    while abs(column_drift(hi)) < 1/60:
        lo, hi = hi, hi*1.05
        assert hi < 10
    for _ in range(50):
        mid = (lo+hi)/2
        if abs(column_drift(mid)) < 1/60:
            lo = mid
        else:
            hi = mid
    np.testing.assert_allclose(column_drift(-hi), column_drift(hi), atol=1e-12)
    print('ring 2 column drift |step|/J, MHz:', hi, hi*20)
    grid = np.linspace(-5, 5, 1001)
    difference = [abs((fields(w,(30,60))-fields(w,(60,30)))[0,0]) for w in grid]
    print('peak |w/J|, field difference:', abs(grid[np.argmax(difference)]), max(difference))
    n0 = 1/(2*1e-8)
    photons = 2*2*(3+2/2)*n0
    energy = photons * 6.62607015e-34 * 299792458 / 1550e-9
    print('photons and pJ per pair, photons and nJ for 59 pairs:',
          photons, energy*1e12, photons*59, energy*59*1e9)
    freq_per_k = (299792458/1550e-9) * 2.1e-5 / (299792458/(2*np.pi*580e-6*48e9))
    print('thermal shift, kHz:', freq_per_k*1e3*2*np.pi*1e6*2.50e-15/1e3)


if __name__ == '__main__':
    second_order()
    information()
    budgets()
