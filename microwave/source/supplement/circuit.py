"""Linear circuit in cyclic MHz. A pole in this module is z/(2*pi MHz)."""
import numpy as np

J = 0.5
GAMMA = 0.30
PROBE = 0.99
WIDTHS = np.array([9., 24.])
TONES = np.array([-1.5, 0., 1.5])
POWER = 10**((-125.-30.)/10.)  # W incident at device
TEMPERATURE = 4.0              # K, effective system noise referred to device
BOLTZMANN = 1.380649e-23
PLANCK = 6.62607015e-34
IDENTITY = np.eye(2)
NAMES = ('J', 'k1', 'k2', 'Delta1', 'Delta2', 'GammaL', 'GammaR',
         'kappaL', 'kappaR', 'deltaL', 'deltaR', 'probe1', 'probe2')


def design(exchange):
    """Positive exchange puts the narrow reservoir on the lossier inner mode."""
    mean = np.mean(1/WIDTHS)
    half = np.ptp(1/WIDTHS)/2
    widths = 1/(mean + exchange*half*np.array([1., -1.]))
    return np.array([J, 3., 1., 0., 0., GAMMA, GAMMA, *widths, 0., 0., PROBE, PROBE])


def matrix(p, stray=0.):
    j, k1, k2, f1, f2, gl, gr, kl, kr, dl, dr, _, _ = p
    left, right = np.sqrt([gl*kl/2, gr*kr/2])
    left_stray, right_stray = stray if np.ndim(stray) else (stray, 0.)
    return np.array([[f1-.5j*k1, j, left, right_stray], [j, f2-.5j*k2, left_stray, right],
                     [left, left_stray, dl-.5j*kl, 0.], [right_stray, right, 0., dr-.5j*kr]])


def poles(p, stray=0.):
    roots = np.linalg.eigvals(matrix(p, stray))
    return roots[np.argsort(-roots.imag)]  # verified slow/fast separation on this branch


def gap(p, stray=0.):
    first, second = poles(p, stray)[:2]
    return (first-second)**2


def scatter(w, p):
    j, k1, k2, f1, f2, gl, gr, kl, kr, dl, dr, e1, e2 = p
    w = np.asarray(w)
    u = w-f1+.5j*k1 - gl*kl/2/(w-dl+.5j*kl)
    v = w-f2+.5j*k2 - gr*kr/2/(w-dr+.5j*kr)
    det = u*v-j*j
    s = np.empty(w.shape+(2, 2), complex)
    s[..., 0, 0] = 1-1j*e1*v/det
    s[..., 1, 1] = 1-1j*e2*u/det
    s[..., 1, 0] = s[..., 0, 1] = -1j*np.sqrt(e1*e2)*j/det
    return s


def moments(s, rate_scale=1.):
    """Three symmetric tones. rate_scale is the inferred/true rate of each port."""
    inv = np.linalg.inv(1j*(s-IDENTITY))
    diag = TONES[:, None] - PROBE*np.asarray(rate_scale)*inv.diagonal(axis1=-2, axis2=-1)
    lo, mid, hi = np.moveaxis(diag, -2, 0)
    odd = (hi-lo)/2
    even = (hi+lo)/2-mid
    return (odd-even**2/odd)/TONES[-1]


def contrast(s, rate_scale=1.):
    m = moments(s, rate_scale)
    return (m[..., 0]-m[..., 1]).real


def sigma(dwell):
    """Per-quadrature sd, rectangular coherent average for dwell seconds."""
    return np.sqrt(BOLTZMANN*TEMPERATURE/(2*POWER*dwell))
