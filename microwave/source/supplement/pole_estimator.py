"""Variable projection with a regular basis for both pairs and an affine background."""
import numpy as np


def basis(w, p):
    columns = [np.ones_like(w), w]
    for center, squared_gap in p.reshape(2, 2):
        offset = w - center
        denominator = offset**2 - squared_gap / 4
        columns.extend((1 / denominator, offset / denominator))
    a = np.column_stack(columns)
    # Independent measurements of the direct path at the two band edges.
    edge_rows = np.zeros((2, a.shape[1]), complex)
    edge_rows[:, :2] = [[1,w[0]], [1,w[-1]]]
    return np.vstack((a, edge_rows))


def project(w, y, p):
    a = basis(w, p)
    q, r = np.linalg.qr(a)
    c = np.linalg.solve(r, q.conj().T @ y)
    return a @ c - y, q, c


def fit(w, y):
    # The two initial pairs correspond to (-1.3i, -1.3i) and (-4.5i, -12i).
    p = np.array([-1.3j, 0, -8.25j, -7.5**2], complex)
    for _ in range(80):
        residual, q, coeff = project(w, y, p)
        cost = np.linalg.norm(residual)
        jac = []
        for j, (center, squared_gap) in enumerate(p.reshape(2, 2)):
            x = (w - center)[:, None]
            denominator = x*x - squared_gap/4
            a, b = coeff[2+2*j:4+2*j]
            numerator = a + x*b
            for derivative in (2*x*numerator/denominator**2 - b/denominator,
                               numerator/(4*denominator**2)):
                # Project out the linear coefficients in the joint GN step.
                derivative = np.vstack((derivative, np.zeros((2,y.shape[1]))))
                jac.append((derivative - q @ (q.conj().T @ derivative)).ravel())
        step = np.linalg.lstsq(np.column_stack(jac), -residual.ravel(), rcond=None)[0]
        if np.max(abs(step) / np.maximum(1., abs(p))) < 1e-5:
            return p, cost / np.sqrt(2*y.size), True
        for count in range(18):
            trial = p + step * .5**count
            new_cost = np.linalg.norm(project(w, y, trial)[0])
            if new_cost < cost:
                break
        else:
            return p, cost / np.sqrt(2*y.size), False
        p = trial
        if cost - new_cost < 1e-10 * cost:
            return p, new_cost / np.sqrt(2*y.size), True
    return p, np.linalg.norm(project(w, y, p)[0]) / np.sqrt(2*y.size), False
