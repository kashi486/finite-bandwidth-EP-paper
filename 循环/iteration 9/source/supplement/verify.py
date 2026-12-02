"""Run with Python 3 and NumPy. Frequencies and energy decay rates use J=1."""
import json
import numpy as np


def model(left, right):
    coupling = np.diag(np.sqrt([left, right]) / 2)
    system = np.array([[-3j, 1], [1, -1j]])
    return np.block([[system, coupling],
                     [coupling, -0.5j * np.diag([left, right])]])


def evaluate(left, right, grid):
    matrix = model(left, right)
    poles = sorted(np.linalg.eigvals(matrix), key=lambda z: abs(z + 2.5j))[:2]
    delta = (poles[0] - poles[1])**2
    rates = np.array([left, right])
    t = []
    for x in grid:
        response = np.linalg.inv(x*np.eye(4) - matrix)[:2, :2]
        sigma = np.diag((rates/4) / (x + 0.5j*rates))
        reduced = np.linalg.inv(x*np.eye(2) - matrix[:2, :2] - sigma)
        np.testing.assert_allclose(response, reduced, rtol=1e-11, atol=1e-12)
        t.append(1 - 1j*response[0, 0])  # external port rate = J
    return dict(r=[left, right], slow_poles=[[z.real,z.imag] for z in poles],
                squared_gap=[delta.real,delta.imag], leading=-10*(1/left-1/right)), np.array(t)


if __name__ == '__main__':
    grid = np.linspace(-5, 5, 1001)
    rows, fields = [], []
    for pair in [(30, 30), (30, 60), (60, 30), (300, 600), (3000, 6000)]:
        row, field = evaluate(*pair, grid)
        rows.append(row)
        fields.append(field)
    diff = np.abs(fields[1] - fields[2])
    assert abs(rows[0]['squared_gap'][0]) < 1e-11
    assert rows[1]['squared_gap'][0] < 0 < rows[2]['squared_gap'][0]
    assert np.max(np.abs(np.array(fields)[:,500]-fields[0][500])) < 1e-12
    print(json.dumps(dict(cases=rows, t11_at_zero=fields[0][500].real,
                          max_swap_field_difference_on_grid=float(max(diff)),
                          abs_frequency_at_grid_max=abs(grid[np.argmax(diff)])),indent=2))
