"""Supplementary synthetic controls. Run from any directory with Python 3 and NumPy."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import round9 as sim
from paired_check import sample as three_tone_sample
from verify import model


def fields_with_auxiliary_error(freq, widths, rates, phases, loss_error, detuning):
    """Change the left residue and resonance only. Keep the outer linewidth fixed."""
    h = model(*widths)
    h[0, 2] = h[2, 0] = np.sqrt(widths[0] * (1 + loss_error)) / 2
    h[2, 2] += detuning
    full = np.zeros((len(rates), 8, 8), complex)
    for offset in (0, 4):
        full[:, offset:offset + 4, offset:offset + 4] = h
        for port in range(2):
            full[:, offset + port, offset + port] -= 0.5j * (rates[:, port] - 1)
    for ring in range(4):
        link = sim.BETA * np.exp(1j * phases[:, ring])
        full[:, ring, ring + 4] = link
        full[:, ring + 4, ring] = link.conj()
    response = np.linalg.inv(freq[:, None, None] * np.eye(8) - full[:, None])
    weight = np.sqrt(rates)
    return np.eye(2) - 1j * weight[:, None, :, None] * response[:, :, :2, :2] * weight[:, None, None, :]


def paired_scores(grid, drift, fraction, n, seed, *, width=.01, loading_step=0.,
                  gain_step=0., phase_step=0., loss_step=0., detuning_step=0.):
    """Use round9 random draws. Steps occur only in the second acquisition."""
    rng = np.random.default_rng(seed)
    freq = np.r_[grid, sim.HOLD]
    widths = 1 / (.025 + np.array([1, -1]) * fraction / 120)
    sd = sim.SIGMA * np.sqrt(np.r_[np.full(len(grid), len(grid)/3), 2, 2])
    batches = []
    for start in range(0, n, sim.BATCH):
        size = min(sim.BATCH, n - start)
        phases = rng.uniform(0, 2*np.pi, (size, 4))
        fixed = rng.uniform(-width, width, (size, 2))
        acquisitions = []
        for step in (0, 1):
            rates = 1 + fixed + rng.uniform(-.002, .002, (size, 2))
            rates += step * loading_step * np.array([-.5, .5])
            theta = rng.uniform(0, 2*np.pi, (size, 1, 2))
            gain = np.exp(drift * np.exp(1j*theta) * freq[None, :, None]/16)
            gain[:, :, 0] *= (1 + step * gain_step) * np.exp(1j * step * phase_step)
            shape = (size, len(freq), 2, 2)
            noise = sd[:, None, None] * (rng.normal(size=shape) + 1j*rng.normal(size=shape))
            orderings = []
            for pair in (widths, widths[::-1]):
                if step and (loss_step or detuning_step):
                    field = fields_with_auxiliary_error(freq, pair, rates, phases, loss_step, detuning_step)
                else:
                    field = sim.response(freq, pair, rates, phases)
                data = field * gain[:, :, :, None] * gain[:, :, None, :] + noise
                contrast, pred = sim.fit(grid, data[:, :len(grid)])
                residual = np.sqrt(np.mean(abs(pred - data[:, len(grid):])**2, axis=(1, 2, 3)))
                orderings.append((contrast, residual))
            acquisitions.append(orderings)
        scores = []
        for i, j in ((0, 1), (0, 0), (1, 1)):
            p, r = acquisitions[0][i]
            q, s = acquisitions[1][j]
            t, d = np.minimum(-p, q), (q - p)/2
            if i == j:
                t, d = np.maximum(t, np.minimum(p, -q)), abs(d)
            scores.append([t, d, np.maximum(r, s)])
        batches.append(scores)
    return np.concatenate(batches, axis=-1)


def main():
    sim.checks()
    rng = np.random.default_rng(19)
    rates = rng.uniform(.99, 1.01, (3, 2))
    phases = rng.uniform(0, 2*np.pi, (3, 4))
    freq = np.r_[sim.GRIDS[0], sim.HOLD]
    np.testing.assert_allclose(fields_with_auxiliary_error(freq, (30, 60), rates, phases, 0, 0),
                               sim.response(freq, (30, 60), rates, phases), atol=1e-12)
    with (HERE / 'paired_check.csv').open() as stream:
        reference = next(csv.DictReader(stream))
    tcut, dcut, gate = (float(reference[key]) for key in ('t_cut', 'd_cut', 'gate'))
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['case', 'parameter', 'tones', 'f', 'hypothesis', 'n', 'D_cut',
                     'residual_cut', 'D_count', 'T_count'])
    n = sim.N
    for case, values in [('baseline', [0]), ('loading_step', [.002, .004, .0067]),
                         ('width', [.02]), ('gain_step', [1e-4, 3e-4]),
                         ('phase_step', [.0005]), ('loss_step', [.01]),
                         ('detuning_step', [.077])]:
        for value in values:
            args = {} if case == 'baseline' else {case: value}
            data = paired_scores(sim.GRIDS[0], 3e-4, 0, n, 980190, **args)
            t, d, r = data[1]
            passed = r <= gate
            counts = [sum((d > dcut) & passed), sum((t > tcut) & passed)]
            if case == 'baseline':
                assert counts == [round(n*float(reference[key])) for key in ('D_fixed1', 'T_fixed1')]
            writer.writerow([case, value, 3, 0, 'fixed', n, dcut, gate, *counts])
    thresholds = json.loads((HERE.parent / 'thresholds9.json').read_text())
    for level, drift in enumerate(sim.DRIFTS):
        grid = sim.GRIDS[1]
        seed = 981000 + 100*level
        controls = [paired_scores(grid, drift, f, 4096, seed+i)[1:]
                    for i, f in enumerate((0, .5, 1))]
        dcut = max(np.quantile(c[:, 1], .975, axis=-1).max() for c in controls)
        entry = next(e for e in thresholds if e['tones'] == 4 and e['a'] == drift)
        t, d, r = paired_scores(grid, drift, 1, n, seed+90)[0]
        passed = r <= entry['gate']
        writer.writerow(['four_point', drift, 4, 1, 'swap', n, dcut, entry['gate'],
                         sum((d > dcut) & passed), sum((t > entry['score']) & passed)])
    t, d, r = three_tone_sample(1, n, 980190, .0003, .01, .002, .0001)[0]
    entry = next(e for e in thresholds if e['tones'] == 3 and e['a'] == .0003)
    dcut = float(reference['d_cut'])
    passed = r <= entry['old_gate']
    writer.writerow(['ideal_gate', .0003, 3, 1, 'swap', n, dcut, entry['old_gate'],
                     sum((d > dcut) & passed), sum((t > tcut) & passed)])


if __name__ == '__main__':
    main()
