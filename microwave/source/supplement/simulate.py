"""Rebuild deterministic spectra, error budgets, and paired synthetic VNA trials."""
import csv
import json
from pathlib import Path

import numpy as np

from circuit import (GAMMA, J, NAMES, PLANCK, POWER, PROBE, TONES, WIDTHS,
                     contrast, design, gap, matrix, moments, poles, scatter, sigma)

OUT = Path(__file__).resolve().parent
TARGET = 2*GAMMA*np.ptp(1/WIDTHS)
LEADING = 4*J*(1.+GAMMA)*TARGET
N = 12000


def csv_file(name, rows):
    with (OUT/name).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def interval(func, budget):
    """Smallest signed first crossing starting at the ideal point."""
    baseline = func(0.)
    def distance(x):
        return max(abs(func(x)-baseline), abs(func(-x)-baseline))
    high = 1e-8
    while distance(high) < budget:
        high *= 1.10
        if high > 20:
            raise ValueError('No crossing in search interval')
    low = high/1.10
    for _ in range(45):
        mid = (high+low)/2
        if distance(mid) < budget:
            low = mid
        else:
            high = mid
    return high


def parameter_offset(p, index, x):
    shifted = p.copy()
    shifted[index] += x
    return shifted


def thresholds():
    rows = []
    for u in [1, 0, -1]:
        p = design(u)
        s = scatter(TONES, p)
        def reference(x, phase):
            gain = np.array([np.exp(1j*x) if phase else 1+x, 1.])
            return contrast(gain[:, None]*s*gain)
        tests = {
            'probe1_fraction': lambda x: contrast(s, [1+x, 1]),
            'left_one_pass_amplitude': lambda x: reference(x, False),
            'left_one_pass_phase_rad': lambda x: reference(x, True),
            'upper_tone_inner1_drift_MHz': lambda x: contrast(np.concatenate(
                (s[:2], scatter(TONES[2:], parameter_offset(p, 3, x))))),
        }
        for side in (0, 1):
            def port_error(x, phase, receiver_only, side=side):
                gain = np.ones(2, complex)
                gain[side] = np.exp(1j*x) if phase else 1+x
                observed = gain[:, None]*s
                return contrast(observed if receiver_only else observed*gain)
            for phase in (False, True):
                kind = 'phase_rad' if phase else 'amplitude'
                tests[f'receiver{side+1}_{kind}'] = lambda x, ph=phase, fn=port_error: fn(x,ph,True)
                if side == 1:
                    tests[f'right_one_pass_{kind}'] = lambda x, ph=phase, fn=port_error: fn(x,ph,False)
        tests['probe2_fraction'] = lambda x: contrast(s, [1, 1+x])
        tests['upper_tone_inner2_drift_MHz'] = lambda x: contrast(np.concatenate(
            (s[:2], scatter(TONES[2:], parameter_offset(p, 4, x)))))
        # Reciprocal additive electronic feedthrough with either quadrature.
        for phase in [0, np.pi/2]:
            leak = np.array([[0, 1], [1, 0]])*np.exp(1j*phase)
            tests['cross_leak_'+('I' if phase == 0 else 'Q')] = lambda x, l=leak: contrast(s+x*l)
        for name, fun in tests.items():
            rows.append(dict(exchange=u, error=name, allowance=.1*TARGET,
                             limit=interval(fun, .1*TARGET)))
        for idx in [0, 1, 2, 3, 4, 5, 6, 9, 10]:
            fun = lambda x, k=idx: gap(parameter_offset(p, k, x))
            rows.append(dict(exchange=u, error=NAMES[idx]+'_MHz', allowance=.1*LEADING,
                             limit=interval(fun, .1*LEADING)))
        rows.append(dict(exchange=u, error='stray_cL_a2_MHz', allowance=.1*LEADING,
                         limit=interval(lambda x: gap(p, x), .1*LEADING)))
        rows.append(dict(exchange=u, error='stray_cR_a1_MHz', allowance=.1*LEADING,
                         limit=interval(lambda x: gap(p, (0.,x)), .1*LEADING)))
    csv_file('tolerances.csv', rows)


def spectra():
    w = np.linspace(-6., 6., 4801)
    a, b = (scatter(w, design(u)) for u in (1, -1))
    delta = a-b
    cols = [w]
    header = ['offset_MHz']
    for name, s in [('A', a), ('B', b)]:
        for label, i, j in [('11',0,0), ('21',1,0), ('22',1,1)]:
            cols.extend([s[:,i,j].real, s[:,i,j].imag])
            header.extend([f'{name}_S{label}_{quad}' for quad in ('I','Q')])
    np.savetxt(OUT/'spectra.csv', np.column_stack(cols), delimiter=',', fmt='%.10g',
               header=','.join(header), comments='')
    rows = []
    for u in np.linspace(-1., 1., 161):
        p = design(u)
        z = poles(p)
        np.testing.assert_array_less(z[2].imag + 1., z[1].imag)
        g = gap(p)
        row = dict(exchange=u, kappaL_MHz=p[7], kappaR_MHz=p[8],
                   gap_real_MHz2=g.real, gap_imag_MHz2=g.imag,
                   leading_MHz2=-LEADING*u)
        for i, root in enumerate(z):
            row[f'p{i+1}_real_MHz'] = root.real
            row[f'p{i+1}_imag_MHz'] = root.imag
        rows.append(row)
    csv_file('poles.csv', rows)
    values = {}
    for i, j in [(0,0), (1,0), (1,1)]:
        k = np.argmax(abs(delta[:,i,j]))
        values[f'S{i+1}{j+1}'] = [abs(delta[k,i,j]), abs(w[k])]
    p = design(1)
    chi = (scatter([0.], p)[0]-np.eye(2))/(-1j*PROBE)
    occupancy = PROBE*abs(chi)**2*POWER/(PLANCK*6e9*2*np.pi*1e6)
    halfwidths = p[1:3,None]/2 + np.array([0.,GAMMA])  # on-resonance, off/on
    sensitivity = np.linalg.norm(halfwidths**2/PROBE)
    rate_floor = np.sqrt(2)*.001*GAMMA
    target = .0005
    calibration = dict(isolated_reflections_off_on=(1-PROBE/halfwidths).tolist(),
                       differential_loss_sd_MHz_at_1s=sensitivity*sigma(1.),
                       receiver_only_dwell_s=(sensitivity*sigma(1.)/target)**2,
                       independent_probe_floor_MHz=rate_floor,
                       dwell_with_probe_uncertainty_s=(sensitivity*sigma(1.))**2/(target**2-rate_floor**2))
    reflections = 1-PROBE/halfwidths
    gain_derivative = 2*PROBE*np.diff(reflections/(1-reflections)**2,axis=1).ravel()
    gain_floor = np.linalg.norm(gain_derivative)*1e-4
    variance_left = target**2 - rate_floor**2 - gain_floor**2
    dwell = (sensitivity*sigma(1.))**2/variance_left
    calibration.update(
        reference_gain_derivative_MHz=gain_derivative.tolist(),
        gain_floor_MHz=gain_floor,
        isolated_photons_off_on=(POWER*PROBE/(PLANCK*6e9*2*np.pi*1e6*halfwidths**2)).tolist(),
        dwell_with_gain_and_probe_s=dwell,
        dwell_with_gain_and_probe_at_5p6_dB_lower_power_s=dwell*10**.56,
        fractional_probe_ceiling_at_two_sigma=np.sqrt((target/2)**2-gain_floor**2)/(np.sqrt(2)*GAMMA))
    return dict(calibration=calibration, port_peaks_amplitude_and_offset_MHz=values, inner_photons_on_resonance=occupancy.tolist(),
                center_S11=scatter([0.],p)[0,0,0].real, moment_contrast=TARGET, leading_MHz2=LEADING)


def paired(rng, u1, u2, dwell, physical_step=0.):
    shared = rng.normal(0., .001, (N,1,2))
    results = []
    for index, u in enumerate([u1,u2]):
        p = design(u)
        if index:
            # Actual actuator-induced change in left port loading also changes k1.
            p[11] *= 1+physical_step
            p[1] += PROBE*physical_step
        s = scatter(TONES, p)
        scale = 1+shared+rng.normal(0., .0004, (N,1,2))
        gain = ((1+rng.normal(0., 1e-4, (N,2))) *
                np.exp(1j*rng.normal(0., .0002, (N,2))))
        observed = gain[:,None,:,None]*s*gain[:,None,None,:]
        noise = rng.normal(size=(2,*observed.shape))
        observed += sigma(dwell)*(noise[0]+1j*noise[1])
        results.append(contrast(observed, scale))
    return results


def decisions():
    rng = np.random.default_rng(321670)
    rows = []
    for dwell in [.003, .01, .03, .1, .3, 1.]:
        a, b = paired(rng,0,0,dwell)
        # Two-sided per-record null for signs, one-sided prespecified paired direction.
        c = np.quantile(np.abs(np.r_[a,b]), .975)
        d = np.quantile(a-b, .95)
        for label, fraction, step in [('repeat',0,0),('quarter',.25,0),('full',1,0),
                                       ('load_step',0,-.01)]:
            a,b = paired(rng,fraction,-fraction,dwell,step)
            rows.append(dict(dwell_s=dwell, sigma=sigma(dwell), case=label, n=N,
                             abs_cut=c, paired_cut=d, relative_count=int(sum(a-b>d)),
                             opposite_count=int(sum((a>c)&(b < -c))),
                             mean_A=np.mean(a), mean_B=np.mean(b)))
    # Additional load-step controls use the same trained thresholds and new records.
    for step in (-.001, -.003):
        ref = next(r for r in rows if r['case']=='load_step' and r['dwell_s']==.3)
        a, b = paired(rng, 0, 0, .3, step)
        rows.append(dict(ref, case=f'load_step_{abs(step):g}',
                         relative_count=int(sum(a-b>ref['paired_cut'])),
                         opposite_count=int(sum((a>ref['abs_cut']) & (b < -ref['abs_cut']))),
                         mean_A=np.mean(a), mean_B=np.mean(b)))
    csv_file('detection.csv', rows)


def checks():
    for u in [1,0,-1]:
        p = design(u)
        h = matrix(p)
        w = np.linspace(-7,7,29)
        direct = np.eye(2)-1j*PROBE*np.linalg.inv(w[:,None,None]*np.eye(4)-h)[:,:2,:2]
        np.testing.assert_allclose(scatter(w,p), direct, atol=1e-14)
        np.testing.assert_equal(np.all(np.linalg.svd(direct,compute_uv=False) <= 1+1e-12), True)
        np.testing.assert_allclose(moments(scatter(TONES,p)), 2*GAMMA/p[7:9], atol=1e-14)
        np.testing.assert_allclose(gap(p).imag, 0, atol=1e-12)
    np.testing.assert_allclose(scatter([0],design(1)),scatter([0],design(-1)),atol=1e-14)
    np.testing.assert_allclose(gap(design(0)),0,atol=1e-12)
    assert gap(design(1)).real < 0 < gap(design(-1)).real


if __name__ == '__main__':
    checks()
    summary = spectra()
    thresholds()
    decisions()
    (OUT/'design.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
