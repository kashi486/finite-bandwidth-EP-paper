"""Conditional calibration and mismatch tests. Run with Python 3 and NumPy.
The nominal circuit and interpolation are imported from quartz.py.
"""
import json
import numpy as np
import quartz as q

W = 2 * np.pi * q.FC
ENDS = [0, 3]
INNER = [1, 2]
FREQ = np.linspace(-8000, 8000, 82)
SIGMA = 1e-4


def plate(z, df, lm=q.LM, c0=q.C0, rm=q.RM):
    f = q.FC + np.asarray(z)[..., None]
    zm = rm - 2j*np.pi*lm*(f-q.FS-df)*(f+q.FS+df)/f
    return zm/(1-2j*np.pi*f*c0*zm)


def nominal(widths):
    g, r = q.settings(widths)
    return np.r_[r, q.H*g, np.zeros(4)]


def matrices(z, p, lm=q.LM, c0=q.C0, xt=q.XT, rm=q.RM):
    ell = (q.FC/(q.FC+np.asarray(z)))[..., None]
    dc = plate(z, p[7:], lm, c0, rm) + 1j*xt*ell + p[:4]
    links = p[4:7]*ell
    bare = np.zeros(dc.shape[:-1]+(2, 2), complex)
    bare[..., 0, 0], bare[..., 1, 1] = dc[..., 1], dc[..., 2]
    bare[..., 0, 1] = bare[..., 1, 0] = -1j*links[..., 1]
    on = bare.copy()
    on[..., 0, 0] += links[..., 0]**2/dc[..., 0]
    on[..., 1, 1] += links[..., 2]**2/dc[..., 3]
    return on, bare


def pole_gap(p, **cal):
    roots = np.array(q.circuit_roots(p[4:7], p[:4], p[7:], **cal))
    assert np.all(roots.imag < 0)
    assert np.max(abs(np.linalg.det(matrices(roots, p, **cal)[0]))) < .01
    return q.gap(roots)


def slope_matching(widths, ohm_matched, cal):
    """Compare the same plates at fixed carrier impedances and fixed rates."""
    shifts = ohm_matched[7:]
    def diagonal(z):
        return (plate(z, shifts, cal['lm'], cal['c0'], cal['rm'])
                + 1j*cal['xt']*q.FC/(q.FC+z))
    slopes = -(diagonal(.25)-diagonal(-.25)).imag/.5
    center_r = diagonal(0).real
    link_slopes = np.sqrt(slopes[:-1]*slopes[1:])

    # Normalize the linearized mesh equations by the local reactance slopes.
    def rates(p):
        bare = 2*(center_r+p[:4])/slopes
        g_left, coupling, g_right = p[4:7]/link_slopes
        induced = 4*np.square([g_left, g_right])/bare[ENDS]
        loaded = bare[INNER]+induced
        return bare, induced, loaded[0]-loaded[1]-4*coupling

    def rematch(end_widths):
        target = np.array([end_widths[0], q.K1, q.K2, end_widths[1]])
        couplings, _ = q.settings(end_widths)
        links = link_slopes*couplings
        trims = cal['xt']-np.r_[links, 0.]-np.r_[0., links]
        assert np.all(trims > 0)
        return np.r_[slopes*target/2-center_r, links, shifts]

    bare, induced, mismatch = rates(ohm_matched)
    matched = rematch(widths)
    np.testing.assert_allclose(rates(matched)[2], 0., atol=1e-9)
    carrier = q.scattering(matrices(0, matched, **cal)[0])
    swapped = q.scattering(matrices(0, rematch(widths[::-1]), **cal)[0])
    np.testing.assert_allclose(carrier, swapped, rtol=0, atol=1e-13)
    return dict(slopes_ohm_per_Hz=slopes.tolist(), fixed_ohm_bare_widths_Hz=bare.tolist(),
                fixed_ohm_induced_widths_Hz=induced.tolist(), fixed_ohm_EP_offset_Hz=mismatch,
                rate_matched_real_gap_Hz2=pole_gap(matched, **cal).real,
                rate_matched_carrier_exchange=float(np.max(abs(carrier-swapped))))


def tone_tests(widths, rng):
    p = nominal(widths)
    x = q.TONES
    ell = q.FC/(q.FC+x)
    on, off = matrices(x, p)
    waves = q.measured(x, widths)
    baseline = q.GAMMA/widths
    nominal_contrast = baseline[0]-baseline[1]
    def contrast(on_wave, off_wave):
        m = q.read_moments(np.stack([on_wave, off_wave], axis=1))
        return (m[0]-m[1]).real
    tracking = []
    for gain in [1.002, np.exp(.002j)]:
        disturbed = waves[:, 0].copy()
        disturbed[:, 0, 0] *= gain
        tracking.append(contrast(disturbed, waves[:, 1])-nominal_contrast)
    p_drift = p.copy()
    drift = []
    for df in [-1, 1]:
        p_drift[7] = df
        shifted = q.scattering(matrices(x, p_drift)[0])
        drift.append([contrast(shifted, waves[:, 1])-nominal_contrast,
                      (pole_gap(p_drift)-q.gap(q.exact_roots(widths))).real])
    returned = on-off
    # Series open-contact capacitance in both ends leaves a finite return.
    dc_end = plate(x, p[7:])[:, ENDS] + p[ENDS] + 1j*q.XT*ell[:, None]
    residual = (ell[:, None]*p[[4, 6]])**2/(dc_end+1j/(W*0.2e-12)*ell[:, None])
    ref = off.copy()
    ref[:, 0, 0] += residual[:, 0]
    ref[:, 1, 1] += residual[:, 1]
    no_open = on.diagonal(axis1=-2, axis2=-1) - (
        plate(x, p[7:])[:, INNER] + p[INNER] + 1j*q.XT*ell[:, None])
    model_only = q.moment(q.coordinate(x), (-1j*no_open/q.H/ell[:, None]**2).T)
    np.testing.assert_allclose(model_only, baseline, atol=1e-9)

    # Use the same four distinct plates in A and B. Retune each carrier
    # reactance and total resistance; retain the nominal mutual reactances.
    df = rng.uniform(-50., 50., 4)
    lm = q.LM*(1+rng.uniform(-.02, .02, 4))
    c0 = q.C0*(1+rng.uniform(-.02, .02, 4))
    rm = q.RM*(1+rng.uniform(-.02, .02, 4))
    center = plate(0, df, lm, c0, rm)
    xt = -center.imag
    hetero = p.copy()
    hetero[:4] += q.RSTAR-center.real
    hetero[7:] = df
    cal = dict(lm=lm, c0=c0, xt=xt, rm=rm)
    hc, ho = matrices(x, hetero, **cal)
    hw = np.stack([q.scattering(hc), q.scattering(ho)], axis=1)
    recovered_z = q.impedance_from_waves(hw)
    y = -1j*(recovered_z[:, 0]-recovered_z[:, 1]).diagonal(axis1=-2,axis2=-1)/q.H/ell[:,None]**2
    # Common normalization h; these local slopes give terminal current ratios.
    u = 1j*(plate(x, df, lm, c0, rm)-center+1j*(ell[:, None]-1)*xt)/q.H
    found = np.array([q.moment(u[:, j], y[:, i]) for i,j in enumerate(ENDS)])
    np.testing.assert_allclose(found, baseline, atol=1e-10)
    zm = rm-2j*np.pi*lm*(q.FC-q.FS-df)*(q.FC+q.FS+df)/q.FC
    e = lm*(1+((q.FS+df)/q.FC)**2)*abs(center/zm)**2
    weight = e[ENDS]/e[INNER]
    nominal_read = q.read_moments(hw)
    np.testing.assert_allclose(hc[1], on[1], atol=1e-10)
    changed_link = p.copy()
    changed_link[5] *= 2
    # Follow the two inner poles of the off-EP control.
    far = q.circuit_roots(changed_link[4:7], p[:4], p[7:])
    errors = []
    for fraction in [-.02, -.01, -.005, .005, .01, .02]:
        for key in ['lm','c0']:
            params = {key: (q.LM if key=='lm' else q.C0)*(1+fraction)}
            model = plate(x, p[7:], **params)
            u_bad = 1j*(model-model[1]+1j*q.XT*(ell[:, None]-1))/q.H
            y_nom = -1j*returned.diagonal(axis1=-2,axis2=-1)/q.H/ell[:,None]**2
            m = q.moment(u_bad[:, 0], y_nom.T)
            errors.append([key,fraction,(m[0]-m[1]).real-nominal_contrast])
    return dict(reflection_tracking_delta_C=tracking, left_drift_delta_C_gap=drift,
                open_return_ohm=[[v.real,v.imag] for v in residual[1]],
                open_delta_C=contrast(waves[:,0],q.scattering(ref))-nominal_contrast,
                distinct_fs_offsets=df.tolist(), distinct_Lm_H=lm.tolist(),
                distinct_C0_F=c0.tolist(), distinct_Rm_ohm=rm.tolist(), distinct_energy_ratios=(weight*found.real).tolist(),
                distinct_nominal_M=nominal_read.real.tolist(),
                distinct_true_gap=pole_gap(hetero,**cal).real,
                slope_matching=slope_matching(widths, hetero, cal),
                distinct_carrier_null_error=float(np.max(abs(q.scattering(hc[1])-q.scattering(on[1])))),
                doubled_J_gap=q.gap(far).real, coordinate_error_delta_C=errors)


def four_check():
    x = np.array([-3600.,-1200.,1200.,3600.])
    z = matrices(x, nominal(q.WIDTHS))[0][:,1,1]
    ell = q.FC/(q.FC+x)
    vals = []
    for frac in [0., .01, .05]:
        d = plate(x, np.zeros(4), c0=q.C0*(1+frac))[:,0]+1j*q.XT*ell
        center = plate(0, np.zeros(4), c0=q.C0*(1+frac))[0]+1j*q.XT
        u = 1j*(d-center)/q.H
        y = u-1j*1.007*z/q.H
        pole = .5j*q.WIDTHS[1]
        for _ in range(12):
            design = np.column_stack([u, np.ones(4), ell**2/(u+pole)])
            a,b,c = np.linalg.solve(design[:3], y[:3])
            delta = np.linalg.solve(np.column_stack([design,-c*ell**2/(u+pole)**2]),
                                    y-design@np.array([a,b,c]))
            pole += delta[3]
        assert np.max(abs(y-design@np.array([a,b,c])))<1e-7
        vals.append([frac,(1-a).real,(-c/(1-a)/pole**2).real])
    return vals


def null_tests():
    p = nominal(q.WIDTHS)
    on = matrices(0, p)[0]
    cases = {'contact_0.05ohm':.05, 'magnetizing_10uH':1/(1/q.PORT+1/(-1j*W*10e-6))-q.PORT,
             'leakage_0.1uH':-1j*W*.1e-6}
    result = {}
    for name, shift in cases.items():
        z = on.copy()
        z[0,0] += shift
        result[name] = float(np.max(abs(q.scattering(z)-q.scattering(on))))
    r = p[3]
    end_shift = 1/(1/r-1j*W*.2e-12)-r
    z = on.copy()
    z[1,1] += p[6]**2*(1/(q.RSTAR+r+end_shift)-1/(q.RSTAR+r))
    result['broad_resistor_0.2pF'] = float(np.max(abs(q.scattering(z)-q.scattering(on))))
    return result


def pack(waves):
    channels = waves[:, [0,1,0],[0,1,1]]
    return np.r_[channels.real.ravel(), channels.imag.ravel()]


def rational_check(widths):
    """Common denominator and three numerators, fitted without component values."""
    z, _ = matrices(FREQ, nominal(widths))
    waves = q.scattering(z)[:, [0, 1, 0], [0, 1, 1]]
    checks = []
    for window in [6000, 8000]:
        train = (abs(FREQ) <= window) & (np.arange(len(FREQ)) % 4 != 0)
        for order in [4, 5]:
            powers = np.polynomial.polynomial.polyvander(FREQ/8000, order)
            basis = powers[train]
            traces = waves[train].T
            size = order + 1
            system = np.zeros((3, len(basis), order+3*size), complex)
            for index, trace in enumerate(traces):
                system[index, :, :order] = -trace[:, None]*basis[:, 1:]
                start = order + index*size
                system[index, :, start:start+size] = basis
            weights = np.ones(len(basis))
            for _ in range(5):
                weighted = system*weights[None, :, None]
                rhs = (traces*weights).ravel()
                fit = np.linalg.lstsq(weighted.reshape(len(rhs), -1), rhs, rcond=None)[0]
                denominator = np.r_[1, fit[:order]]
                weights = 1/abs(basis@denominator)
            poles = 8000*np.polynomial.polynomial.polyroots(denominator)
            gap = q.gap(poles[poles.imag < 0])
            test = powers[~train]
            prediction = test@fit[order:].reshape(3, size).T/(test@denominator)[:, None]
            checks.append(dict(window_Hz=window, order=order, real_gap_Hz2=gap.real,
                               max_holdout_error=float(np.max(abs(prediction-waves[~train])))))
    return checks


def survey(widths, rng, trials=500):
    """Draw independent bounded calibration offsets and refit each noisy sweep."""
    ref = nominal(widths)
    true_gap = q.gap(q.exact_roots(widths)).real
    true_z = matrices(FREQ,ref)[0]
    # Terminal-impedance scale represented by a reciprocal congruence.
    def data(scale, leakage):
        d = np.array([np.sqrt(1+scale),1.])
        s = q.scattering(d[:, None]*true_z*d)
        s[:,0,1] += 1j*leakage
        s[:,1,0] += 1j*leakage
        return pack(s)

    def fit(target, c0, lm, xt, initial):
        cal = dict(c0=c0,lm=lm,xt=xt)
        def response(p):
            return pack(q.scattering(matrices(FREQ,p,**cal)[0]))
        p = initial.copy()
        # Central differences in ohms and Hz. Refresh the Jacobian at each step.
        steps = np.r_[np.full(7,.002), np.full(4,.1)]
        scales = np.r_[.1*ref[:7], np.full(4,150.)]
        damping = 1e-5
        for _ in range(65):
            jac = np.column_stack([(response(p+d)-response(p-d))/(2*h)
                                   for d,h in zip(np.diag(steps),steps)])
            resid = target-response(p)
            scaled = jac*scales
            hessian = scaled.T@scaled
            gradient = scaled.T@resid
            for _ in range(12):
                delta = scales*np.linalg.solve(hessian+damping*np.eye(11),gradient)
                if np.max(abs(delta)) < .0002:
                    break
                trial = p+delta
                if min(trial[:7])>0 and np.linalg.norm(target-response(trial)) < np.linalg.norm(resid):
                    p = trial
                    damping = max(damping/3,1e-12)
                    break
                damping *= 10
            else:
                return None
            if np.max(abs(delta)) < .0002:
                break
        else:
            return None
        return pole_gap(p,**cal).real, np.sqrt(np.mean(resid**2)), jac
    start = ref.copy()
    start[:7] *= np.array([1.10,.90,1.10,.90,.90,1.10,.90])
    start[7:] += [-150.,150.,-150.,150.]
    checks = []
    for sc,cap in [(0.,0.),(.002,0.),(.01,0.),(0.,.01),(0.,.05)]:
        v = fit(data(sc,0.), q.C0*(1+cap),q.LM,q.XT,start)
        checks.append([sc,cap,v[0]-true_gap,v[1]])
        if sc == cap == 0:
            jac = v[2]
            ds = (data(.0001,0.)-data(-.0001,0.))/.0002
            orth = ds-jac@np.linalg.lstsq(jac,ds,rcond=None)[0]
            scale_resolvable = float(np.linalg.norm(orth)/np.linalg.norm(ds))
    gaps = []
    for _ in range(trials):
        sc,leak,cap,ind,trim = rng.uniform(-1.,1.,5)*[.002,.0001,.01,.01,.001]
        obs = data(sc,leak)+rng.normal(0.,SIGMA,len(ds))
        run = fit(obs,q.C0*(1+cap),q.LM*(1+ind),q.XT*(1+trim),start)
        if run is not None:
            gaps.append(run[0])
    assert len(gaps) >= .98*trials
    return dict(trials=trials,converged=len(gaps),mean_bias=np.mean(gaps)-true_gap,
                sd=np.std(gaps,ddof=1),quantiles=np.quantile(gaps,[.025,.975]).tolist(),
                deterministic_bias_rms=checks,scale_orthogonal_fraction=scale_resolvable)


if __name__ == '__main__':
    results = {'four_tone_scale_M':four_check(),'carrier_null':null_tests()}
    rng = np.random.default_rng(2506)
    for state,widths in [('A',q.WIDTHS),('B',q.WIDTHS[::-1])]:
        results[state] = tone_tests(widths,np.random.default_rng(241))
        results[state]['rational_sweep'] = rational_check(widths)
        results[state]['survey'] = survey(widths,rng)
    (q.HERE/'calibration.json').write_text(json.dumps(results,indent=2)+'\n')
