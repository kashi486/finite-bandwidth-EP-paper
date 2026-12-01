"""Minimum array sizes for two specified weak-probe error allocations."""
import itertools
import json
import math
from pathlib import Path

import numpy as np

from circuit import design, gap, sigma
from measurement_limits import GAP_BUDGET, GRID, IDENTITY, driven, read_poles
from simulate import csv_file

BASE_DBM = -125
CAL_BUDGET_HZ = 600.


def worst_gap_bias(dbm, self_kerr_hz):
    """Use both endpoints and both static inner detunings of the Kerr sweep."""
    errors = []
    refs = np.broadcast_to(IDENTITY, (2, 2, 2))
    for u, detuning in itertools.product((1, -1), (0., .0006)):
        p = design(u)
        p[3] = detuning
        fields, _ = driven(GRID, p, dbm, self_kerr_hz)
        eta, _, _, _ = read_poles(fields, refs, sigma(.3))
        errors.append(abs(eta - gap(p)))
    return max(errors)


def main():
    # The mean-field equations at fixed K*P have identical pulls and scattering.
    # Bracket the first crossing from the linear branch at the reference power.
    lo = 0.
    for hi in np.arange(10., 201., 10.):
        if worst_gap_bias(BASE_DBM, hi) >= GAP_BUDGET:
            break
        lo = hi
    else:
        raise RuntimeError('Gap limit outside search interval')
    for _ in range(24):
        mid = (lo + hi)/2
        if worst_gap_bias(BASE_DBM, mid) < GAP_BUDGET:
            lo = mid
        else:
            hi = mid
    with Path(__file__).with_name('design.json').open() as handle:
        n_off, n_on = json.load(handle)['calibration']['isolated_photons_off_on'][1]
    rows = []
    for dbm, participation in itertools.product((-155,-145,-135,-125,-117), (.033,.050)):
        power_ratio = 10**((dbm - BASE_DBM)/10)
        gap_limit = lo / power_ratio
        # Assign the entire isolated OFF/ON differential self-pull to detuning.
        cal_limit = CAL_BUDGET_HZ / ((n_off-n_on)*power_ratio)
        single = 29e6 * participation**3
        n_gap = math.floor(math.sqrt(single/gap_limit)) + 1
        n_cal = math.floor(math.sqrt(single/cal_limit)) + 1
        n_joint = max(n_gap, n_cal)
        gap_at_min = worst_gap_bias(dbm, single/n_gap**2)
        assert gap_at_min < GAP_BUDGET
        if n_gap > 1:
            assert worst_gap_bias(dbm, single/(n_gap-1)**2) >= GAP_BUDGET
        rows.append(dict(power_dBm=dbm, participation=participation, single_K_Hz=single,
                         gap_limit_K_Hz=gap_limit, calibration_limit_K_Hz=cal_limit,
                         N_gap=n_gap, N_cal=n_cal, N_joint=n_joint,
                         gap_bias_at_N_gap_MHz2=gap_at_min,
                         gap_bias_at_N_joint_MHz2=worst_gap_bias(dbm, single/n_joint**2),
                         cal_pull_at_N_joint_Hz=single/n_joint**2*(n_off-n_on)*power_ratio))
    csv_file('array_limits.csv', rows)


if __name__ == '__main__':
    main()
