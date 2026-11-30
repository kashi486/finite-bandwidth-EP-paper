"""Regression checks for the specified physical corrections (NumPy only)."""
import unittest
import numpy as np
import physical_effects as pe

class PhysicalEffectsTests(unittest.TestCase):
    def test_dephasing_mean_and_noise_are_distinct(self):
        out=pe.single_mode(K=0.,f=.2,kappa=1.,phi=.3,thermal=0.,cutoff=12)
        np.testing.assert_allclose(out['alpha'],.2/1.3,atol=1e-9)
        self.assertAlmostEqual(out['n'],.2**2/1.3,places=9)
        self.assertGreater(out['n']-abs(out['alpha'])**2,.007)
    def test_kerr_annihilates_single_excitation_sector(self):
        a=pe.annihilators(3,1);n=[x.conj().T@x for x in a]
        H=sum(x@(x-np.eye(len(x)))/2 for x in n)
        np.testing.assert_allclose(H,0,atol=1e-14)
    def test_thermal_effect_survives_weak_probe_limit(self):
        a=pe.single_mode(K=1.,f=.001,kappa=1.,phi=0.,thermal=.2,cutoff=14)
        b=pe.single_mode(K=1.,f=.0005,kappa=1.,phi=0.,thermal=.2,cutoff=14)
        self.assertLess(abs(a['alpha']/.001-b['alpha']/.0005),1e-5)
        self.assertGreater(abs(a['alpha']/.001-1),.05)
    def test_schur_remainder_bound(self):
        row=pe.counterrotating_check(100,5000)
        self.assertLessEqual(row['max_remainder_norm'],row['remainder_bound']*(1+1e-10))
        self.assertLess(row['max_pole_imaginary_part'],0.)
    def test_colored_phase_white_limit(self):
        t=np.array([.01,.1,1.]);gamma=.2;tau=1e-6
        np.testing.assert_allclose(pe.colored_phase_envelope(t,1.,gamma,tau),np.exp(-1.2*t),rtol=3e-7)

if __name__=='__main__':unittest.main()
