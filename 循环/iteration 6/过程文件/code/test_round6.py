"""Independent analytic and cross-method checks for finite-time output QFI."""
import importlib.util
import unittest
import numpy as np

class OutputStateChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        assert importlib.util.find_spec('output_qfi') is not None, 'Round-six output-state solver is not yet implemented'
        import output_qfi
        cls.q=output_qfi

    def test_exponential_against_hermitian_spectral_formula(self):
        rng=np.random.default_rng(6);A=rng.normal(size=(7,7))+1j*rng.normal(size=(7,7));H=(A+A.conj().T)/2
        e,U=np.linalg.eigh(H)
        np.testing.assert_allclose(self.q.expm(-2j*H),(U*np.exp(-2j*e))@U.conj().T,atol=1e-12)

    def test_field_only_QFI_of_decaying_single_photon(self):
        k=.7;T=.9;a=np.array([[0,1],[0,0]],complex);n=a.conj().T@a;rho=np.diag([0.,1.])
        ans=self.q.environment_qfi(np.zeros((2,2)),n,[np.sqrt(2*k)*a],rho,T,steps=[.04,.02,.01])
        rate=2*k;P=1-np.exp(-rate*T)
        m1=(1-np.exp(-rate*T)*(1+rate*T))/rate
        m2=2*(1-np.exp(-rate*T)*(1+rate*T+(rate*T)**2/2))/rate**2
        expected=4*(m2-m1*m1/P)
        self.assertAlmostEqual(ans['field_QFI'],expected,places=6)
        self.assertGreater(ans['system_plus_field_QFI'],ans['field_QFI'])

    def test_explicit_field_state_matches_transfer_QFI_without_hidden_phase_bath(self):
        a=np.array([[0,1],[0,0]],complex);n=a.conj().T@a
        # This independent one-mode collision benchmark has an analytic field density matrix.
        rho,drho=self.q.single_photon_output(.7,.9,16,.0001)
        F=self.q.sld_qfi(rho,drho)['QFI']
        times=(np.arange(16)+.5)*.9/16;weights=np.diag(rho)[1:].real
        expected=4*(np.sum(weights*times**2)-np.sum(weights*times)**2/np.sum(weights))
        self.assertAlmostEqual(F,expected,places=11)
        p=np.linalg.eigvalsh(rho)
        self.assertGreaterEqual(p.min(),-1e-12)
        self.assertAlmostEqual(np.trace(rho).real,1.,places=12)

    def test_partial_trace_and_detector_loss_on_single_photon(self):
        N=8;k=.7;T=.9;rho,derivative=self.q.single_photon_output(k,T,N,.001)
        keep=(0,2,4,6);r=self.q.retain_modes(rho,N,1,keep);dr=self.q.retain_modes(derivative,N,1,keep)
        F=self.q.sld_qfi(r,dr)['QFI']
        lossy=self.q.loss_channel(r,len(keep),1,.4);d_lossy=self.q.loss_channel(dr,len(keep),1,.4)
        self.assertAlmostEqual(self.q.sld_qfi(lossy,d_lossy)['QFI'],.4*F,places=10)
        self.assertAlmostEqual(np.trace(lossy).real,1.,places=12)
        self.assertLessEqual(F,self.q.sld_qfi(rho,derivative)['QFI'])

    def test_collision_output_converges_to_transfer_formula_without_hidden_channels(self):
        H,E,jumps,rho0,_=self.q.model(cutoff=2,r=10)
        exact=self.q.environment_qfi(H,E,jumps,rho0,.3)['field_QFI']
        coarse=self.q.radiative_qfi(N=4,cutoff=2)['QFI']
        fine=self.q.radiative_qfi(N=8,cutoff=2)['QFI']
        self.assertLess(abs(fine-exact),abs(coarse-exact))
        self.assertLess(abs(fine/exact-1),.005)

    def test_interleaved_spectra_resolve_local_bandwidth_direction(self):
        import drift_validation as dv
        row,J,K,W=dv.experiment(photons=1e5,N=12)
        self.assertEqual(np.linalg.matrix_rank(J),3)
        np.testing.assert_allclose(W@J,np.eye(3),atol=1e-10)
        # The zero-frequency self-energy is exactly independent of bandwidth.
        p=np.array([.01,-1.,1.]);J0=dv.design(p,[0.])
        self.assertLess(np.linalg.norm(J0[:,0]),1e-10)
        row5,J5,K5,W5=dv.experiment(photons=1e5,N=12,fit_gain_phase=True,sigma_gain=.005,sigma_phase=.01)
        self.assertEqual(np.linalg.matrix_rank(J5),5)
        np.testing.assert_allclose(W5@J5,np.eye(5),atol=1e-9)
        row6,J6,K6,W6=dv.experiment(photons=1e5,N=12,fit_gain_phase=True,fit_reservoir_scale=True)
        self.assertEqual(np.linalg.matrix_rank(J6),6)
        self.assertGreater(row6['epsilon_std'],row['epsilon_std'])
        np.testing.assert_allclose(W6@J6,np.eye(6),atol=1e-8)



    def test_colored_noise_solver_reduces_to_no_phase_density_matrix(self):
        args=dict(N=2,cutoff=2,T=.1,K=(1.,1.))
        direct=self.q.radiative_qfi(**args)
        colored=self.q.colored_port_qfi(**args,phase=(0.,0.),tau=.1,samples=8)
        self.assertAlmostEqual(colored['QFI'],direct['single_port']['QFI'],places=9)
        self.assertAlmostEqual(colored['detected']['QFI'],direct['detected_single_port']['QFI'],places=9)

    def test_drift_block_covariance_against_numerical_integration(self):
        assert importlib.util.find_spec('drift_validation') is not None,'Drift solver is not yet implemented'
        import drift_validation as dv
        T=2.;tau=.7;K=dv.ou_block_covariance(3,T,tau)
        x=(np.arange(2000)+.5)*T/2000
        for lag in [0,1,2]:
            numerical=np.exp(-abs(x[:,None]-(x[None,:]+lag*T))/tau).mean()
            self.assertAlmostEqual(K[0,lag],numerical,places=6)
        self.assertGreater(np.linalg.eigvalsh(K).min(),0.)

if __name__=='__main__':unittest.main(verbosity=2)
