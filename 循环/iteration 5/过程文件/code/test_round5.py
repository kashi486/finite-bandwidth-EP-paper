"""Independent numerical checks of the round-5 response and calibration claims."""
import importlib.util
import unittest
import numpy as np
from fbep import Model, common_aux, sx


class Round5Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        spec = importlib.util.find_spec('calibration_bounds')
        assert spec is not None, 'Round-5 bound/calibration implementation is not yet present'
        import calibration_bounds
        cls.cb = calibration_bounds

    def test_singular_loss_EP_resolvent_and_QFI(self):
        m = Model(sx-1j*np.diag([1,0]), [[1/np.sqrt(2)],[0]], [1])
        M = 1+np.sqrt(2)
        constants = self.cb.response_constants(m, M)
        self.assertAlmostEqual(np.linalg.det(m.A0+1j*np.eye(2)).real, 0, places=12)
        self.assertAlmostEqual(np.linalg.eigvalsh(np.diag([1,0])+m.S)[0], 0)
        for r in [30.,100.,300.]:
            for w in np.r_[np.linspace(-20,20,121), [-1e6,1e6]]:
                X0 = np.linalg.inv(w*np.eye(2)-m.A0)
                X = np.linalg.inv(w*np.eye(2)-m.B-m.Sigma(w,r))
                self.assertLessEqual(np.linalg.norm(X0,2), M+1e-12)
                self.assertLessEqual(np.linalg.norm(X-X0,2), constants['C']/r)
                self.assertLessEqual(np.linalg.norm(X,2), constants['K'])
                F, Fp = self.cb.qfi(m,r,w)
                Fi, Fpi = self.cb.qfi(m,np.inf,w)
                E = np.diag([.5,-.5])
                L = np.diag([np.sqrt(2),0,np.sqrt(r)])
                G = np.linalg.inv(w*np.eye(3)-m.full(r))
                P = np.zeros((3,3),complex); P[:2,:2]=E
                dS = -1j*L.T@G@P@G@L
                self.assertAlmostEqual(F,4*np.vdot(dS[:,0],dS[:,0]).real,places=11)
                self.assertLessEqual(abs(F-Fi),48*.25*constants['K']**2*constants['C']/r)
                self.assertLessEqual(abs(Fp-Fpi),64*.25*constants['K']**3*constants['C']/r)

    def test_dark_mode_is_outside_finite_M_hypothesis(self):
        m = Model(-1j*np.diag([1,0]), [[1/np.sqrt(2)],[0]], [1])
        self.assertEqual(np.linalg.det(m.A0),0)
        with self.assertRaises(ValueError): self.cb.response_constants(m,np.inf)
        # A common exact dark pole does not make every projected observable singular.
        w=.7; r=100.; bright=Model(np.diag([-1j,w]),[[1/np.sqrt(2)],[0]],[1])
        self.assertAlmostEqual(np.linalg.det(w*np.eye(2)-bright.A0),0)
        projected=1/(w-bright.B[0,0]-bright.Sigma(w,r)[0,0])
        projected_inf=1/(w-bright.A0[0,0])
        self.assertTrue(np.isfinite(projected))
        self.assertLess(abs(projected-projected_inf),1/r)


    def test_E1_calibration_jacobian_from_independent_differences(self):
        h=1e-6
        def disc(d,eta):
            A=common_aux(d,eta).A0
            return np.trace(A)**2-4*np.linalg.det(A)
        cols=[]
        for dd,de in [(h,0),(0,h)]:
            a=(disc(-1+dd,1+de)-disc(-1-dd,1-de))/(2*h)
            cols.append([a.real,a.imag])
        J=np.array(cols).T
        np.testing.assert_allclose(J,[[-2,-8],[-4,4]],atol=2e-9)
        np.testing.assert_allclose(self.cb.control_jacobian(np.inf),J,atol=2e-9)
        cov=np.diag([.003**2,.001**2])
        self.assertAlmostEqual(self.cb.calibration_rms(cov,100),100*np.sqrt(.003**2+4*.001**2)/5,places=12)
        correlated=np.array([[.003**2,1e-6],[1e-6,.001**2]])
        expected=np.sqrt(np.trace(J@correlated@J.T))/abs((-10-20j)/100)
        self.assertAlmostEqual(self.cb.calibration_rms(correlated,100),expected,places=10)

    def test_finite_bandwidth_splitting_is_locally_confounded(self):
        target=self.cb.squared_split(-1,1,100)
        controls=self.cb.match_split(target,110,[-1,1])
        self.assertGreater(np.linalg.norm(controls-[-1,1]),1e-4)
        self.assertLess(abs(self.cb.squared_split(*controls,110)-target),1e-9)
        J=self.cb.joint_jacobian(100)
        self.assertEqual(np.linalg.matrix_rank(J,tol=1e-6),2)
        v=J[:,2]
        self.assertLess(np.linalg.norm(v-J[:,:2]@np.linalg.solve(J[:,:2],v)),1e-10)

    def test_discriminant_error_bound_against_direct_determinants(self):
        rng=np.random.default_rng(20261129)
        for _ in range(50):
            A=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
            da=.03*(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))
            disc=lambda x: np.trace(x)**2-4*np.linalg.det(x)
            self.assertLessEqual(abs(disc(A+da)-disc(A)),self.cb.discriminant_error_bound(A,da)+1e-12)


if __name__=='__main__': unittest.main(verbosity=2)
