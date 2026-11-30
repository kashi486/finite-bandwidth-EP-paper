"""Independent numerical regression checks for iteration 2 (NumPy only)."""
import unittest
import numpy as np
import ringdown_validation as rv

class RoundTwoTests(unittest.TestCase):
    def test_exact_EP_limit_is_finite(self):
        th=np.array([0.,-2.5,0.,0.,1.,0.,.2,.1])
        t=np.linspace(0,2,101)
        self.assertTrue(np.all(np.isfinite(rv.signal(th,t))))
        np.testing.assert_allclose(rv.signal(th,t),np.exp(-2.5*t)*(1+(.2+.1j)*t))
        np.testing.assert_allclose(rv.jacobian(th,t)[:,2],np.exp(-2.5*t)*(-t*t/8-(.2+.1j)*t**3/24),atol=1e-14)
    def test_robustness_helper_at_exact_EP(self):
        import ast
        from pathlib import Path
        tree=ast.parse((Path(__file__).parent/'robustness.py').read_text())
        funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['_C','_Sn']]
        ns={'np':np,'basis':rv.basis}
        exec(compile(ast.Module(body=funcs,type_ignores=[]),'helpers','exec'),ns)
        t=np.linspace(0,2,21)
        self.assertTrue(np.all(np.isfinite(ns['_Sn'](0.,t))))
        np.testing.assert_allclose(ns['_Sn'](0.,t),t)
    def test_model_derivatives(self):
        th=np.array([.01,-2.6,-.1,-.2,1.,.3,.2,.1]);t=np.linspace(.4,4.8,103)
        jac=rv.jacobian(th,t)
        for j in range(8):
            tp=th.copy();tm=th.copy();tp[j]+=1e-6;tm[j]-=1e-6
            np.testing.assert_allclose(jac[:,j],(rv.signal(tp,t)-rv.signal(tm,t))/2e-6,rtol=2e-6,atol=1e-9)
    def test_noiseless_fit_from_perturbed_initialization(self):
        th,t,y=rv.reference(100,401)
        init=th.copy();init[:4]+=[.002,-.002,.01,-.01]
        est,ok=rv.fit(y,t,init,True)
        self.assertTrue(ok)
        self.assertLess(np.linalg.norm(est[2:4]-th[2:4]),1e-6)
    def test_counter_rotating_correction(self):
        from counterrotating_validation import discriminant
        from fbep import common_aux
        m=common_aux();r=100
        errors=[]
        for w0 in [2500.,5000.,10000.]:
            A=m.full(r);C=np.zeros((3,3));C[:2,2]=np.sqrt(r)/2;C[2,:2]=np.sqrt(r)/2
            K=A.real+w0*np.eye(3)
            bdg=np.block([[A+w0*np.eye(3),C],[-C,-K-1j*np.diag([3,1,r/2])]])
            exact=discriminant(bdg,w0-2.5j)
            approx=discriminant(A-C@C/(2*w0),-2.5j)
            errors.append(abs(exact-approx))
        self.assertLess(errors[1],.3*errors[0]);self.assertLess(errors[2],.3*errors[1])

if __name__=='__main__':unittest.main()
