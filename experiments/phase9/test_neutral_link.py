"""Independent small-matrix and analytical controls (numpy + stdlib only)."""
import unittest

import numpy as np

from neutral_link import (analytic_dynamic, analytic_static, comm, exact_downfold,
                          gauss_audit, hopping_components, microscopic, norm,
                          operators, sw_second_order)


class NeutralLinkTests(unittest.TestCase):
    def test_full_charge_and_neutrality_not_fixed_N_tautology(self):
        h, _, o = microscopic(1, .4, .07, .08, -.03)
        self.assertEqual(norm(comm(h,o['N'])),0)
        for axis in ('tx','ty','tz'):
            self.assertEqual(norm(comm(o[axis],o['N'])),0)
        self.assertEqual(norm(h-h.conj().T),0)

    def test_independent_bright_dark_spectrum(self):
        d, lam, vl, vr = 1., .4, .08, -.06
        h, _, o = microscopic(d,lam,0,vl,vr)
        ix = np.flatnonzero(np.diag(o['N']).real==1)
        expected = []
        for z in (1,-1):
            detuning = d+z*lam
            root = np.sqrt(detuning**2+4*(vl**2+vr**2))
            expected.extend([0,(detuning-root)/2,(detuning+root)/2])
        np.testing.assert_allclose(np.linalg.eigvalsh(h[np.ix_(ix,ix)]),sorted(expected),atol=1e-14)

    def test_all_N_static_SW_contains_density_terms(self):
        h, _, _ = microscopic(1,.4,0,.08,.06)
        sw, _ = sw_second_order(h)
        np.testing.assert_allclose(sw,analytic_static(1,.4,.08,.06),atol=1e-14)
        np.testing.assert_allclose(sw[6,6],-(.08**2+.06**2)/1.4,atol=1e-14)
        np.testing.assert_allclose(sw[7,7],-(.08**2+.06**2)/.6,atol=1e-14)

    def test_lambda_zero_factorizes_even_with_neutral_dynamics(self):
        h, _, o = microscopic(1,0,.07,.08,.06)
        effective, _, _ = exact_downfold(h)
        matter = np.array([[np.trace(effective[2*i:2*i+2,2*j:2*j+2])/2
                            for j in range(4)] for i in range(4)])
        np.testing.assert_allclose(effective,np.kron(matter,np.eye(2))-.07*o['tx'][:8,:8],atol=2e-14)

    def test_dynamic_SW_converges_and_static_inverse_is_insufficient(self):
        errors, naive_errors = [], []
        for v in (.04,.02):
            h, _, _ = microscopic(1,.4,.07,v,.8*v)
            effective, _, _ = exact_downfold(h)
            sw, _ = sw_second_order(h)
            naive = h[:8,:8]-h[:8,8:]@np.linalg.solve(h[8:,8:],h[8:,:8])
            errors.append(norm(effective-sw))
            naive_errors.append(norm(effective-naive))
        self.assertTrue(14<errors[0]/errors[1]<18)
        self.assertTrue(3<naive_errors[0]/naive_errors[1]<5)
        self.assertGreater(naive_errors[-1],10*errors[-1])

    def test_dynamic_closed_form_with_asymmetric_signed_couplings(self):
        for d,lam,omega,vl,vr in ((1,.4,.07,.08,.06),(2,-.3,-.11,.03,-.07),(1,0,.15,.01,.02)):
            h, _, _ = microscopic(d,lam,omega,vl,vr)
            sw, _ = sw_second_order(h)
            np.testing.assert_allclose(sw,analytic_dynamic(d,lam,omega,vl,vr),atol=1e-14)

    def test_positive_mediator_cannot_suppress_bare_hop(self):
        for lam in (-.7,-.3,.3,.7):
            h, _, _ = microscopic(1,lam,0,.01,.008)
            sw, _ = sw_second_order(h)
            t = hopping_components(sw)
            self.assertAlmostEqual(abs(t['I']/t['Z']),1/abs(lam),places=12)
            self.assertGreater(abs(t['I']),abs(t['Z']))

    def test_reject_resonant_or_inverted_mediator(self):
        for args in [(1,1,0,.01,.01),(1,1.1,0,.01,.01),(1,.9,.4,.01,.01)]:
            with self.assertRaises(ValueError):
                microscopic(*args)

    def test_exact_static_hopping_in_canonical_frame(self):
        h, _, _ = microscopic(1,.4,0,.08,-.06)
        effective, _, _ = exact_downfold(h)
        s = .08**2+.06**2
        channel = [(.08*(-.06))*2/(d+np.sqrt(d*d+4*s)) for d in (1.4,.6)]
        t = hopping_components(effective)
        self.assertAlmostEqual(t['I'].real,(channel[0]+channel[1])/2,places=14)
        self.assertAlmostEqual(t['Z'].real,(channel[0]-channel[1])/2,places=14)

    def test_projecting_commutator_does_not_restore_Gauss(self):
        h, _, o = microscopic(1,.4,.07,.02,.016)
        effective, w, _ = exact_downfold(h)
        odd = hopping_components(effective)['Z']
        audit = gauss_audit(effective,o,odd,h,w)
        self.assertGreater(audit['gauge_violating_part_over_odd'],1)
        for vertex in audit['low_energy_projection'].values():
            self.assertLess(vertex['projection_identity_residual'],1e-13)
            self.assertGreater(vertex['low_energy_commutator_over_odd'],1)
        # Projecting H onto the unperturbed mediator-empty basis would hide
        # all induced hopping, including its violation: an invalid shortcut.
        gl = ((np.eye(16)-2*o['nL'])@o['tx'])[:8,:8]
        self.assertEqual(norm(comm(h[:8,:8],gl)),0)


if __name__ == '__main__':
    unittest.main()
