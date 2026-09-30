"""Independent analytical, symmetry and operator-dressing tests for Phase 9A.2."""
import json
from pathlib import Path
import unittest
import numpy as np
from two_path import (build,analytic_sw,numerical_sw,exact_downfold,operators,
    norm,comm,observables,combined_symmetry,symmetry,analytic_RG_limit)

CONTRACT=json.loads((Path(__file__).parent/"contract.json").read_text())


def params(v=.02,omega=0.,**overrides):
    p=dict(CONTRACT["parameters"])
    p.pop("Omega_values")
    p.update(v=v,Omega=omega)
    p.update(overrides)
    return p


class TwoPathTests(unittest.TestCase):
    def test_full_fock_charge_neutrality_and_double_occupancy(self):
        h,h0,v,_=build(params())
        o=operators()
        self.assertEqual(h.shape,(32,32))
        self.assertEqual(norm(comm(h,o["N"])),0)
        self.assertEqual(norm(comm(o["N"],o["tx"])),0)
        self.assertEqual(norm(h-h.conj().T),0)
        self.assertEqual(np.trace(o["np"]@o["nm"]).real,8)
        self.assertGreater(norm(v[8:,8:]),0)

    def test_static_SW_formula_and_individual_path_cancellations(self):
        p=params()
        expected,paths=analytic_sw(p)
        h,h0,v,_=build(p)
        actual,_,_=numerical_sw(h0,v)
        np.testing.assert_allclose(expected,actual,atol=1e-14)
        o=operators()
        t=(o["bL"].conj().T@o["bR"]+o["bR"].conj().T@o["bL"])
        a=p["v"]**2*(o["nL"]+.8**2*o["nR"])
        independent=(-2/.84*a+2*.4/.84*p["v"]**2*.8*o["tz"]@t)[:8,:8]
        np.testing.assert_allclose(expected,independent,atol=1e-14)
        left,right=[observables(x) for x in paths]
        self.assertAlmostEqual(left["hopping"]["I"]["real"],-right["hopping"]["I"]["real"],places=14)
        self.assertAlmostEqual(left["hopping"]["Z"]["real"],right["hopping"]["Z"]["real"],places=14)
        for site in ("L","R"):
            self.assertAlmostEqual(left["onsite"][site]["Z"],-right["onsite"][site]["Z"],places=14)

    def test_noncommuting_SW_uses_H0_denominators(self):
        p=params(omega=.07,Delta_minus=1.1,minus_amplitude_ratio=.9,minus_right_phase=1.)
        h,h0,v,_=build(p)
        expected,_=analytic_sw(p)
        sw,_,_=numerical_sw(h0,v)
        np.testing.assert_allclose(expected,sw,atol=1e-14)
        # An accidental full-Q denominator includes higher orders.
        wrong,_,_=numerical_sw(h,v)
        self.assertGreater(norm(wrong-sw),1e-8)

    def test_C_explicit_actions_and_all_orders_selection(self):
        for omega in (0.,.07):
            h,_,_,_=build(params(v=.08,omega=omega))
            effective,w,_=exact_downfold(h)
            c=combined_symmetry(h,effective,w)
            self.assertEqual(c["full_commutator"],0)
            self.assertEqual(c["unitarity"],0)
            self.assertLess(max(c["actions"].values()),1e-14)
            self.assertEqual(len(c["pauli_parities"]),64)
            self.assertEqual(sum(x==-1 for x in c["pauli_parities"].values()),32)
            self.assertLess(c["forbidden_operator_norm"],1e-13)
            self.assertLess(c["canonical_equivariance"],1e-13)
            for name in ("T","tau_z_nL","tau_z_nR"):
                self.assertEqual(c["named_operator_selection"][name]["odd_residual"],0)
            self.assertEqual(c["named_operator_selection"]["tau_z_T"]["even_residual"],0)

    def test_extended_generators_are_distinct_from_bare_microscopic_G(self):
        o=operators()
        for omega in (0,.07):
            h,_,_,_=build(params(omega=omega))
            for name in ("GL","GR"):
                self.assertGreater(norm(comm(h,o[name])),.1)
                self.assertEqual(norm(comm(h,o["extended_"+name])),0)
            self.assertGreater(norm(comm(h,o["E"])),.1)
            parity=np.diag((-1.)**np.diag(o["N"]).real)
            np.testing.assert_array_equal(o["extended_GL"]@o["extended_GR"],parity)

    def test_SW_generator_is_explicit_BCH_not_fitted(self):
        errors=[]
        for vvalue in (.02,.01):
            h,h0,v,_=build(params(v=vvalue,omega=.07))
            sw,s,_=numerical_sw(h0,v)
            sg=np.zeros((32,32),complex)
            sg[:8,8:]=s
            sg[8:,:8]=-s.conj().T
            # exp(S), computed from Hermitian i*S without scipy.
            energy,frame=np.linalg.eigh(1j*sg)
            u=(frame*np.exp(-1j*energy))@frame.conj().T
            g=operators()["GR"]
            gp,gq=g[:8,:8],g[8:,8:]
            g2=gp-.5*(s@s.conj().T@gp+gp@s@s.conj().T)+s@gq@s.conj().T
            errors.append(norm((u@g@u.conj().T)[:8,:8]-g2))
            self.assertLess(norm(u.conj().T@u-np.eye(32)),1e-13)
        self.assertTrue(15<errors[0]/errors[1]<17)

    def test_static_and_transverse_projected_scaling_differ(self):
        for omega,ratio_bounds in ((0,(14,18)),(.07,(3.8,4.2))):
            errors=[]
            for vv in (.02,.01):
                h,h0,v,_=build(params(v=vv,omega=omega))
                sw,s,_=numerical_sw(h0,v)
                exact,w,_=exact_downfold(h)
                audit=symmetry(h,h0,exact,w,sw,s,observables(exact)["t_odd_abs"])
                errors.append(audit["projected_max"])
                self.assertLess(audit["principal"]["GR"]["effective_bare_commutator"],1e-13)
                self.assertLess(audit["principal"]["GR"]["projected_identity_error"],1e-13)
            self.assertTrue(ratio_bounds[0]<errors[0]/errors[1]<ratio_bounds[1])

    def test_mandatory_controls(self):
        for label,override in CONTRACT["controls"].items():
            h,h0,v,_=build(params(**override))
            sw,_,_=numerical_sw(h0,v)
            obs=observables(sw)
            if label=="lambda_zero":
                self.assertLess(obs["t_odd_abs"],1e-14)
            elif label=="exchange_broken_same_lambda":
                self.assertGreater(obs["mu_odd_max"],1e-5)
                self.assertLess(obs["t_odd_abs"],1e-14)
            else:
                self.assertGreater(obs["t_even_abs"],1e-5)
            if label!="lambda_zero":
                self.assertGreater(norm(comm(h,operators()["extended_GR"])),1e-4)

    def test_closed_charge_sectors_match_full_spectrum(self):
        h,_,_,_=build(params(omega=.07))
        n=np.diag(operators()["N"]).real
        blocks=[]
        for charge in range(5):
            ix=np.flatnonzero(n==charge)
            blocks.extend(np.linalg.eigvalsh(h[np.ix_(ix,ix)]))
        np.testing.assert_allclose(sorted(blocks),np.linalg.eigvalsh(h),atol=1e-14)

    def test_unphysical_mediator_window_rejected(self):
        with self.assertRaises(ValueError):
            build(params(Delta_minus=.3))

    def test_analytical_nonzero_RG_limit_without_fitting(self):
        for delta,lam,omega,ratio in ((1,.4,.07,.8),(2,-.3,-.11,1.2),(1,.4,0,.8)):
            p=params(omega=omega,Delta_plus=delta,Delta_minus=delta,
                     lambda_plus=lam,lambda_minus=-lam,vR_over_vL=ratio)
            h,h0,v,_=build(p)
            sw,s,_=numerical_sw(h0,v)
            exact,w,_=exact_downfold(h)
            result=symmetry(h,h0,exact,w,sw,s,observables(exact)["t_odd_abs"])
            for vertex in result["principal"].values():
                self.assertAlmostEqual(vertex["RG_asymptotic_SW2"],analytic_RG_limit(p),places=12)


if __name__=="__main__":
    unittest.main()
