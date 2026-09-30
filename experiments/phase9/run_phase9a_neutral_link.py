"""Run the registered 16D falsification, writing only results/phase9/.

Exit 0 means the numerical validation passed, not that the architecture passed.
The scientific rejection and unexecuted downstream gates are explicit in JSON.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np

from neutral_link import (analytic_dynamic, analytic_static, comm, exact_downfold, gauss_audit,
                          hopping_components, matrix_json, microscopic, norm,
                          pauli_decomposition, power_fit, sw_second_order)

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT, text=True,
                                   stderr=subprocess.DEVNULL).strip()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def complex_values(values):
    return {k: {'real': float(v.real), 'imag': float(v.imag)} for k, v in values.items()}


def measure(delta, lam, omega, vL, vR):
    h, h0, o = microscopic(delta, lam, omega, vL, vR)
    exact, w, spectral = exact_downfold(h)
    sw, sw_residual = sw_second_order(h)
    exact_c, exact_reconstruction = pauli_decomposition(exact)
    sw_c, sw_reconstruction = pauli_decomposition(sw)
    # Subtract the known bare neutral field when measuring induced terms.
    induced_c, _ = pauli_decomposition(exact-h0[:8, :8])
    exact_t, sw_t = hopping_components(exact), hopping_components(sw)
    error = norm(exact-sw)
    signal = abs(sw_t['Z'])
    nlow = o['N'][:8, :8]
    sectors = {}
    for n in range(4):
        indices = np.flatnonzero(np.abs(np.diag(o['N']).real-n)<0.1)
        pindices = np.flatnonzero(np.abs(np.diag(nlow).real-n)<0.1)
        sectors[str(n)] = dict(full_dimension=len(indices), bare_low_dimension=len(pindices),
            microscopic_eigenvalues=np.linalg.eigvalsh(h[np.ix_(indices, indices)]).tolist(),
            effective_eigenvalues=np.linalg.eigvalsh(exact[np.ix_(pindices, pindices)]).tolist())
    static_error = None
    if omega == 0:
        static_error = norm(sw-analytic_static(delta, lam, vL, vR))
    return dict(parameters=dict(Delta=delta, lambda_=lam, Omega=omega, vL=vL, vR=vR),
        basis_dimensions=dict(full=16, bare_low=8, mediator_occupied=8, by_N=sectors),
        eigenvalues=spectral,
        algebra=dict(hermiticity=norm(h-h.conj().T),
            total_N_commutator=norm(comm(h, o['N'])),
            tau_charge_commutator_max=max(norm(comm(o[k], o['N'])) for k in ('tx','ty','tz')),
            effective_N_commutator=norm(comm(exact,nlow)),
            dressed_N_intertwining=norm(o['N']@w-w@nlow),
            sylvester_residual=sw_residual, analytic_static_SW_error=static_error,
            analytic_dynamic_SW_error=norm(sw-analytic_dynamic(delta,lam,omega,vL,vR)),
            pauli_reconstruction_max=max(exact_reconstruction,sw_reconstruction)),
        hopping=dict(exact=complex_values(exact_t), SW=complex_values(sw_t),
            bare_over_odd=abs(exact_t['I']/exact_t['Z']) if abs(exact_t['Z'])>1e-14 else None),
        pauli=dict(order='n_R,n_L,tau', exact=exact_c, SW=sw_c, induced=induced_c),
        matrices=dict(microscopic=matrix_json(h), exact_effective=matrix_json(exact),
            SW_effective=matrix_json(sw), low_energy_isometry=matrix_json(w)),
        diagnostics=dict(SW_operator_error=error,
            SW_spectral_error=float(np.max(np.abs(np.linalg.eigvalsh(sw)-np.array(spectral['low_eigenvalues'])))),
            SW_error_over_odd=error/signal if signal>1e-14 else None,
            odd_signal=abs(exact_t['Z']),
            gauss=gauss_audit(exact,o,exact_t['Z'],h,w),
            SW_gauss=gauss_audit(sw,o,sw_t['Z'])))


def inside(value, bounds):
    return value is not None and bounds[0] <= value <= bounds[1]


def run_audit():
    contract = json.loads((HERE/'contract.json').read_text(encoding='utf-8'))
    p, tol = contract['parameters'], contract['tolerances']
    rows, fits = [], []
    for omega in p['Omega_values']:
        series = [measure(p['Delta'],p['lambda'],omega,v,v*p['vR_over_vL']) for v in p['v_scales']]
        rows.extend(series)
        fits.append(dict(Omega=omega,
            odd_signal=power_fit(p['v_scales'],[r['diagnostics']['odd_signal'] for r in series]),
            SW_operator_error=power_fit(p['v_scales'],[r['diagnostics']['SW_operator_error'] for r in series]),
            SW_spectral_error=power_fit(p['v_scales'],[r['diagnostics']['SW_spectral_error'] for r in series]),
            # Every Pauli, including all unwanted fields and shifts, is fitted.
            all_induced_pauli={word: power_fit(p['v_scales'],[r['pauli']['induced'][word] for r in series],tol['pauli_fit_floor'])
                               for word in series[0]['pauli']['induced']}))
    v = p['v_scales'][-1]
    controls = []
    for omega in p['Omega_values']:
        for lam in contract['controls']['lambda']:
            controls.append(measure(p['Delta'],lam,omega,v,v*p['vR_over_vL']))
        controls.append(measure(p['Delta'],p['lambda'],omega,v,contract['controls']['disconnected_vR']))

    all_rows = rows+controls
    validations = {
        'full_fock_hermiticity_and_U1': all(max(r['algebra'][k] for k in
            ('hermiticity','total_N_commutator','tau_charge_commutator_max')) < tol['algebra_absolute'] for r in all_rows),
        'exact_downfold_and_Schur_eigenpairs': all(max(r['eigenvalues'][k] for k in
            ('spectral_reconstruction_error','intertwining_residual','isometry_residual',
             'positive_frame_hermiticity_residual','schur_eigenpair_residual_max')) < tol['reconstruction_absolute'] for r in all_rows),
        'projection_is_well_conditioned': all(min(r['eigenvalues']['projection_singular_values']) > tol['minimum_projection_singular_value'] for r in all_rows),
        'SW_equation_and_complete_operator_decomposition': all(max(r['algebra'][k] for k in
            ('sylvester_residual','pauli_reconstruction_max','effective_N_commutator','dressed_N_intertwining')) < tol['reconstruction_absolute'] for r in all_rows),
        'Omega0_analytic_SW_including_Stark_shifts': all(r['algebra']['analytic_static_SW_error'] < tol['algebra_absolute'] for r in all_rows if r['parameters']['Omega']==0),
        'finite_Omega_analytic_SW': all(r['algebra']['analytic_dynamic_SW_error'] < tol['algebra_absolute'] for r in all_rows),
        'lambda0_odd_vanishes': all(r['diagnostics']['odd_signal'] < tol['algebra_absolute'] for r in controls if r['parameters']['lambda_']==0),
        'disconnected_link_hopping_vanishes': all(max(abs(complex(t['real'],t['imag'])) for t in r['hopping']['exact'].values()) < tol['algebra_absolute'] for r in controls if r['parameters']['vR']==0),
        'lambda_nonzero_odd_present': all(r['diagnostics']['odd_signal'] > tol['signal_floor'] for r in rows),
        'odd_is_second_order': all(inside(f['odd_signal']['exponent'],tol['scaling_order2']) for f in fits),
        'SW_operator_and_spectral_errors_are_fourth_order': all(inside(f[k]['exponent'],tol['scaling_order4']) for f in fits for k in ('SW_operator_error','SW_spectral_error')),
        'smallest_v_SW_relative_accuracy': all(r['diagnostics']['SW_error_over_odd'] < tol['smallest_v_relative_SW_error_max'] for r in rows if r['parameters']['vL']==v),
        'Gauss_control_operators_detect_violation': all(r['diagnostics']['gauss']['bare_unit_hop_commutator_max'] > 1 and r['diagnostics']['gauss']['dressed_unit_hop_commutator_max'] < tol['algebra_absolute'] for r in all_rows),
        'projected_commutator_identity': all(vertex['projection_identity_residual'] < tol['reconstruction_absolute'] for r in all_rows for vertex in r['diagnostics']['gauss']['low_energy_projection'].values()),
    }
    sign_errors = []
    for r in controls:
        if r['parameters']['lambda_'] < 0:
            positive = next(x for x in rows if x['parameters']['Omega']==r['parameters']['Omega'] and x['parameters']['vL']==v)
            sign_errors.append(abs(r['hopping']['exact']['Z']['real']+positive['hopping']['exact']['Z']['real']))
    validations['lambda_sign_flip_reverses_odd'] = max(sign_errors) < tol['algebra_absolute']
    for r in all_rows:
        r['pass_fail'] = dict(
            algebra_pass=max(r['algebra'][k] for k in ('hermiticity','total_N_commutator','tau_charge_commutator_max'))<tol['algebra_absolute'],
            exact_downfold_pass=r['eigenvalues']['schur_eigenpair_residual_max']<tol['reconstruction_absolute'],
            expected_odd_signal_pass=(r['diagnostics']['odd_signal']>tol['signal_floor']) if r['parameters']['lambda_']!=0 and r['parameters']['vR']!=0 else (r['diagnostics']['odd_signal']<tol['algebra_absolute']))
    gauss_pass = all(r['diagnostics']['gauss']['effective_commutator_over_odd'] < tol['gauss_relative_to_odd_max'] for r in rows)
    bare_pass = all(r['hopping']['bare_over_odd'] < tol['bare_over_odd_max'] for r in rows)
    numerical_pass = all(validations.values())
    architecture_pass = gauss_pass and bare_pass
    return dict(schema_version=1, experiment='Phase 9A microscopic neutral detuning link',
        provenance=dict(git_commit=git('rev-parse','HEAD'), working_tree_status=git('status','--porcelain','--untracked-files=all'),
            source_sha256={path.relative_to(ROOT).as_posix():digest(path) for path in sorted(HERE.glob('*')) if path.is_file()},
            python=platform.python_version(),numpy=np.__version__),
        contract=contract, parameters=p, numerical_tolerances=tol,
        basis=dict(full_dimension=16,bare_low_dimension=8, fixed_N1_full=6,fixed_N1_low=4,
            ordering='index = 2*(nL+2*nR+4*nm)+tau, tau_z=(-1)^tau',
            matter_representation='hard-core bosons; adjacent isolated bond; no JW string insertion'),
        cases=rows, controls=controls, perturbative_fits=fits,
        validation_checks=validations,
        architecture_checks=dict(standard_endpoint_Gauss=gauss_pass,bare_hop_suppression=bare_pass),
        decision=dict(numerical_validation='PASS' if numerical_pass else 'FAIL',
            phase9A='PASS_CONDITIONAL_COUPLING_ONLY' if numerical_pass else 'NUMERICAL_FAILURE',
            architecture='PASS' if architecture_pass else 'NEGATIVE_CONTROL_SINGLE_MEDIATOR',
            phase9_program='OPEN_ARCHITECTURE_REVIEW_PENDING',
            next_action='HOLD_9B_NO_OPTIMIZATION_NO_TWO_PATH_IMPLEMENTATION',
            downstream={phase:'NOT_RUN_USER_HOLD_AND_UNMET_ARCHITECTURE_GATE' for phase in ('9B','9C','9D','9E')},
            reason='At Omega=0, the SW ratio |t_even/t_odd|=Delta/|lambda|>1 for a positive mediator. Conditional Stark shifts also violate endpoint Gauss at order v^2. Decreasing v does not improve selectivity. Finite Omega is audited with noncommuting SW denominators.'),
        claim_boundary=contract['claim_boundary'],
        references=['docs/ANTLER_Z2_EXTENSION_CONTRACT.md','docs/PHASE6_PROTECTION_FIRST_PROTOCOL.md',
            'docs/public/PHASE5_8_RESEARCH_ARCHIVE.md','https://arxiv.org/abs/1105.0675'])


def main():
    output = run_audit()
    path = ROOT/'results'/'phase9'/'neutral_link_audit.json'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(output, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(json.dumps(dict(output=path.relative_to(ROOT).as_posix(),
        validation_checks=output['validation_checks'],decision=output['decision']),indent=2))
    return 0 if output['decision']['numerical_validation']=='PASS' else 1


if __name__ == '__main__':
    sys.exit(main())
