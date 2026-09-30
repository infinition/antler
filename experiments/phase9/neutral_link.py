"""Phase 9A isolated charge-one mediator, with no imposed effective hop.

Basis: |n_m n_R n_L> tensor |tau>, index 2*(n_L+2*n_R+4*n_m)+tau.
tau=0,1 denotes tau_z=+1,-1. Matter and mediator are hard-core bosons,
as in the frozen ANTLER representation; no statistical string is tested here.
The low bare space P has n_m=0 and dimension 8 (N=0,1,2: 2,4,2).
"""
from __future__ import annotations

from itertools import product

import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1.0, -1.0]).astype(complex)
PAULIS = dict(zip("IXYZ", (I2, X, Y, Z)))


def norm(a):
    return float(np.linalg.norm(a, ord=2))


def comm(a, b):
    return a @ b - b @ a


def annihilator(site):
    a = np.zeros((8, 8), dtype=complex)
    for mask in range(8):
        if mask & (1 << site):
            a[mask ^ (1 << site), mask] = 1.0
    return np.kron(a, I2)


def operators():
    bL, bR, m = (annihilator(i) for i in range(3))
    nL, nR, nm = (a.conj().T @ a for a in (bL, bR, m))
    tx, ty, tz = (np.kron(np.eye(8), a) for a in (X, Y, Z))
    return dict(bL=bL, bR=bR, m=m, nL=nL, nR=nR, nm=nm,
                N=nL+nR+nm, tx=tx, ty=ty, tz=tz)


def microscopic(delta, lam, omega, vL, vR):
    # Sufficient positive separation of P and Q at zero tunnelling.
    if not all(np.isfinite(x) for x in (delta, lam, omega, vL, vR)):
        raise ValueError("Parameters must be finite")
    if delta - np.hypot(lam, omega) - abs(omega) <= 0:
        raise ValueError("Mediator-empty P is not separated below Q")
    o = operators()
    h0 = delta*o['nm'] + lam*o['nm']@o['tz'] - omega*o['tx']
    tunnel = -vL*o['bL'].conj().T@o['m'] - vR*o['bR'].conj().T@o['m']
    h = h0 + tunnel + tunnel.conj().T
    return h, h0, o


def exact_downfold(h, projection_floor=1e-10):
    """Canonical polar-frame downfold, checked against energy-dependent Schur.

    W is an isometry into the exact low eigenspace with positive P W. Thus
    W^dag H W is in the fixed bare frame, not an arbitrary eigenvector frame.
    No second-order expansion or fixed-energy Schur approximation is used.
    """
    e, psi = np.linalg.eigh(h)
    k = 8
    low = psi[:, :k]
    u, singular, vh = np.linalg.svd(low[:k, :])
    if singular[-1] < projection_floor or e[k]-e[k-1] <= 0:
        raise ValueError("Low spectral subspace cannot be identified with P")
    polar = u @ vh
    w = low @ polar.conj().T
    heff = w.conj().T @ h @ w
    a, b, c = h[:k, :k], h[:k, k:], h[k:, k:]
    residuals = []
    for j, energy in enumerate(e[:k]):
        schur = a + b @ np.linalg.solve(energy*np.eye(k)-c, b.conj().T)
        vector = low[:k, j]
        residuals.append(float(np.linalg.norm((schur-energy*np.eye(k)) @ vector)
                               / np.linalg.norm(vector)))
    return heff, w, dict(
        eigenvalues=e.tolist(), low_eigenvalues=e[:k].tolist(),
        isolation_gap=float(e[k]-e[k-1]),
        projection_singular_values=singular.tolist(),
        spectral_reconstruction_error=float(np.max(np.abs(np.linalg.eigvalsh(heff)-e[:k]))),
        intertwining_residual=norm(h@w-w@heff),
        isometry_residual=norm(w.conj().T@w-np.eye(k)),
        positive_frame_hermiticity_residual=norm(w[:k]-w[:k].conj().T),
        schur_eigenpair_residual_max=max(residuals))


def sw_second_order(h):
    """Independent Hermitian SW for noncommuting neutral detuning/field.

    Solve A S-S C=B in block eigenbases; H_SW=A+(S B^dag+B S^dag)/2.
    This reduces to A-B C^-1 B^dag only when A=0 (Omega=0 here).
    """
    a, b, c = h[:8, :8], h[:8, 8:], h[8:, 8:]
    ea, ua = np.linalg.eigh(a)
    ec, uc = np.linalg.eigh(c)
    denominators = ea[:, None]-ec[None, :]
    if np.min(np.abs(denominators)) < 1e-12:
        raise ValueError("Resonant SW denominators")
    s = ua @ ((ua.conj().T@b@uc)/denominators) @ uc.conj().T
    heff = a + (s@b.conj().T+b@s.conj().T)/2
    return heff, norm(a@s-s@c-b)


def analytic_static(delta, lam, vL, vR):
    o = operators()
    hop = o['bL'].conj().T@o['bR'] + o['bR'].conj().T@o['bL']
    f = vL*vL*o['nL'] + vR*vR*o['nR'] + vL*vR*hop
    return (-(delta*np.eye(16)-lam*o['tz'])@f/(delta*delta-lam*lam))[:8, :8]


def analytic_dynamic(delta, lam, omega, vL, vR):
    """Closed second-order solution including the noncommuting neutral field.

    D=Delta^2-lambda^2; Q=D^2-4*Delta^2*Omega^2.
    H_SW=-Omega*tau_x+F*(k0 I+kx tau_x+kz tau_z).
    This analytic expression is independent of the numerical Sylvester solve.
    """
    d = delta*delta-lam*lam
    q = d*d-4*delta*delta*omega*omega
    if q <= 0 or delta <= 0 or d <= 0:
        raise ValueError("No separated positive mediator window")
    k0 = -delta*(d-4*omega*omega)/q
    kx = 2*lam*lam*omega/q
    kz = lam*d/q
    o = operators()
    hop = o['bL'].conj().T@o['bR'] + o['bR'].conj().T@o['bL']
    f = vL*vL*o['nL'] + vR*vR*o['nR'] + vL*vR*hop
    return (-omega*o['tx'] + f@(k0*np.eye(16)+kx*o['tx']+kz*o['tz']))[:8,:8]


def pauli_decomposition(h):
    """All 64 coefficients, ordered n_R,n_L,tau; never drop small terms."""
    coefficients, reconstruction = {}, np.zeros_like(h)
    for labels in product("IXYZ", repeat=3):
        p = np.kron(np.kron(PAULIS[labels[0]], PAULIS[labels[1]]), PAULIS[labels[2]])
        coefficient = np.trace(p@h)/8
        coefficients[''.join(labels)] = float(coefficient.real)
        reconstruction += coefficient.real*p
    return coefficients, norm(h-reconstruction)


def hopping_components(h):
    # Row R=0,L=1 and column R=1,L=0, each retaining both neutral states.
    # H_cross = -sum_a t_a tau_a. No assumption that tau is static.
    block = h[2:4, 4:6]
    return {label: complex(-np.trace(p@block)/2) for label, p in PAULIS.items()}


def gauss_audit(h, o, t_odd, microscopic_h=None, embedding=None):
    """Test only the registered endpoint generators, not arbitrary symmetries."""
    gl = (np.eye(16)-2*o['nL'])@o['tx']
    gr = (np.eye(16)-2*o['nR'])@o['tx']
    generators = [gl[:8, :8], gr[:8, :8]]
    bare = (o['bL'].conj().T@o['bR'] + o['bR'].conj().T@o['bL'])[:8, :8]
    dressed = bare@o['tz'][:8, :8]
    residual = max(norm(comm(h, g)) for g in generators)
    # Twirl over the two commuting endpoint involutions. This separates the
    # whole Hamiltonian into the invariant part and ALL violating terms.
    joint = generators[0]@generators[1]
    invariant = (h + generators[0]@h@generators[0]
                 + generators[1]@h@generators[1] + joint@h@joint)/4
    violations = h-invariant
    coefficients, _ = pauli_decomposition(h)
    terms = {}
    for word, coefficient in coefficients.items():
        operator = np.kron(np.kron(PAULIS[word[0]],PAULIS[word[1]]),PAULIS[word[2]])
        terms[word] = dict(coefficient=coefficient,
            commutator_by_vertex=[norm(comm(coefficient*operator,g)) for g in generators],
            violates_vertices=[name for name,g in zip(('L','R'),generators) if norm(comm(operator,g))>1])
    projected = None
    if microscopic_h is not None and embedding is not None:
        w = embedding
        dressed_generators = [w.conj().T@g@w for g in (gl,gr)]
        projected = {}
        for name, full_g, dressed_g in zip(('L','R'),(gl,gr),dressed_generators):
            lhs = w.conj().T@comm(microscopic_h,full_g)@w
            rhs = comm(h,dressed_g)
            projected[name] = dict(
                microscopic_commutator_norm=norm(comm(microscopic_h,full_g)),
                low_energy_projected_commutator_norm=norm(lhs),
                effective_with_projected_generator_norm=norm(rhs),
                projection_identity_residual=norm(lhs-rhs),
                low_energy_commutator_over_odd=norm(lhs)/abs(t_odd) if abs(t_odd)>1e-14 else None,
                generator_leakage_from_low_space=norm(full_g@w-w@dressed_g),
                projected_generator_involution_error=norm(dressed_g@dressed_g-np.eye(8)),
                projected_generator_matrix=matrix_json(dressed_g))
            projected[name]['fixed_N_low_energy_commutator_norms'] = {
                str(n): norm(lhs[np.ix_(indices,indices)])
                for n in range(3)
                for indices in [np.flatnonzero(np.diag(o['N'][:8,:8]).real==n)]}
    # Algebraic control: the inserted dressed hop is only a test operator.
    return dict(
        generators='G_L=(1-2*nL)*tau_x, G_R=(1-2*nR)*tau_x; mediator charge not assigned to either endpoint',
        effective_commutator_by_vertex={name:norm(comm(h,g)) for name,g in zip(('L','R'),generators)},
        effective_commutator_max=residual,
        effective_commutator_over_odd=residual/abs(t_odd) if abs(t_odd)>1e-14 else None,
        gauge_violating_part_norm=norm(violations),
        gauge_violating_part_over_odd=norm(violations)/abs(t_odd) if abs(t_odd)>1e-14 else None,
        complete_pauli_symmetry_audit=terms,
        low_energy_projection=projected,
        bare_unit_hop_commutator_max=max(norm(comm(bare, g)) for g in generators),
        dressed_unit_hop_commutator_max=max(norm(comm(dressed, g)) for g in generators),
        generator_involution_max=max(norm(g@g-np.eye(8)) for g in generators),
        generator_pair_commutator=norm(comm(*generators)))


def matrix_json(a):
    return dict(real=a.real.tolist(),imag=a.imag.tolist())


def power_fit(x, y, floor=1e-12):
    x, y = np.asarray(x), np.abs(np.asarray(y))
    if np.any(y <= floor):
        return dict(exponent=None, r_squared=None, reason="one or more values at/below fit floor")
    lx, ly = np.log(x), np.log(y)
    exponent, intercept = np.polyfit(lx, ly, 1)
    residual = float(np.sum((ly-(exponent*lx+intercept))**2))
    total = float(np.sum((ly-np.mean(ly))**2))
    return dict(exponent=float(exponent), r_squared=1-residual/total if total>1e-25 else None)
