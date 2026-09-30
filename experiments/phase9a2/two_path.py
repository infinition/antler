"""Independent Phase 9A.2 model. Does not import or mutate frozen Phase 9A."""
from functools import lru_cache
from itertools import product
import numpy as np

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1., -1.]).astype(complex)
PAULI = dict(zip("IXYZ", (I, X, Y, Z)))


def norm(a):
    return float(np.linalg.norm(a, 2))


def comm(a, b):
    return a@b-b@a


def herm(a):
    return (a+a.conj().T)/2


def matrix_json(a):
    return {"real": a.real.tolist(), "imag": a.imag.tolist()}


@lru_cache(None)
def operators():
    # index = 2*(nL+2*nR+4*nplus+8*nminus)+tau.
    annihilators = []
    for site in range(4):
        a = np.zeros((16, 16), complex)
        for mask in range(16):
            if mask & (1 << site):
                a[mask ^ (1 << site), mask] = 1
        annihilators.append(np.kron(a, I))
    bL, bR, mp, mm = annihilators
    nL, nR, np_, nm = [a.conj().T@a for a in annihilators]
    tx, ty, tz = [np.kron(np.eye(16), p) for p in (X, Y, Z)]
    exchange = np.zeros((32, 32), complex)
    for mask in range(16):
        swapped = (mask & 3) | (((mask >> 2) & 1) << 3) | (((mask >> 3) & 1) << 2)
        for tau in range(2):
            exchange[2*swapped+tau, 2*mask+tau] = 1
    ident = np.eye(32)
    gl, gr = (ident-2*nL)@tx, (ident-2*nR)@tx
    pm = (ident-2*np_)@(ident-2*nm)
    return dict(bL=bL,bR=bR,mp=mp,mm=mm,nL=nL,nR=nR,np=np_,nm=nm,
                N=nL+nR+np_+nm,tx=tx,ty=ty,tz=tz,E=exchange,
                GL=gl,GR=gr,extended_GL=gl@pm@exchange,extended_GR=gr@exchange)


def coupling_paths(p):
    v, r, a = p["v"], p["vR_over_vL"], p["minus_amplitude_ratio"]
    return [(v, r*v), (a*v, a*r*v*p["minus_right_phase"])]


def analytic_RG_limit(p):
    """Leading projected-bare-microscopic-G ratio, symmetric paths only.

    From [A,delta G^(2)] with the explicit SW generator; not a fit.
    Norm over the full P0 equals the N=1 block norm.
    """
    if (p["Delta_plus"]!=p["Delta_minus"] or p["lambda_plus"]!=-p["lambda_minus"]
            or p["minus_amplitude_ratio"]!=1 or p["minus_right_phase"]!=-1
            or p["lambda_plus"]==0 or p["v"]*p["vR_over_vL"]==0):
        return None
    delta,lam,omega=p["Delta_plus"],p["lambda_plus"],abs(p["Omega"])
    return 4*omega*(delta+2*omega)/(delta*delta-lam*lam)


def build(p):
    if not all(np.isfinite(x) for x in p.values()):
        raise ValueError("Finite numerical parameters required")
    o = operators()
    h0 = (p["Delta_plus"]*o["np"]+p["Delta_minus"]*o["nm"]
          +p["lambda_plus"]*o["np"]@o["tz"]
          +p["lambda_minus"]*o["nm"]@o["tz"]-p["Omega"]*o["tx"])
    gap0 = float(np.min(np.linalg.eigvalsh(h0[8:,8:]))-np.max(np.linalg.eigvalsh(h0[:8,:8])))
    if gap0 <= 0:
        raise ValueError("Mediator-empty sector is not below all occupied sectors")
    directed = np.zeros_like(h0)
    for (gL,gR), med in zip(coupling_paths(p),(o["mp"],o["mm"])):
        directed += -gL*o["bL"].conj().T@med-gR*o["bR"].conj().T@med
    v = directed+directed.conj().T
    return h0+v, h0, v, gap0


def analytic_sw(p):
    o = operators()
    result = -p["Omega"]*o["tx"]
    contributions = []
    for path,(gL,gR) in zip(("plus","minus"),coupling_paths(p)):
        delta, lam, omega = p["Delta_"+path],p["lambda_"+path],p["Omega"]
        d = delta**2-lam**2
        q = d**2-4*delta**2*omega**2
        if d <= 0 or q <= 0 or delta <= 0:
            raise ValueError("Outside positive SW window")
        k0 = -delta*(d-4*omega**2)/q
        kx, kz = 2*lam**2*omega/q, lam*d/q
        hop = gL*np.conj(gR)*o["bL"].conj().T@o["bR"]
        f = abs(gL)**2*o["nL"]+abs(gR)**2*o["nR"]+hop+hop.conj().T
        term = f@(k0*np.eye(32)+kx*o["tx"]+kz*o["tz"])
        result = result+term
        contributions.append(term[:8,:8])
    return result[:8,:8], contributions


def numerical_sw(h0, v):
    # Denominators strictly from H0; V_QQ is NOT inserted into C.
    a,c,b = h0[:8,:8],h0[8:,8:],v[:8,8:]
    ea,ua = np.linalg.eigh(a)
    ec,uc = np.linalg.eigh(c)
    denominators = ea[:,None]-ec[None,:]
    if np.min(np.abs(denominators)) < 1e-12:
        raise ValueError("Resonant SW")
    s = ua@((ua.conj().T@b@uc)/denominators)@uc.conj().T
    return a+herm(s@b.conj().T),s,norm(a@s-s@c-b)


def exact_downfold(h):
    e,psi = np.linalg.eigh(h)
    low = psi[:,:8]
    u,s,vh = np.linalg.svd(low[:8])
    if min(s)<0.5 or e[8]-e[7]<=0:
        raise ValueError("Low subspace not isolated or not attached to P0")
    w = low@(u@vh).conj().T
    effective = herm(w.conj().T@h@w)
    a,b,c = h[:8,:8],h[:8,8:],h[8:,8:]
    residuals = []
    for j,energy in enumerate(e[:8]):
        q = low[:8,j]
        schur = a+b@np.linalg.solve(energy*np.eye(24)-c,b.conj().T)
        residuals.append(float(np.linalg.norm((schur-energy*np.eye(8))@q)/np.linalg.norm(q)))
    return effective,w,dict(eigenvalues=e.tolist(),low_eigenvalues=e[:8].tolist(),
        gap=float(e[8]-e[7]),projection_singular_values=s.tolist(),
        reconstruction_error=float(np.max(np.abs(np.linalg.eigvalsh(effective)-e[:8]))),
        intertwining_error=norm(h@w-w@effective),isometry_error=norm(w.conj().T@w-np.eye(8)),
        polar_frame_error=norm(w[:8]-w[:8].conj().T),
        schur_eigenpair_error=max(residuals))


@lru_cache(None)
def pauli_operators():
    return {"".join(w):np.kron(np.kron(PAULI[w[0]],PAULI[w[1]]),PAULI[w[2]])
            for w in product("IXYZ",repeat=3)}


def decompose(h):
    coeff = {w:float((np.trace(p@h)/8).real) for w,p in pauli_operators().items()}
    reconstructed = sum(coeff[w]*p for w,p in pauli_operators().items())
    return coeff,norm(h-reconstructed)


def observables(h):
    # H(L,R)=-sum_a t_a tau_a. Density coefficients subtract vacuum field.
    hop = {a:complex(-np.trace(p@h[2:4,4:6])/2) for a,p in PAULI.items()}
    onsite = {}
    for site, sl in (("L",slice(2,4)),("R",slice(4,6))):
        block = h[sl,sl]-h[:2,:2]
        onsite[site] = {a:float((np.trace(p@block)/2).real) for a,p in PAULI.items()}
    return dict(hopping={a:{"real":float(z.real),"imag":float(z.imag)} for a,z in hop.items()},
                t_odd_abs=abs(hop["Z"]),t_even_abs=abs(hop["I"]),onsite=onsite,
                mu_odd_max=max(abs(onsite[site]["Z"]) for site in onsite))


def symmetry(h,h0,effective,w,sw,s,signal,signal_floor=1e-10):
    o = operators()
    a = h0[:8,:8]
    sw_signal=observables(sw)["t_odd_abs"]
    output = {}
    for name in ("GL","GR"):
        g = o[name]
        gp,gq = g[:8,:8],g[8:,8:]
        projected_g = w.conj().T@g@w
        projected_comm = w.conj().T@comm(h,g)@w
        generator_correction = -.5*(s@s.conj().T@gp+gp@s@s.conj().T)+s@gq@s.conj().T
        # S_full=[[0,s],[-s^dag,0]] obeys V_off+[S_full,H0]=0.
        # P exp(S_full) G exp(-S_full) P through O(v^2), no fitted terms.
        sw_dressed_g = gp+generator_correction
        comm_order2 = comm(a,generator_correction)+comm(sw-a,gp)
        bare_error = norm(comm(effective,gp))
        sw_dressed_error = norm(comm(effective,sw_dressed_g))
        low_charge = np.diag(o["N"][:8,:8]).real
        output[name] = dict(
            effective_bare_commutator=bare_error,
            epsilon_bare_over_odd=bare_error/signal if signal>signal_floor else None,
            epsilon_SW_dressed=sw_dressed_error,
            epsilon_SW_dressed_over_odd=sw_dressed_error/signal if signal>signal_floor else None,
            epsilon_SW_consistent=norm(comm(sw,sw_dressed_g)),
            SW_generator_vs_exact_error=norm(projected_g-sw_dressed_g),
            SW_generator_matrix=matrix_json(sw_dressed_g),
            exact_dressed_generator_matrix=matrix_json(projected_g),
            projected_commutator=norm(projected_comm),
            RG=norm(projected_comm)/signal if signal>signal_floor else None,
            projected_identity_error=norm(projected_comm-comm(effective,projected_g)),
            projected_generator_involution_error=norm(projected_g@projected_g-np.eye(8)),
            generator_leakage=norm(g@w-w@projected_g),
            projected_commutator_order2_prediction=norm(comm_order2),
            RG_asymptotic_SW2=norm(comm_order2)/sw_signal if sw_signal>signal_floor else None,
            projected_commutator_order2_error=norm(projected_comm-comm_order2),
            projected_by_N={str(n):norm(projected_comm[np.ix_(ix,ix)])
                for n in (0,1,2) for ix in [np.flatnonzero(low_charge==n)]},
            microscopic_commutator=norm(comm(h,g)))
    extended = {}
    for name in ("extended_GL","extended_GR"):
        g = o[name]
        extended[name] = dict(full_commutator=norm(comm(h,g)),
            projected_commutator=norm(w.conj().T@comm(h,g)@w),
            involution=norm(g@g-np.eye(32)),hermiticity=norm(g-g.conj().T))
    charge_parity = np.diag((-1.)**np.diag(o["N"]).real)
    extended["product_charge_parity_error"] = norm(o["extended_GL"]@o["extended_GR"]-charge_parity)
    extended["mutual_commutator"] = norm(comm(o["extended_GL"],o["extended_GR"]))
    gL,gR = o["GL"][:8,:8],o["GR"][:8,:8]
    joint = gL@gR
    invariant = (effective+gL@effective@gL+gR@effective@gR+joint@effective@joint)/4
    return dict(principal=output,
        projected_max=max(x["projected_commutator"] for x in output.values()),
        RG_max=max(x["RG"] for x in output.values()) if signal>signal_floor else None,
        order2_projected_max=max(x["projected_commutator_order2_prediction"] for x in output.values()),
        gauge_violating_effective_norm=norm(effective-invariant),extended=extended,
        exchange_only_commutator=norm(comm(h,o["E"])),
        exchange_involution_error=norm(o["E"]@o["E"]-np.eye(32)),
        exchange_swaps_mediators_error=norm(o["E"]@o["np"]@o["E"]-o["nm"]))


def combined_symmetry(h,effective,w):
    """C=(-1)^nR tau_x E, tested as a full 32D permutation/sign matrix."""
    o=operators()
    c=o["extended_GR"]
    c0=c[:8,:8]
    coeff,_=decompose(effective)
    parities={word:int(round(float((np.trace(p@c0@p@c0.conj().T)/8).real)))
              for word,p in pauli_operators().items()}
    forbidden=sum(coeff[word]*p for word,p in pauli_operators().items() if parities[word]==-1)
    hop=(o["bL"].conj().T@o["bR"]+o["bR"].conj().T@o["bL"])[:8,:8]
    separate={"T":hop,"tau_z_nL":(o["tz"]@o["nL"])[:8,:8],
              "tau_z_nR":(o["tz"]@o["nR"])[:8,:8],"tau_z_T":o["tz"][:8,:8]@hop}
    return dict(definition="C=(-1)^nR*tau_x*E; C0=Z_R I_L X_tau",
        matrix=matrix_json(c),low_matrix=matrix_json(c0),
        unitarity=norm(c.conj().T@c-np.eye(32)),involution=norm(c@c-np.eye(32)),
        full_commutator=norm(comm(h,c)),
        actions=dict(mplus_to_mminus=norm(c@o["mp"]@c.conj().T-o["mm"]),
            tau_z_flip=norm(c@o["tz"]@c.conj().T+o["tz"]),
            bR_sign_flip=norm(c@o["bR"]@c.conj().T+o["bR"]),
            bL_unchanged=norm(c@o["bL"]@c.conj().T-o["bL"])),
        canonical_equivariance=norm(c@w-w@c0),
        effective_commutator=norm(comm(effective,c0)),
        pauli_parities=parities,
        forbidden_max_coefficient=max(abs(coeff[word]) for word in coeff if parities[word]==-1),
        forbidden_operator_norm=norm(forbidden),
        named_operator_selection={name:dict(even_residual=norm(c0@op@c0-op),
            odd_residual=norm(c0@op@c0+op)) for name,op in separate.items()})


def measure(p,include_matrices=False):
    h,h0,v,gap0 = build(p)
    analytical,path_terms = analytic_sw(p)
    sw,s,sylvester = numerical_sw(h0,v)
    exact,w,spectral = exact_downfold(h)
    o = operators()
    exact_coeff,exact_res = decompose(exact)
    sw_coeff,sw_res = decompose(sw)
    induced_coeff,_ = decompose(exact-h0[:8,:8])
    obs = observables(exact)
    row = dict(parameters=p,basis_dimensions=dict(full=32,bare_low=8),
        analytic_RG_limit=analytic_RG_limit(p),
        eigenvalues=spectral,unperturbed_gap=gap0,
        exact=obs,SW=observables(sw),SW_paths=[observables(t) for t in path_terms],
        diagnostics=dict(analytic_SW_error=norm(analytical-sw),
            SW_error=norm(exact-sw),
            SW_spectral_error=float(np.max(np.abs(np.linalg.eigvalsh(sw)-np.array(spectral["low_eigenvalues"])))),
            sylvester_error=sylvester,pauli_error=max(exact_res,sw_res),
            hermiticity=norm(h-h.conj().T),N_commutator=norm(comm(h,o["N"])),
            neutral_charge=max(norm(comm(o[k],o["N"])) for k in ("tx","ty","tz")),
            charge_intertwining=norm(o["N"]@w-w@o["N"][:8,:8])),
        pauli=dict(exact=exact_coeff,SW=sw_coeff,induced=induced_coeff),
        symmetry=symmetry(h,h0,exact,w,sw,s,obs["t_odd_abs"]),
        combined_C=combined_symmetry(h,exact,w),
        by_N={str(n):dict(dimension=len(ix),eigenvalues=np.linalg.eigvalsh(h[np.ix_(ix,ix)]).tolist())
              for n in range(5) for ix in [np.flatnonzero(np.diag(o["N"]).real==n)]})
    if include_matrices:
        row["matrices"] = dict(H=matrix_json(h),H_SW=matrix_json(sw),
                               H_eff=matrix_json(exact),W=matrix_json(w))
    return row


def fit_power(x,y,floor=1e-12):
    x,y = np.array(x),np.abs(np.array(y))
    if np.all(y<=floor):
        return dict(exponent=None,status="BELOW_NUMERICAL_FLOOR",max_value=float(max(y)))
    if np.any(y<=floor):
        return dict(exponent=None,status="MIXED_RESOLUTION")
    lx,ly=np.log(x),np.log(y)
    slope,intercept=np.polyfit(lx,ly,1)
    residual=float(np.sum((ly-slope*lx-intercept)**2))
    variance=float(np.sum((ly-np.mean(ly))**2))
    return dict(exponent=float(slope),status="RESOLVED",
                r_squared=1-residual/variance if variance>1e-25 else None)
