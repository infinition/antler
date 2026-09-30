"""Registered Phase 9A.2 preflight, then convergence and negative controls."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import numpy as np

from two_path import measure,fit_power,pauli_operators,operators,comm,norm

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
OUT=ROOT/"results"/"phase9a2"


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,text=True,stderr=subprocess.DEVNULL).strip()


def provenance():
    paths=list(HERE.glob("*.py"))+[HERE/"contract.json",ROOT/"docs/research/phase9a2/DERIVATION.md"]
    frozen=json.loads((HERE/"contract.json").read_text())["frozen_phase9A_git_blobs"]
    frozen_checks={}
    for path,expected in frozen.items():
        data=(ROOT/path).read_bytes().replace(b"\r\n",b"\n")
        blob=hashlib.sha1(("blob "+str(len(data))+"\0").encode()+data).hexdigest()
        frozen_checks[path]=blob==expected
    return dict(git_commit=git("rev-parse","HEAD"),git_branch=git("branch","--show-current"),
        working_tree=git("status","--porcelain","--untracked-files=all"),
        source_sha256={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        python=platform.python_version(),numpy=np.__version__,
        frozen_phase9A_blob_checks=frozen_checks,frozen_phase9A_unchanged=all(frozen_checks.values()))


def parameters(contract,v,omega,override=None):
    p=dict(contract["parameters"])
    del p["Omega_values"]
    p.update(v=v,Omega=omega)
    p.update(override or {})
    return p


def numerical_checks(row,tol):
    d,e=row["diagnostics"],row["eigenvalues"]
    return dict(
        analytical_SW=d["analytic_SW_error"]<tol["algebra"],
        algebra=max(d[k] for k in ("hermiticity","N_commutator","neutral_charge"))<tol["algebra"],
        independent_SW_equation=d["sylvester_error"]<tol["algebra"],
        exact_downfold=max(e[k] for k in ("reconstruction_error","intertwining_error","isometry_error","polar_frame_error","schur_eigenpair_error"))<tol["reconstruction"],
        projection_condition=min(e["projection_singular_values"])>tol["projection_min"],
        complete_pauli_and_charge=max(d["pauli_error"],d["charge_intertwining"])<tol["reconstruction"],
        projected_identity=max(x["projected_identity_error"] for x in row["symmetry"]["principal"].values())<tol["reconstruction"],
        analytical_RG_coefficient=(row["analytic_RG_limit"] is None or max(abs(x["RG_asymptotic_SW2"]-row["analytic_RG_limit"]) for x in row["symmetry"]["principal"].values())<tol["reconstruction"]))


def save(name,payload):
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/name).write_text(json.dumps(payload,indent=2,allow_nan=False)+"\n",encoding="utf-8")


def preflight(contract):
    rows=[]
    ratios=[]
    for omega in contract["parameters"]["Omega_values"]:
        batch=[measure(parameters(contract,v,omega),include_matrices=True) for v in contract["preflight_v"]]
        for row in batch:
            row["numerical_checks"]=numerical_checks(row,contract["tolerances"])
        ratios.append(dict(Omega=omega,SW_error_ratio=batch[0]["diagnostics"]["SW_error"]/batch[1]["diagnostics"]["SW_error"]))
        rows.extend(batch)
    low,high=contract["tolerances"]["preflight_error_ratio"]
    source=provenance()
    passed=source["frozen_phase9A_unchanged"] and all(all(r["numerical_checks"].values()) for r in rows) and all(low<x["SW_error_ratio"]<high for x in ratios)
    output=dict(stage="preflight",provenance=source,contract=contract,cases=rows,
                SW_error_ratios=ratios,pass_fail={"analytic_exact_SW_agreement":passed},
                decision="ALLOW_REGISTERED_CONVERGENCE_ONLY" if passed else "STOP_NUMERICAL_PREFLIGHT")
    save("preflight.json",output)
    return output


def fits(rows,contract):
    tail=rows[-contract["fit_tail_points"]:]
    x=[r["parameters"]["v"] for r in tail]
    floor=contract["tolerances"]["fit_floor"]
    values=dict(odd=[r["exact"]["t_odd_abs"] for r in tail],
        even=[r["exact"]["t_even_abs"] for r in tail],
        onsite_odd_L=[abs(r["exact"]["onsite"]["L"]["Z"]) for r in tail],
        onsite_odd_R=[abs(r["exact"]["onsite"]["R"]["Z"]) for r in tail],
        projected_commutator=[r["symmetry"]["projected_max"] for r in tail],
        SW_error=[r["diagnostics"]["SW_error"] for r in tail])
    for generator in ("GL","GR"):
        for label,key in (("epsilon_bare","effective_bare_commutator"),
                          ("epsilon_SW_dressed","epsilon_SW_dressed"),
                          ("epsilon_exact_dressed","projected_commutator"),
                          ("SW_generator_error","SW_generator_vs_exact_error")):
            values[label+"_"+generator]=[r["symmetry"]["principal"][generator][key] for r in tail]
    answer={name:fit_power(x,y,floor) for name,y in values.items()}
    rg=[r["symmetry"]["RG_max"] for r in tail]
    answer["RG"]=fit_power(x,rg,floor) if all(r is not None for r in rg) else {"exponent":None,"status":"NO_ODD_SIGNAL"}
    for generator in ("GL","GR"):
        for label,key in (("bare_ratio","epsilon_bare_over_odd"),("SW_dressed_ratio","epsilon_SW_dressed_over_odd")):
            y=[r["symmetry"]["principal"][generator][key] for r in tail]
            numerator=answer[("epsilon_bare_" if label=="bare_ratio" else "epsilon_SW_dressed_")+generator]
            if any(v is None for v in y):
                ratio_fit={"exponent":None,"status":"NO_ODD_SIGNAL"}
            elif numerator["status"]!="RESOLVED":
                ratio_fit={"exponent":None,"status":"NUMERATOR_BELOW_RESOLUTION",
                           "numerical_resolution_over_signal":[floor/r["exact"]["t_odd_abs"] for r in tail]}
            else:
                ratio_fit=fit_power(x,y,floor)
            answer[label+"_"+generator]=ratio_fit
    answer["all_induced_pauli"]={word:fit_power(x,[r["pauli"]["induced"][word] for r in tail],floor) for word in pauli_operators()}
    answer["fit_v_values"]=x
    return answer


def in_range(f,bounds):
    return f["exponent"] is not None and bounds[0]<=f["exponent"]<=bounds[1]


def order4_or_smaller(f,tol):
    return f["status"]=="BELOW_NUMERICAL_FLOOR" or (f["exponent"] is not None and f["exponent"]>=tol["order4"][0])


def classify(rows,f,contract):
    tol=contract["tolerances"]
    numerical=all(all(r["numerical_checks"].values()) for r in rows)
    checks=dict(numerical_validation=numerical,odd_order2=in_range(f["odd"],tol["order2"]),
        even_suppressed=order4_or_smaller(f["even"],tol),
        onsite_odd_L_suppressed=order4_or_smaller(f["onsite_odd_L"],tol),
        onsite_odd_R_suppressed=order4_or_smaller(f["onsite_odd_R"],tol),
        projected_commutator_order4=order4_or_smaller(f["projected_commutator"],tol),
        RG_decays=in_range(f["RG"],tol["RG_order2"]),
        final_RG_below_limit=(rows[-1]["symmetry"]["RG_max"] is not None and rows[-1]["symmetry"]["RG_max"]<tol["smallest_v_RG_max"]))
    # No power exponent is fabricated for values unresolved at machine precision.
    if all(checks.values()):
        status="PASS_LOCAL_REGISTERED_TEST"
    elif f["odd"]["status"]=="BELOW_NUMERICAL_FLOOR":
        status="NO_RESOLVED_ODD_SIGNAL"
    elif f["projected_commutator"]["status"]=="RESOLVED" and f["RG"]["status"]=="RESOLVED":
        status="FAIL_LOCAL_ASYMPTOTIC_TEST"
    else:
        status="FAIL_OR_UNRESOLVED_LOCAL_REGISTERED_TEST"
    return dict(checks=checks,asymptotic_gate=status)


def full(contract,pre):
    series={}
    for label,override in [("symmetric",{})]+list(contract["controls"].items()):
        for omega in contract["parameters"]["Omega_values"]:
            rows=[measure(parameters(contract,v,omega,override)) for v in contract["convergence_v"]]
            for r in rows:
                r["numerical_checks"]=numerical_checks(r,contract["tolerances"])
            f=fits(rows,contract)
            series[label+"__Omega_"+str(omega)]=dict(label=label,Omega=omega,cases=rows,fits=f,
                                                    decision=classify(rows,f,contract))
    tests={}
    for omega in contract["parameters"]["Omega_values"]:
        suffix="__Omega_"+str(omega)
        get=lambda label:series[label+suffix]
        base=get("symmetric")
        ext=lambda r:max(r["symmetry"]["extended"][k]["full_commutator"] for k in ("extended_GL","extended_GR"))
        tests["combined_exchange_exact_"+str(omega)]=all(ext(r)<1e-12 for r in base["cases"])
        tests["C_matrix_actions_"+str(omega)]=all(max(r["combined_C"]["actions"].values())<1e-12 for r in base["cases"])
        tests["C_selection_beyond_SW_"+str(omega)]=all(max(r["combined_C"][k] for k in ("forbidden_operator_norm","canonical_equivariance","effective_commutator"))<1e-11 for r in base["cases"])
        tests["pure_exchange_not_symmetry_"+str(omega)]=all(r["symmetry"]["exchange_only_commutator"]>0.1 for r in base["cases"])
        tests["lambda_zero_no_signal_"+str(omega)]=all(r["exact"]["t_odd_abs"]<1e-12 and r["symmetry"]["RG_max"] is None for r in get("lambda_zero")["cases"])
        for label in ("phase_removed","unequal_amplitudes","asymmetric_detuning","exchange_broken_same_lambda"):
            control=get(label)
            tests[label+"_detects_broken_symmetry_"+str(omega)]=all(ext(r)>1e-5 for r in control["cases"])
            if label in ("unequal_amplitudes","asymmetric_detuning"):
                tests[label+"_order2_contamination_"+str(omega)]=in_range(control["fits"]["even"],contract["tolerances"]["order2"]) and in_range(control["fits"]["onsite_odd_L"],contract["tolerances"]["order2"])
            elif label=="phase_removed":
                tests[label+"_restores_even_hop_"+str(omega)]=in_range(control["fits"]["even"],contract["tolerances"]["order2"])
            else:
                tests[label+"_restores_odd_onsite_"+str(omega)]=in_range(control["fits"]["onsite_odd_L"],contract["tolerances"]["order2"])
    o=operators()
    pauli_symmetry={word:{name:norm(comm(p,o[name][:8,:8])) for name in ("GL","GR")} for word,p in pauli_operators().items()}
    numerical=all(s["decision"]["checks"]["numerical_validation"] for s in series.values())
    summary={key:value["decision"] for key,value in series.items() if value["label"]=="symmetric"}
    out=dict(stage="registered_convergence_after_passed_preflight",provenance=provenance(),
        preflight_pass=pre["pass_fail"],contract=contract,series=series,
        complete_pauli_symmetry=pauli_symmetry,negative_and_exchange_controls=tests,
        numerical_pass=numerical,controls_pass=all(tests.values()),symmetric_decisions=summary,
        next_action="STOP_AT_LOCAL_AUDIT_REVIEW_NO_LATTICE_NO_9B",
        claim_boundary=contract["scope"])
    save("two_path_audit.json",out)
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--stage",choices=("preflight","full"),default="full")
    args=parser.parse_args()
    contract=json.loads((HERE/"contract.json").read_text(encoding="utf-8"))
    pre=preflight(contract)
    print(json.dumps({"preflight":pre["pass_fail"],"error_ratios":pre["SW_error_ratios"]},indent=2))
    if not pre["pass_fail"]["analytic_exact_SW_agreement"]:
        return 1
    if args.stage=="preflight":
        return 0
    out=full(contract,pre)
    print(json.dumps({"numerical_pass":out["numerical_pass"],"controls_pass":out["controls_pass"],
                      "symmetric_decisions":out["symmetric_decisions"]},indent=2))
    return 0 if out["numerical_pass"] and out["controls_pass"] else 1


if __name__=="__main__":
    sys.exit(main())
