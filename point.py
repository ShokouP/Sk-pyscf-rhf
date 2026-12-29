"""One molecular RHF or RHF + DF-MP2 energy, optionally verified on the input axes."""
from workflow import *
import argparse
def execute(a):
    init(a.core)
    group=a.symmetry or False
    if a.example:
        geom,g=SERIES[a.example]
        if not a.symmetry and not a.unlabelled:group=g
    elif a.complex:
        from interactions import CASES,fragments,PARTS
        case=CASES[a.complex]
        geom=fragments(case)[PARTS.index(a.fragment)]
        if not a.basis:a.basis=case["basis"]
    else:geom=load_xyz(a.xyz)
    basis=a.basis or ("cc-pvtz" if (a.example or "").startswith("ethane") else "cc-pvdz")
    if not (0<a.gtol<=5e-9) or not (0<=a.max_map_mb<=500):
        raise ValueError("gtol must be positive and at most 5e-9; choose map cap 0..500 MB")
    spec=dict(geom=geom,basis=basis,charge=a.charge,group=group,aux=a.auxbasis,gtol=a.gtol,post=not a.rhf_only)
    opts=dict(method=a.method,limit=int(a.max_map_mb*1e6),do_align=not a.no_align)
    if a.check:
        probe=molecule(geom,basis,group,a.charge)
        if probe.nao**4>530_000_000:
            raise ValueError("independent full-ERI check would exceed the local small-job budget")
        row,state=calculate(**spec,**opts,return_state=True)
        res=residual(state)
        del state
        ref,native_state=calculate(**spec,method="native",return_state=True)
        native_res=residual(native_state)
        del native_state
        err=errors(row,ref)
        acceptable=(max(err.values())<=1e-10 and all(r["grad"]<=a.gtol and
                    max(r[k] for k in ("energy","orth","count"))<=1e-10 for r in (res,native_res)))
        row["independent_check"]=dict(error=err,residual=res,reference={k:ref[k] for k in err},
                                 reference_residual=native_res,ok=acceptable)
    else:row=calculate(**spec,**opts)
    row.update(units=dict(energy="Hartree",time="s",length="bohr for internal displacements, angstrom for input"),
               gtol=a.gtol)
    return row

def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--xyz",help="one neutral closed-shell XYZ frame, angstrom; --charge overrides charge")
    g.add_argument("--example",choices=SERIES)
    g.add_argument("--complex",choices=["s66_0"+str(k) for k in range(1,6)])
    p.add_argument("--fragment",choices=["AB","A","B"],default="AB")
    p.add_argument("--basis",choices=["cc-pvdz","cc-pvtz"])
    p.add_argument("--auxbasis")
    p.add_argument("--charge",type=int,default=0)
    p.add_argument("--symmetry",choices=["D2h","C2v","C2h","D2","Cs","Ci","C2"])
    p.add_argument("--unlabelled",action="store_true",help="drop built-in initial subgroup label")
    p.add_argument("--no-align",action="store_true",help="skip frame recovery for unlabelled geometries")
    p.add_argument("--method",choices=METHODS,default="full")
    p.add_argument("--rhf-only",action="store_true")
    p.add_argument("--gtol",type=float,default=5e-9)
    p.add_argument("--max-map-mb",type=float,default=500)
    p.add_argument("--check",action="store_true")
    p.add_argument("--core",type=int,help="pin this process to a logical CPU")
    result=execute(p.parse_args())
    print(json.dumps(result,indent=2,allow_nan=False,default=builtin))
    if not result.get("independent_check",{}).get("ok",True):raise SystemExit(2)
if __name__=="__main__":main()
