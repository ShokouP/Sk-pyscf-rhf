"""Local closed-shell molecular DF-MP2 correlation energy from an XYZ file.
All methods accept the same canonical RHF input. The optional check recomputes
the reference post-HF energy independently and is not included in the speed.
"""
import os
for flag in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[flag]="1"
os.environ["CUDA_VISIBLE_DEVICES"]="-1"

import argparse,json,time,re,sys
from pathlib import Path
import numpy as np
from pyscf import gto,scf,lib
from sector import solve,direct,action,classify,atom_group,Reject

def load_xyz(file):
    data=Path(file).read_text(encoding="utf-8-sig").splitlines()
    if not data or not data[0].strip().isdigit():raise ValueError("first XYZ line must be the atom count")
    n=int(data[0].strip())
    if not n or len(data)<2+n or any(x.strip() for x in data[2+n:]):
        raise ValueError("expected exactly one XYZ frame with a comment line")
    geom=[]
    for i,line in enumerate(data[2:2+n]):
        fields=line.split()
        if len(fields)!=4 or not re.fullmatch("[A-Z][a-z]?",fields[0]):
            raise ValueError(f"bad element or coordinates at atom {i+1}")
        p=tuple(map(float,fields[1:]))
        if not np.isfinite(p).all():raise ValueError("non-finite coordinate")
        geom.append((fields[0],p))
    if len(set(t[1] for t in geom))!=n:raise ValueError("coincident atoms")
    return geom

def choose(mf):
    """Empirical size gate set after the example timings; not a guarantee."""
    if mf.mol.nao<36:return "direct"
    try:
        g,p=atom_group(mf.mol)
        a,s,_=action(mf.mol,g,p)
        classify(mf.mo_coeff,a,s,2e-12)
        if len(g)>1 and np.any(p!=np.arange(mf.mol.natm)):
            return "hybrid" if mf.mol.nao>=80 else "axis"
    except Reject:
        pass
    return "kinetic" if mf.mol.nao>=64 else "direct"

def evaluate(mf,auxbasis,method="auto"):
    winner=choose(mf) if method=="auto" else method
    if winner=="direct":return direct(mf,auxbasis)
    if winner=="numpy":return solve(mf,auxbasis)
    try:
        from packed import sum_packed
        from hybrid import hybrid
        from kinetic import kinetic
    except OSError:
        if method!="auto":raise RuntimeError("Run build.py first or use --method numpy") from None
        v=solve(mf,auxbasis)
        v.info["library"]="no compiled fold library; using NumPy and direct fallback"
        return v
    if winner=="axis":return solve(mf,auxbasis,summation=sum_packed)
    if winner=="hybrid":return hybrid(mf,auxbasis)
    if winner=="orbit":return hybrid(mf,auxbasis,blocks=False)
    if winner=="kinetic":return kinetic(mf,auxbasis)
    raise ValueError("unknown method")

def calculate(geom,basis="cc-pvdz",auxbasis=None,charge=0,symmetry=False,method="auto",check=False):
    auxbasis=auxbasis or basis+"-ri"
    lib.num_threads(1)
    m=gto.M(atom=geom,unit="Angstrom",basis=basis,charge=charge,spin=0,symmetry=symmetry,
            verbose=0,max_memory=650)
    if m.nelectron<=0 or m.nelectron%2 or m.nelectron>=2*m.nao:
        raise ValueError("requires even electron count and occupied and virtual orbitals")
    mf=scf.RHF(m);mf.chkfile=None
    mf.conv_tol=1e-12;mf.conv_tol_grad=5e-9;mf.max_cycle=90
    mf.kernel()
    if not mf.converged:raise ArithmeticError("RHF did not converge")
    if min(mf.mo_energy[mf.mo_occ==0])<=max(mf.mo_energy[mf.mo_occ==2]):raise ArithmeticError("nonpositive orbital gap")
    v=evaluate(mf,auxbasis,method)
    if not np.isfinite(v.vector()).all():raise ArithmeticError("non-finite output")
    out=dict(basis=basis,auxbasis=auxbasis,unit="Hartree",charge=charge,nao=m.nao,
             electrons=m.nelectron,requested=method,route=v.route,
             rhf=float(mf.e_tot),correlation=v.total,same_spin=v.ss,opposite_spin=v.os,
             total=float(mf.e_tot)+v.total)
    for key in ("reason","library","naux","computed_aux","aux_reps","group","estimate","coordinate_shift"):
        if key in v.info:out[key]=v.info[key]
    if "estimate" in out:out["estimate_scope"]="projection only, exact symmetry and exact arithmetic"
    if check:
        other=direct(mf,auxbasis)
        err=float(max(abs(v.vector()-other.vector())))
        if not np.isfinite(err) or err>1e-10:raise ArithmeticError(f"DF-MP2 direct cross-check failed: {err}")
        out["max_abs_vs_direct"]=err
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("xyz",help="single frame, angstrom")
    p.add_argument("--basis",default="cc-pvdz",choices=("cc-pvdz","cc-pvtz"))
    p.add_argument("--auxbasis",help="PySCF name, defaults to <basis>-ri")
    p.add_argument("--charge",type=int,default=0)
    p.add_argument("--method",choices=("auto","direct","axis","hybrid","orbit","kinetic","numpy"),default="auto")
    p.add_argument("--symmetry",choices=("D2h","D2","C2v","C2h","C1"),default=None,
                   help="optional known RHF subgroup compatible with the input coordinates")
    p.add_argument("--check",action="store_true",help="repeat the post-RHF calculation with direct PySCF")
    p.add_argument("--core",type=int,default=None,help="optional logical CPU affinity")
    args=p.parse_args()
    if args.core is not None:
        import psutil
        psutil.Process().cpu_affinity([args.core])
    out=calculate(load_xyz(args.xyz),args.basis,args.auxbasis,args.charge,args.symmetry or False,
                  args.method,args.check)
    print(json.dumps(out,indent=2,allow_nan=False))

if __name__=="__main__":main()
