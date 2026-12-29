"""One from-scratch closed-shell molecular calculation including all operator setup."""
from pathlib import Path
from time import perf_counter,process_time
import os,sys,json,tempfile
for flag in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[flag]="1"
os.environ["CUDA_VISIBLE_DEVICES"]="-1"
ROOT=Path(__file__).resolve().parent
WORK=ROOT/"work"
POST=ROOT/"post"
sys.path.insert(1,str(POST))
import numpy as np
from pyscf import scf,gto,lib
import psutil
from channels import choose,Reject
from engine import Map
from dense import quotient
from energy import evaluate,load_xyz
from frame import align

SERIES=json.loads((ROOT/"series.json").read_text(encoding="utf8"))
METHODS=("native","old","plain","axis","order","size","atg","full","largest","canonical","compact")
FIELDS=("rhf","corr","os","ss","total")
def init(core=None):
    lib.num_threads(1)
    WORK.mkdir(exist_ok=True)
    tempfile.tempdir=str(WORK)
    lib.param.TMPDIR=str(WORK)
    p=psutil.Process()
    if core is not None:
        p.cpu_affinity([core])
        if lib.num_threads()!=1 or p.cpu_affinity()!=[core]:raise RuntimeError("thread/CPU pin failed")
    return p

def molecule(geom,basis,group=False,charge=0):
    m=gto.M(atom=geom,basis=basis,unit="Angstrom",charge=charge,spin=0,
            symmetry=group,verbose=0,max_memory=650)
    if not (0<m.nelectron<2*m.nao) or m.nelectron%2:raise ValueError("closed shell only")
    # Match in-core four-center PySCF even when RSS varies by platform and call order.
    if m.nao**4<=530_000_000:m.incore_anyway=True
    return m

def scf_object(m,gtol):
    mf=scf.RHF(m);mf.chkfile=None
    mf.conv_tol=1e-12;mf.conv_tol_grad=gtol;mf.max_cycle=90
    return mf

def select(m,mode,do_align=True):
    b=m;rotation=None;frame=None
    g,gs=choose(m,mode)
    if do_align and not m.symmetry and g.order==1 and mode!="plain":
        try:
            v,A,_,_,diag=align(m,np.eye(m.nao))
            gv,other=choose(v,mode)
            if gv.order>1:
                g,gs=gv,other
                b,rotation,frame=v,A,diag
        except Reject:pass
    report=dict(group=g.summary(),choices=[x.summary() for x in gs],frame=frame)
    return b,rotation,g,report

def single(m,mode,gtol,limit,detail,do_align=True):
    t=perf_counter()
    b=m;rot=None
    if mode!="native":
        local={"full":"atg","largest":"order","compact":"atg"}.get(mode,mode)
        b,rot,g,report=select(m,local,do_align)
        outer=None
        if mode in ("full","largest","compact"):
            try:
                outer=quotient(b,g,metric=mode!="largest")
                report.update(outer=outer.info)
            except Reject as e:
                report.update(local_reason=str(e))
        detail.update(report,selection=perf_counter()-t)
        op=Map(b,g,limit=limit,outer=outer)
        if mode=="compact" and outer is not None:
            from compact import Compact
            try:
                r=outer.info["dimension"]
                if op.ap.nbytes+4*r*(r+1)>limit:raise Reject("two concurrent maps exceed byte budget")
                op=Compact(op)
                outer=None
            except Reject as e:detail.update(compact_reason=str(e))
        detail["map"]=op.info
    mf=scf_object(b,gtol)
    if mode!="native":mf.get_veff=op.veff
    u=perf_counter()
    try:mf.kernel()
    finally:mf.__dict__.pop("get_veff",None)
    detail.update(scf_kernel=perf_counter()-u,cycles=int(mf.cycles),in_core=mf._eri is not None)
    if not mf.converged:raise Reject("no RHF convergence")
    gap=float(min(mf.mo_energy[mf.mo_occ==0])-max(mf.mo_energy[mf.mo_occ==2]))
    if not gap>0:raise Reject("non-positive HOMO-LUMO gap")
    detail.update(gap=gap)
    return mf,rot

def calculate(geom,basis="cc-pvdz",group=False,method="full",charge=0,aux=None,gtol=5e-9,
              limit=500_000_000,do_align=True,post=True,return_state=False):
    if method not in METHODS:raise ValueError(method)
    cpu0=process_time()
    start=perf_counter()
    m=molecule(geom,basis,group,charge)
    aux=aux or basis+"-ri"
    init_elapsed=perf_counter()-start
    detail={};fallback=None
    mode="native" if method in ("native","old") else "full" if method=="canonical" else method
    try:mf,R=single(m,mode,gtol,limit,detail,do_align)
    except Reject as e:
        if mode=="native":raise
        fallback=dict(reason=str(e),attempt=detail,elapsed=perf_counter()-start)
        detail={}
        mf,R=single(m,"native",gtol,limit,detail)
    hf_time=perf_counter()-start
    energies=dict(rhf=float(mf.e_tot))
    route=None
    if post:
        v=evaluate(mf,aux,"direct" if method in ("native","canonical") else "auto")
        route=v.route
        energies.update(corr=v.total,os=v.os,ss=v.ss,total=energies["rhf"]+v.total)
    if not np.isfinite(list(energies.values())).all():raise ArithmeticError("invalid energy")
    if return_state:
        state=(mf,R,m)
    else:
        del mf
    wall=perf_counter()-start
    row=dict(method=method,basis=basis,aux=aux if post else None,charge=charge,symmetry=group,
             nao=m.nao,electrons=int(m.nelectron),wall=wall,cpu=process_time()-cpu0,
             molecule=init_elapsed,hf_time=hf_time,post_time=wall-hf_time,
             post=route,detail=detail,fallback=fallback,**energies)
    return (row,state) if return_state else row

def run(name,bas="cc-pvdz",method="full",**kwargs):
    geom,group=SERIES[name]
    return calculate(geom,bas,group,method,**kwargs)

def errors(row,ref):
    return {x:abs(row[x]-ref[x]) for x in FIELDS if x in ref}

def residual(state,eri=None):
    """Full Fock on caller's coordinates and original basis; outside production timing."""
    mf,R,m=state
    C=np.asarray(mf.mo_coeff)
    if R is not None:C=R.T@C
    D=scf.hf.make_rdm1(C,mf.mo_occ)
    S=m.intor_symmetric("int1e_ovlp")
    H=scf.hf.get_hcore(m)
    if eri is None:
        eri=mf._eri if R is None and mf._eri is not None else m.intor("int2e",aosym="s8")
    j,k=scf.hf.dot_eri_dm(eri,D,hermi=1)
    V=j-.5*k
    F=H+V
    grad=scf.hf.get_grad(C,mf.mo_occ,F)
    return dict(grad=float(np.linalg.norm(grad)),orth=float(np.max(np.abs(C.T@S@C-np.eye(C.shape[1])))),
                energy=float(abs(m.energy_nuc()+np.einsum("ij,ji",H+.5*V,D)-mf.e_tot)),
                count=float(abs(np.einsum("ij,ji",S,D)-m.nelectron)))

def builtin(a):
    if isinstance(a,np.generic):return a.item()
    raise TypeError(type(a))
