"""Exact reuse of an unchanged leading block in a fixed-centre scan."""
from workflow import *
from engine import _cint,_maxsize,ptr,I
from channels import Coordinates,Op,ordinary_group
from rotations import shells
from pyscf.gto import moleintor as mi
import ctypes as ct

LIBPATH=WORK/("prefix.dll" if os.name=="nt" else "prefix.so")
_refresh=ct.CDLL(str(LIBPATH)).refresh
_refresh.argtypes=[ptr,ptr,ptr,I,ptr,I,ptr,ptr,I,I,I,I,ptr,ptr,ptr,ptr,ptr,ptr,ptr]
_refresh.restype=I
ARMS=("native","fresh","carry_eri","carry_map")
EXAMPLES=("ring_H","donor_H","translate")
def pairs(n):return n*(n+1)//2

def frames_for(name):
    if name=="ring_H":
        base=SERIES["distorted_benzene"][0]
        s=[i for i,(a,_) in enumerate(base) if a=="H"][-1]
        C=[i for i,(a,_) in enumerate(base) if a=="C"]
        x=np.array([r for _,r in base],float)
        v=x[s]-x[min(C,key=lambda i:np.linalg.norm(x[s]-x[i]))]
        move=[s];basis="cc-pvdz"
    else:
        if name not in EXAMPLES:raise ValueError(name)
        base=json.loads((ROOT/"s66.json").read_text(encoding="utf8"))["cases"]["s66_01"]["geometry"]
        x=np.array([r for _,r in base],float)
        move=[2] if name=="donor_H" else [3,4,5]
        v=x[3]-x[0];basis="cc-pvtz"
    steps=[-.04,0.,.04] if name!="translate" else [-.10,0.,.10]
    frames=[]
    for d in steps:
        y=x.copy();y[move]+=d*v/np.linalg.norm(v)
        frames.append([(a,list(z)) for (a,_),z in zip(base,y)])
    return frames,basis,steps

def plan(frames):
    """Require exact equality of fixed coordinates. Reorder all arms identically."""
    if len(frames)<2:raise ValueError("give at least two frames")
    symbols=[a for a,_ in frames[0]]
    if any([a for a,_ in f]!=symbols for f in frames):raise ValueError("atom labels or order changed")
    X=np.asarray([[p for a,p in f] for f in frames],float)
    if X.shape!=(len(frames),len(symbols),3) or not np.isfinite(X).all():
        raise ValueError("coordinates")
    fixed=np.all(X==X[0],axis=(0,2))
    idx=np.argsort(~fixed,kind="stable").tolist()
    n=int(fixed.sum())
    if n==len(symbols):raise ValueError("no moving centres")
    return [[f[i] for i in idx] for f in frames],idx,n

class Prefix(Map):
    def __init__(self,raw,carry):
        self.raw=raw;self.carry=carry
        self.ap=None;self.defect=2e-9;self.outer=None
    def update(self,m,nfixed,limit=500_000_000):
        t=perf_counter()
        sl,signatures,_=shells(m)
        ns,n=m.nbas,m.nao
        if m.symmetry or m.cart or m.has_ecp() or not (0<=nfixed<m.natm and ns<=512 and n<=244):
            raise Reject("unsupported input")
        ns0,n0=map(int,sl[nfixed,[0,2]])
        r=pairs(n);r0=pairs(n0)
        if pairs(r)*8>limit:raise Reject("packed size limit")
        identity=(ns,n,nfixed,ns0,n0,signatures,m.atom_coords()[:nfixed].tobytes(),
                  m.atom_charges().tobytes())
        keep=self.carry and self.ap is not None
        if keep and self.identity!=identity:raise Reject("changed fixed basis or geometry")
        if not keep:
            self.identity=identity
            unit=Op((1,1,1),False,np.arange(m.natm),np.arange(ns),np.arange(n),np.ones(n,np.int32))
            self.g=ordinary_group("identity",[unit])
            self.c=Coordinates(self.g)
            self.ap=None
            self.ap=np.zeros(pairs(r))
            self.traces=np.zeros(2)
        else:self.ap[pairs(r0):].fill(0.)
        atm=np.ascontiguousarray(m._atm,np.int32)
        bas=np.ascontiguousarray(m._bas,np.int32)
        env=np.ascontiguousarray(m._env,np.float64)
        loc=np.ascontiguousarray(m.ao_loc_nr(),np.int32)
        if loc[ns0]!=n0:raise Reject("shell boundary")
        args=[atm.ctypes.data,len(atm),bas.ctypes.data,ns,env.ctypes.data]
        opt=mi.make_cintopt(atm,bas,env,"int2e_sph")
        sections=np.asarray([0,ns]*4,np.int32)
        size=_maxsize(_cint,sections.ctypes.data,4,*args)
        width=int(max(np.diff(loc)))**4
        if not (1<=size<=2**23 and 1<=width<=2**22):raise Reject("integral cache")
        buf=np.empty(width);cache=np.empty(size+64)
        scratch=np.empty(2*pairs(ns),np.int32)
        stat=np.zeros(4,np.int64)
        status=_refresh(_cint,ct.cast(opt,ptr),*args,loc.ctypes.data,ns0,int(keep),int(not self.raw),n,
                 self.c.code.ctypes.data,scratch.ctypes.data,buf.ctypes.data,cache.ctypes.data,
                 self.ap.ctypes.data,stat.ctypes.data,self.traces.ctypes.data)
        if status or not 0<self.traces.sum()<float("inf"):raise ArithmeticError(("prefix",status))
        self.info=dict(zip(["calls","expanded","nonzero","buffer_elements"],map(int,stat)))
        self.info.update(order=1,dimension=r,build=perf_counter()-t,map_bytes=self.ap.nbytes,
               pair_trace=float(self.traces.sum()),max_defect=0.,updates=0,apply=0.,
               fixed_trace=float(self.traces[0]),raw=self.raw,keep=keep,fixed_shells=ns0,
               fixed_ao=n0,shells=ns,retained_entries=pairs(r0) if keep else 0)

def step(geom,bas,nfixed,buffer,method,charge,gtol,check,post):
    cpu0=process_time();t=perf_counter()
    m=molecule(geom,bas,False,charge)
    aux=bas+"-ri";setup=perf_counter()-t
    mf=scf_object(m,gtol)
    detail={}
    if buffer is not None:
        buffer.update(m,nfixed)
        if buffer.raw:
            mf._eri=buffer.ap
            detail.update(raw=buffer.info)
        else:
            mf.get_veff=buffer.veff
            detail.update(group=buffer.g.summary(),choices=[buffer.g.summary()],map=buffer.info)
    u=perf_counter()
    try:mf.kernel()
    finally:mf.__dict__.pop("get_veff",None)
    if not mf.converged:raise Reject("unconverged RHF")
    gap=float(min(mf.mo_energy[mf.mo_occ==0])-max(mf.mo_energy[mf.mo_occ==2]))
    if not gap>0:raise Reject("orbital gap")
    detail.update(scf_kernel=perf_counter()-u,gap=gap,cycles=int(mf.cycles),in_core=mf._eri is not None)
    hf=perf_counter()-t
    energies=dict(rhf=float(mf.e_tot));route=None
    if post:
        v=evaluate(mf,aux,"direct");route=v.route
        energies.update(corr=v.total,os=v.os,ss=v.ss,total=energies["rhf"]+v.total)
    if not np.isfinite(list(energies.values())).all():raise ArithmeticError("energy")
    if check:
        # Never use the retained buffer for the validation Fock.
        eri=m.intor("int2e",aosym="s8")
        diag=residual((mf,None,m),eri)
        if buffer is not None:
            if buffer.raw:
                diag["matrix_error"]=float(np.max(np.abs(eri.ravel()-buffer.ap)))
            else:
                rng=np.random.default_rng(81242)
                x=rng.standard_normal((m.nao,m.nao));d=.5*(x+x.T)
                j,k=scf.hf.dot_eri_dm(eri,d,hermi=1)
                diag["matrix_error"]=float(np.max(np.abs(buffer.veff(m,d)-(j-.5*k))))
        del eri
    del mf
    elapsed=perf_counter()-t
    row=dict(method=method,basis=bas,aux=aux if post else None,charge=charge,symmetry=False,
             nao=m.nao,electrons=int(m.nelectron),wall=elapsed,cpu=process_time()-cpu0,molecule=setup,
             hf_time=hf,post_time=elapsed-hf,post=route,detail=detail,fallback=None,**energies)
    if check:row.update(residual=diag)
    return row

def walk(frames,basis,method="carry_map",*,charge=0,gtol=5e-9,check=False,post=True,guard=None):
    if method not in ARMS:raise ValueError(method)
    start=perf_counter()
    geoms,order,n=plan(frames)
    buffer=None if method=="native" else Prefix(method=="carry_eri",method!="fresh")
    rows=[];isolation=0.
    for g in geoms:
        if guard is not None:
            begin=perf_counter()
            guard()
            isolation+=perf_counter()-begin
        rows.append(step(g,basis,n,buffer,method,charge,gtol,check,post))
    del buffer
    # All frames form one timed job. Only the host checks are excluded.
    diff=[{k:r[k]-rows[0][k] for k in FIELDS if k in r} for r in rows]
    elapsed=perf_counter()-start-isolation
    return dict(method=method,wall=elapsed,checked=check,order=order,fixed=n,rows=rows,differences=diff)

def compare(a,b,gtol):
    per=[errors(u,v) for u,v in zip(a["rows"],b["rows"],strict=True)]
    delta=[errors(u,v) for u,v in zip(a["differences"],b["differences"],strict=True)]
    worst=max(max(v.values()) for v in per+delta)
    ok=worst<=1e-10
    if a["checked"]:
        for row in a["rows"]:
            r=row["residual"]
            ok=ok and r["grad"]<=gtol and r.get("matrix_error",0)<=3e-11 and max(
                  r[k] for k in ("orth","count","energy"))<=1e-10
    a.update(error=per,delta_error=delta,max_error=worst,ok=bool(ok))
    return ok

def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    source=p.add_mutually_exclusive_group(required=True)
    source.add_argument("--xyz",nargs="+",help="one file per frame, same atom order")
    source.add_argument("--example",choices=EXAMPLES)
    p.add_argument("--method",choices=ARMS,default="carry_map")
    p.add_argument("--basis",choices=["cc-pvdz","cc-pvtz"])
    p.add_argument("--charge",type=int,default=0)
    p.add_argument("--core",type=int)
    p.add_argument("--check",action="store_true")
    p.add_argument("--rhf-only",action="store_true")
    a=p.parse_args()
    init(a.core)
    if a.xyz:frames,basis,steps=[load_xyz(f) for f in a.xyz],"cc-pvdz",None
    else:frames,basis,steps=frames_for(a.example)
    basis=a.basis or basis
    if molecule(frames[0],basis,False,a.charge).nao**4>530_000_000:
        p.error("scan driver restricted to small in-core examples")
    cfg=dict(charge=a.charge,post=not a.rhf_only,check=a.check)
    result=walk(frames,basis,a.method,**cfg)
    if a.check:
        base=walk(frames,basis,"native",**cfg)
        compare(base,base,5e-9);compare(result,base,5e-9)
        result["ok"]=bool(result["ok"] and base["ok"])
    result.update(steps=steps)
    print(json.dumps(result,default=builtin,allow_nan=False,indent=2))
    if a.check and not result["ok"]:raise SystemExit(2)
if __name__=="__main__":main()
