"""Reuse four-center integrals on partly matched molecules. No density symmetry."""
from workflow import *
import ctypes as ct
import itertools
from scipy.spatial.distance import cdist
from pyscf.gto import moleintor as mi
from channels import Coordinates,PARITY,operations,ordinary_group
from dense import matrix,require
from rotations import shells
from engine import _cint,_build,_maxsize,ptr
_DLL=ct.CDLL(str(WORK/("fragment.dll" if os.name=="nt" else "fragment.so")))
_partial=_DLL.build_partial
_partial.argtypes=_build.argtypes
_partial.restype=ct.c_int
FLIPS=np.asarray(list(itertools.product([1,-1],repeat=3)))

def count_orbits(P,lengths):
    """Sum over source quartets of stabilizer size divided by domain size.
    Evaluate an inclusion-exclusion formula on masks of valid centres."""
    a,n=P.shape
    valid=P>=0
    origin=np.arange(n)
    fixed=(P==origin)
    weights={};div=840
    for bits in range(1<<(a-1)):
        use=[0]+[u+1 for u in range(a-1) if (bits>>u)&1]
        key=tuple(valid[use].all(axis=0))
        weights[key]=weights.get(key,0)+(-1)**(len(use)-1)*(div//len(use))
    total=0
    for key,w in weights.items():
        if not w:continue
        chosen=np.array(key)
        # For an involution, a fixed quartet is supported on centres
        # for which both the centre and its image survive the intersection.
        c=(valid&chosen[None,:]&chosen[P])@lengths
        f=(fixed&chosen[None,:])@lengths
        p=(f*f+c)//2
        t=(p*p+c*(c+1)//2)//2
        total+=w*int(t.sum())
    if total%div:raise ArithmeticError("partial orbit count is not integral")
    return total//div

def validate_composition(P,idx):
    table={c:i for i,c in enumerate(idx)}
    for x,a in enumerate(idx):
        for y,b in enumerate(idx):
            if (a^b) not in table:return False
            h=P[y];original=np.flatnonzero(h>=0)
            target=P[x,h[original]]
            z=table[a^b]
            if np.any((target>=0)&(target!=P[z,original])):return False
    return True

def orientations(X,heavy,cap=40):
    yield np.eye(3)
    first=[k for k in heavy if np.linalg.norm(X[k])>1e-6]
    if not first:first=list(range(len(X)))
    seen=set()
    for i in first:
        if np.linalg.norm(X[i])<1e-6:continue
        e=X[i]/np.linalg.norm(X[i])
        for j in range(len(X)):
            f=X[j]-e*(e@X[j])
            if np.linalg.norm(f)<1e-6:continue
            f=f/np.linalg.norm(f)
            R=np.array([e,f,np.cross(e,f)])
            if np.max(abs(R@R.T-np.eye(3)))>1e-13:continue
            sig=tuple(sorted(tuple(np.rint(np.outer(t,t).ravel()*1e9).astype(int)) for t in R))
            if sig in seen:continue
            seen.add(sig)
            yield R
            if len(seen)>=cap:return

def select_fragment(m,*,tol=4e-12,policy="count"):
    require(not m.symmetry and not m.cart and not m.has_ecp() and m.natm<=40,
            "unlabelled all-electron sphere, up to 40 centers")
    sl,shapes,blocks=shells(m)
    heavy=np.flatnonzero(m.atom_charges()>1)
    require(len(heavy)>0,"no frame scaffold")
    X=m.atom_coords()
    X-=X[heavy].mean(axis=0)
    labels=[(m.atom_symbol(i),shapes[i]) for i in range(m.natm)]
    compatible=np.array([[x==y for x in labels] for y in labels])
    require(np.all(cdist(X,X)+np.eye(len(X))>1e-7),"near-coincident centers")
    lengths=(sl[:,1]-sl[:,0]).astype(np.int64)
    counts={};candidates=[]
    for R in orientations(X,heavy):
        Y=X@R.T
        dist=cdist((FLIPS[:,None,:]*Y).reshape(-1,3),Y).reshape(8,len(Y),len(Y))
        dist[:,~compatible]=np.inf
        P=dist.argmin(axis=2)
        closest=dist.min(axis=2)
        P[closest>tol]=-1
        idx=np.flatnonzero((P[:,heavy]>=0).all(axis=1))
        P=P[idx]
        if len(idx)<2 or not np.any((P>=0)&(P!=np.arange(m.natm))):continue
        key=tuple(sorted(tuple(x) for x in P))
        if key in counts:continue
        if not validate_composition(P,idx):continue
        count=count_orbits(P,lengths)
        counts[key]=count
        hits=int((P>=0).sum())
        defect=float(closest[idx][P>=0].max())
        candidates.append((count,-hits,-len(P),P,idx,R,defect))
    require(bool(candidates),"no partial permutations")
    if policy=="count":cost=lambda v:v[:3]
    elif policy=="coverage":cost=lambda v:(v[1],v[2])
    else:raise ValueError(policy)
    calls,neg,_,P,idx,R,defect=min(candidates,key=cost)
    q=m.nbas*(m.nbas+1)//2
    require(calls<q*(q+1)//2,"no predicted saving")
    b=m.copy(deep=True)
    b.set_geom_(X@R.T,unit="Bohr",symmetry=False)
    A=matrix(m,R,np.arange(m.natm),sl,blocks)
    report=dict(operations=len(P),matched=-neg,group_domains=(P>=0).sum(axis=1).tolist(),
                calls=calls,candidates=len(candidates),candidate_calls=[v[0] for v in candidates],
                candidate_matches=[-v[1] for v in candidates],flags=idx.tolist(),
                atom_images=P.tolist(),shell_multiplicities=lengths.tolist(),
                frame=R.tolist(),max_displacement=defect,policy=policy)
    return b,A,P,idx,report

def tables(b,P,idx):
    sl,_,blocks=shells(b)
    # Store all AO pairs, including those on centres outside each partial isometry.
    c=Coordinates(ordinary_group("identity",operations(b)[:1]))
    sh=b._bas[:,gto.ATOM_OF]
    at=np.repeat(np.arange(b.natm),sl[:,3]-sl[:,2])
    moves=np.where(P[:,sh]>=0,np.arange(b.nbas)+sl[P[:,sh],0]-sl[sh,0],-1)
    codes=[]
    odd=np.empty((b.nao,3),int)
    for l,ids in blocks.items():odd[ids]=PARITY[l]
    for p,u in zip(P,idx):
        is_in=p[at]>=0
        image=np.where(is_in,np.arange(b.nao)+sl[p[at],2]-sl[at,2],0)
        signs=(1-2*((odd@(FLIPS[u]<0))&1))*is_in
        codes.append(c.code[np.ix_(image,image)]*signs[:,None]*signs[None,:])
    return c,np.ascontiguousarray(moves,np.int32),np.ascontiguousarray(codes,np.int32)

class FragmentMap(Map):
    def __init__(self,b,P,idx,expected,limit=500_000_000):
        t=perf_counter()
        self.c,perm,codes=tables(b,P,idx)
        self.outer=None;self.defect=2e-9
        r=self.c.r
        require(r<=30000 and 4*r*(r+1)<=limit,"full-density map cap")
        atm=np.ascontiguousarray(b._atm,np.int32)
        bas=np.ascontiguousarray(b._bas,np.int32)
        env=np.ascontiguousarray(b._env,np.float64)
        loc=np.ascontiguousarray(b.ao_loc_nr(),np.int32)
        ns,ng=b.nbas,len(P)
        opt=mi.make_cintopt(atm,bas,env,"int2e_sph")
        args=[atm.ctypes.data,len(atm),bas.ctypes.data,ns,env.ctypes.data]
        shells=np.asarray([0,ns]*4,np.int32)
        size=_maxsize(_cint,shells.ctypes.data,4,*args)
        width=int(max(np.diff(loc)))**4
        require(1<=size<=2**23 and 1<=width<=2**22,"integral cache")
        buf=np.empty(width);cache=np.empty(size+64)
        scratch=np.empty(ns*(ns+1)//2*(ng+2),np.int32)
        ap=np.zeros(r*(r+1)//2)
        stat=np.zeros(4,np.int64);tau=ct.c_double()
        status=_partial(_cint,ct.cast(opt,ptr),*args,loc.ctypes.data,ng,perm.ctypes.data,b.nao,r,
                codes.ctypes.data,scratch.ctypes.data,buf.ctypes.data,cache.ctypes.data,ap.ctypes.data,
                stat.ctypes.data,ct.byref(tau))
        if status or stat[0]!=expected or not 0<tau.value<float("inf"):
            raise ArithmeticError(("partial enumeration",status,int(stat[0]),expected))
        self.ap=ap
        self.info=dict(zip(["calls","expanded","nonzero","buffer_elements"],map(int,stat)))
        self.info.update(pair_trace=tau.value,order=1,dimension=r,build=perf_counter()-t,
                    max_defect=0.,updates=0,apply=0.,map_bytes=ap.nbytes,cache_words=int(size))

def fragment_energy(geom,basis="cc-pvdz",method="partial",*,gtol=5e-9,return_state=False,
                    charge=0,aux=None,limit=500_000_000):
    """All methods use the direct canonical DF-MP2 algorithm. No symmetry labels."""
    if method in ("native","canonical"):
        return calculate(geom,basis,False,method,gtol=gtol,return_state=return_state,
                         charge=charge,aux=aux,limit=limit)
    if method not in ("partial","coverage","aligned","plain_direct"):raise ValueError(method)
    cpu0=process_time();t0=perf_counter()
    aux=aux or basis+"-ri"
    m=molecule(geom,basis,False,charge)
    t1=perf_counter()
    report={};R=None;b=m
    try:
        if method=="plain_direct":
            report=dict(group=None,choices=[])
        else:
            b,R,P,idx,diag=select_fragment(m,policy="coverage" if method=="coverage" else "count")
            report=dict(fragment=diag)
        group=ordinary_group("identity",operations(b)[:1])
        report.update(group=group.summary(),choices=[group.summary()],selection=perf_counter()-t1)
        if method in ("plain_direct","aligned"):
            op=Map(b,group,limit=limit)
        else:
            op=FragmentMap(b,P,idx,diag["calls"],limit)
        report.update(map=op.info)
        mf=scf_object(b,gtol)
        mf.get_veff=op.veff
        start=perf_counter()
        try:mf.kernel()
        finally:mf.__dict__.pop("get_veff",None)
        report.update(scf_kernel=perf_counter()-start,cycles=int(mf.cycles),in_core=False)
        del op
        if not mf.converged:raise Reject("no SCF convergence")
        gap=float(min(mf.mo_energy[mf.mo_occ==0])-max(mf.mo_energy[mf.mo_occ==2]))
        if not gap>0:raise Reject("orbital gap")
        report.update(gap=gap)
    except Reject as exc:
        result=calculate(geom,basis,False,"canonical",charge=charge,aux=aux,
                         gtol=gtol,limit=limit,return_state=return_state)
        row=result[0] if return_state else result
        delay=perf_counter()-t0-row["wall"]
        row.update(fragment_fallback=str(exc),method=method,wall=row["wall"]+delay,
                   hf_time=row["hf_time"]+delay,cpu=process_time()-cpu0)
        return result
    hf_time=perf_counter()-t0
    v=evaluate(mf,aux,"direct")
    energies=dict(rhf=float(mf.e_tot),corr=v.total,os=v.os,ss=v.ss,total=float(mf.e_tot)+v.total)
    if not np.isfinite(list(energies.values())).all():raise ArithmeticError("energy")
    if return_state:state=(mf,R,m)
    else:del mf
    elapsed=perf_counter()-t0
    row=dict(method=method,basis=basis,aux=aux,charge=charge,symmetry=False,nao=m.nao,
             electrons=int(m.nelectron),wall=elapsed,cpu=process_time()-cpu0,molecule=t1-t0,
             hf_time=hf_time,post_time=elapsed-hf_time,post=v.route,detail=report,fallback=None,**energies)
    return (row,state) if return_state else row

def user_run():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    src=p.add_mutually_exclusive_group(required=True)
    src.add_argument("--xyz")
    src.add_argument("--example",choices=["distorted_benzene","moved_ethane","moved_methane","tilted","s66_01","s66_04"])
    p.add_argument("--method",choices=["native","plain_direct","aligned","partial","coverage"],default="partial")
    p.add_argument("--check",action="store_true")
    p.add_argument("--core",type=int,default=None)
    p.add_argument("--basis",choices=["cc-pvdz","cc-pvtz"])
    p.add_argument("--charge",type=int,default=0)
    a=p.parse_args()
    init(a.core)
    if a.xyz:geom,bas=load_xyz(a.xyz),"cc-pvdz"
    else:geom,bas=sample(a.example)
    bas=a.basis or bas
    if a.check:
        if molecule(geom,bas,False,a.charge).nao**4>530_000_000:raise ValueError("reference memory limit")
        row,state=fragment_energy(geom,bas,a.method,charge=a.charge,return_state=True)
        test=residual(state);del state
        ref,state=fragment_energy(geom,bas,"native",charge=a.charge,return_state=True)
        native=residual(state);del state
        err=errors(row,ref)
        passed=max(err.values())<=1e-10 and all(v["grad"]<=5e-9 and
               max(v["orth"],v["count"],v["energy"])<=1e-10 for v in (test,native))
        row.update(check=dict(error=err,candidate=test,reference=native,ok=passed))
    else:row=fragment_energy(geom,bas,a.method,charge=a.charge)
    print(json.dumps(row,default=builtin,indent=2,allow_nan=False))
    if a.check and not passed:raise SystemExit(2)

def sample(name):
    if name.startswith("s66_"):
        from interactions import CASES
        v=CASES[name]
        return v["geometry"],v["basis"]
    if name=="moved_ethane" or name=="moved_methane":
        key="ethane30" if name=="moved_ethane" else "methane"
        geom=SERIES[key][0]
        s,X=geom[-1]
        return geom[:-1]+[[s,list(np.add(X,[.001,.002,-.003]))]],("cc-pvtz" if key=="ethane30" else "cc-pvdz")
    return SERIES[name][0],"cc-pvdz"

if __name__=="__main__":user_run()
