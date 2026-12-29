"""A packed real symmetric RHF two-electron operator. PySCF libcint ABI, no GPU."""
import ctypes as ct
import os,time
from pathlib import Path
import numpy as np
from scipy.linalg.blas import dspmv
from pyscf.gto import moleintor as mi
from channels import Coordinates,Reject

ROOT=Path(__file__).resolve().parent
WORK=ROOT/"work"
ptr,I=ct.c_void_p,ct.c_int
_LIB=ct.CDLL(str(WORK/("quartets.dll" if os.name=="nt" else "quartets.so")))
_build=_LIB.build_closed_v2
_build.argtypes=[ptr,ptr,ptr,I,ptr,I,ptr,ptr,I,ptr,I,I,ptr,ptr,ptr,ptr,ptr,ptr,ptr]
_build.restype=I
_cint=ct.cast(mi.libcgto.int2e_sph,ptr)
_maxsize=ct.CFUNCTYPE(ct.c_size_t,ptr,ptr,I,ptr,I,ptr,I,ptr)(
    ct.cast(mi.libcgto.GTOmax_cache_size,ptr).value)

def compute(m,c,limit,outer=None):
    r,n,perm=c.r,c.n,c.shellmap if outer is None else outer.perms
    length=r*(r+1)//2
    if length*8>limit or r>30000:raise Reject("packed map exceeds byte budget")
    atm=np.ascontiguousarray(m._atm,np.int32)
    bas=np.ascontiguousarray(m._bas,np.int32)
    env=np.ascontiguousarray(m._env,np.float64)
    loc=np.ascontiguousarray(m.ao_loc_nr(),np.int32)
    ns=len(bas);ng=len(perm)
    if n!=m.nao or perm.shape!=(ng,ns) or c.code.shape!=(n,n) or not(1<=ns<=512):
        raise ValueError("inconsistent basis")
    opt=mi.make_cintopt(atm,bas,env,"int2e_sph")
    args=[atm.ctypes.data,len(atm),bas.ctypes.data,ns,env.ctypes.data]
    shells=np.asarray([0,ns]*4,np.int32)
    size=_maxsize(_cint,shells.ctypes.data,4,*args)
    bufsize=int(np.max(np.diff(loc)))**4
    if not(1<=size<=2**23 and 1<=bufsize<=2**22):raise Reject("cache size")
    buf=np.empty(bufsize);cache=np.empty(size+64)
    scratch=np.empty(ns*(ns+1)//2*(ng+2),np.int32)
    ap=np.zeros(length,np.float64)
    stats=np.zeros(4,np.int64)
    pair_trace=ct.c_double()
    z=_build(_cint,ct.cast(opt,ptr),*args,loc.ctypes.data,ng,perm.ctypes.data,n,r,
             c.code.ctypes.data,scratch.ctypes.data,buf.ctypes.data,cache.ctypes.data,
             ap.ctypes.data,stats.ctypes.data,ct.byref(pair_trace))
    if z:raise ArithmeticError(f"quartet assembly error {z}")
    if not 0<pair_trace.value<float("inf"):raise ArithmeticError("non-positive Coulomb trace")
    details=dict(zip(["calls","expanded","nonzero","buffer_elements"],map(int,stats)))
    return ap,dict(details,map_bytes=int(ap.nbytes),cache_words=int(size),pair_trace=pair_trace.value)

def density_guard(residual,info,limit):
    # Exact-symmetry, exact-arithmetic estimate at one fixed density.
    n=len(residual)
    err=float(np.max(np.abs(residual)))
    norm=float(np.linalg.norm(residual))
    scale=(1.-.5/n)*info["pair_trace"]
    estimate=.5*scale*norm*norm
    info["max_defect"]=max(err,info["max_defect"])
    info["max_frobenius"]=max(norm,info.get("max_frobenius",0.))
    info["fixed_density_energy_estimate"]=max(estimate,info.get("fixed_density_energy_estimate",0.))
    info["fixed_density_fock_estimate"]=scale*info["max_frobenius"]
    if not (err<=limit and estimate<=1e-11):
        raise Reject(f"density outside invariant subspace: max {err:.3e}, estimated energy {estimate:.3e}")

class Map:
    def __init__(self,m,g,limit=500_000_000,defect=2e-9,outer=None):
        start=time.perf_counter()
        self.c=Coordinates(g)
        self.outer=outer
        self.ap,info=compute(m,self.c,limit,outer)
        self.defect=defect
        self.info=dict(info,order=g.order,dimension=g.size,build=time.perf_counter()-start,
                       max_defect=0.,updates=0,apply=0.)
    def action(self,x):
        return self.c.inv*dspmv(self.c.r,1.,self.ap,x,lower=0)
    def veff(self,mol=None,dm=None,dm_last=0,vhf_last=0,hermi=1):
        t=time.perf_counter()
        c=self.c
        if (dm is None or dm.shape!=(c.n,c.n) or dm.dtype!=np.float64 or hermi!=1):
            raise Reject("expected real closed-shell density matrix")
        x=c.reduce(dm)
        P=c.lift(x)
        if self.outer is not None:
            P=self.outer.apply(P)
            x=c.reduce(P)
        density_guard(P-dm,self.info,self.defect)
        result=c.lift(self.action(x))
        if self.outer is not None:result=self.outer.apply(result)
        self.info["updates"]+=1
        self.info["apply"]+=time.perf_counter()-t
        return result
