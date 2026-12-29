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
_build=_LIB.build_closed
_build.argtypes=[ptr,ptr,ptr,I,ptr,I,ptr,ptr,I,ptr,I,I,ptr,ptr,ptr,ptr,ptr,ptr]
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
    z=_build(_cint,ct.cast(opt,ptr),*args,loc.ctypes.data,ng,perm.ctypes.data,n,r,
             c.code.ctypes.data,scratch.ctypes.data,buf.ctypes.data,cache.ctypes.data,
             ap.ctypes.data,stats.ctypes.data)
    if z:raise ArithmeticError(f"quartet assembly error {z}")
    details=dict(zip(["calls","expanded","nonzero","buffer_elements"],map(int,stats)))
    return ap,dict(details,map_bytes=int(ap.nbytes),cache_words=int(size))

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
        err=float(np.max(np.abs(P-dm)))
        self.info["max_defect"]=max(err,self.info["max_defect"])
        if not (err<=self.defect):raise Reject(f"density not invariant: {err:.3e}")
        result=c.lift(self.action(x))
        if self.outer is not None:result=self.outer.apply(result)
        self.info["updates"]+=1
        self.info["apply"]+=time.perf_counter()-t
        return result
