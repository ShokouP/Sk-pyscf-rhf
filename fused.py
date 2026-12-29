"""Form the complete invariant operator in one pass over representative quartets."""
from workflow import *
from channels import Coordinates
from engine import _cint,_maxsize,_build,ptr,I
from compact import Compact,projector,sparse_basis,demand
from scipy import sparse as sp
from pyscf.gto import moleintor as mi
import ctypes as ct

LIBPATH=WORK/("fused.dll" if os.name=="nt" else "fused.so")
_fused=ct.CDLL(str(LIBPATH)).build_fused
_fused.argtypes=_build.argtypes+[I,I,ptr,ptr,ptr]
_fused.restype=I

class FusedMap(Compact):
    def __init__(self,b,g,outer,limit=500_000_000):
        start=perf_counter()
        r=outer.info["dimension"]
        demand(1<=r<=30000 and 4*r*(r+1)<=limit,"direct compact table exceeds byte limit")
        c=Coordinates(g)
        Y,diag=sparse_basis(projector(c,outer),r)
        T=(sp.diags(np.sqrt(c.inv))@Y).tocsr()
        T.sum_duplicates();T.eliminate_zeros();T.sort_indices()
        demand(T.shape==(c.r,r) and 0<T.nnz<2**31,"sparse transfer")
        off=np.ascontiguousarray(T.indptr,np.int32)
        col=np.ascontiguousarray(T.indices,np.int32)
        vals=np.ascontiguousarray(T.data,np.float64)
        demand(np.all(np.isfinite(vals)),"invalid transfer")
        prep=perf_counter()-start
        atm=np.ascontiguousarray(b._atm,np.int32)
        bas=np.ascontiguousarray(b._bas,np.int32)
        env=np.ascontiguousarray(b._env,np.float64)
        loc=np.ascontiguousarray(b.ao_loc_nr(),np.int32)
        ns=b.nbas
        perm=outer.perms
        demand(1<=ns<=512 and perm.shape[1]==ns and c.n==b.nao<=2000,"basis size")
        opt=mi.make_cintopt(atm,bas,env,"int2e_sph")
        args=[atm.ctypes.data,len(atm),bas.ctypes.data,ns,env.ctypes.data]
        shells=np.asarray([0,ns]*4,np.int32)
        size=_maxsize(_cint,shells.ctypes.data,4,*args)
        width=int(max(np.diff(loc)))**4
        demand(1<=size<=2**23 and 1<=width<=2**22,"integral workspace")
        cache=np.empty(size+64);buf=np.empty(width)
        scratch=np.empty(ns*(ns+1)//2*(len(perm)+2),np.int32)
        ap=np.zeros(r*(r+1)//2)
        stat=np.zeros(4,np.int64);tau=ct.c_double()
        status=_fused(_cint,ct.cast(opt,ptr),*args,loc.ctypes.data,len(perm),perm.ctypes.data,
            c.n,c.r,c.code.ctypes.data,scratch.ctypes.data,buf.ctypes.data,cache.ctypes.data,
            ap.ctypes.data,stat.ctypes.data,ct.byref(tau),r,T.nnz,
            off.ctypes.data,col.ctypes.data,vals.ctypes.data)
        if status or not 0<tau.value<float("inf"):raise ArithmeticError(("direct congruence",status))
        self.ap=ap;self.c=c;self.T=T;self.R=T.T;self.d=2e-9
        transfer=off.nbytes+col.nbytes+vals.nbytes
        direct=dict(diag,packed_dimension=r,packed_bytes=ap.nbytes,coefficients=T.nnz,
                    transfer_bytes=transfer,avoided_bytes=4*c.r*(c.r+1),preparation=prep)
        self.info=dict(zip(["calls","expanded","nonzero","buffer_elements"],map(int,stat)))
        self.info.update(pair_trace=tau.value,order=g.order,dimension=c.r,build=perf_counter()-start,
                  max_defect=0.,updates=0,apply=0.,map_bytes=ap.nbytes,cache_words=int(size),direct=direct)

def solve(geom,basis="cc-pvdz",group=False,*,charge=0,gtol=5e-9,limit=500_000_000,
          return_state=False,post=True):
    """Experimental route. Declines cases with no accepted full rotation extension."""
    cpu0=process_time();start=perf_counter()
    m=molecule(geom,basis,group,charge)
    aux=basis+"-ri"
    t=perf_counter()
    b,R,g,detail=select(m,"atg")
    outer=quotient(b,g,metric=True)
    detail.update(outer=outer.info,selection=perf_counter()-t)
    op=FusedMap(b,g,outer,limit=limit)
    detail["map"]=op.info
    mf=scf_object(b,gtol)
    mf.get_veff=op.veff
    s=perf_counter()
    try:mf.kernel()
    finally:mf.__dict__.pop("get_veff",None)
    detail.update(scf_kernel=perf_counter()-s,cycles=int(mf.cycles),in_core=mf._eri is not None)
    del op
    if not mf.converged:raise Reject("no RHF convergence")
    gap=float(min(mf.mo_energy[mf.mo_occ==0])-max(mf.mo_energy[mf.mo_occ==2]))
    demand(gap>0,"non-positive orbital gap")
    detail.update(gap=gap)
    hf_time=perf_counter()-start
    energies=dict(rhf=float(mf.e_tot));route=None
    if post:
        v=evaluate(mf,aux,"auto");route=v.route
        energies.update(corr=v.total,os=v.os,ss=v.ss,total=energies["rhf"]+v.total)
    if not np.isfinite(list(energies.values())).all():raise ArithmeticError("invalid energy")
    if return_state:state=(mf,R,m)
    else:del mf
    wall=perf_counter()-start
    row=dict(method="fused",basis=basis,aux=aux if post else None,charge=charge,symmetry=group,
             nao=m.nao,electrons=int(m.nelectron),wall=wall,cpu=process_time()-cpu0,molecule=t-start,
             hf_time=hf_time,post_time=wall-hf_time,post=route,detail=detail,fallback=None,**energies)
    return (row,state) if return_state else row

def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    source=p.add_mutually_exclusive_group(required=True)
    source.add_argument("--xyz")
    source.add_argument("--example",choices=list(SERIES))
    p.add_argument("--basis",choices=["cc-pvdz","cc-pvtz"],default="cc-pvdz")
    p.add_argument("--max-map-mb",type=float,default=500.)
    p.add_argument("--rhf-only",action="store_true")
    p.add_argument("--charge",type=int,default=0)
    p.add_argument("--check",action="store_true")
    p.add_argument("--core",type=int)
    a=p.parse_args()
    init(a.core)
    geom,label=(load_xyz(a.xyz),False) if a.xyz else SERIES[a.example]
    if a.check and molecule(geom,a.basis,label,a.charge).nao**4>530_000_000:
        p.error("in-core check would exceed reference size limit")
    args=dict(charge=a.charge,return_state=a.check,post=not a.rhf_only)
    try:result=solve(geom,a.basis,label,limit=int(1e6*a.max_map_mb),**args)
    except Reject as e:p.error(f"direct compact route unavailable ({e}). Use point.py for the standard route")
    if a.check:
        row,state=result
        test=residual(state)
        del state,result
        ref,state=calculate(geom,a.basis,label,"native",**args)
        base=residual(state)
        err=errors(row,ref)
        ok=max(err.values())<=1e-10 and all(v["grad"]<=5e-9 and
           max(v["orth"],v["count"],v["energy"])<=1e-10 for v in (test,base))
        row.update(check=dict(ok=ok,error=err,candidate=test,reference=base))
    else:row=result
    print(json.dumps(row,default=builtin,indent=2,allow_nan=False))
    if a.check and not ok:raise SystemExit(2)
if __name__=="__main__":main()
