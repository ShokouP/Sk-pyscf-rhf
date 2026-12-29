"""A second-order screening estimate based on overlap and kinetic integrals.
The bound is for exact arithmetic with exact geometric symmetry.
"""
import time
import numpy as np
from pyscf import symm
from frame import projected_state,Reject,direct,hybrid

def norms(A,S,T):
    # N = sum orbital squared L2 norms, K = sum gradient squared L2 norms.
    n=float(np.einsum("ij,ij->",A,S@A))
    k=float(np.einsum("ij,ij->",A,T@A))
    if not (n>=0. and k>=0.):raise Reject("ill-conditioned overlap or kinetic norm")
    return n,k

def product_bound(x,y):
    nx,kx=x;ny,ky=y
    return np.sqrt(min(nx*np.sqrt(ny*ky),ny*np.sqrt(nx*kx)))

def charges(m,pairs):
    S=m.intor_symmetric("int1e_ovlp")
    T=2*m.intor_symmetric("int1e_kin")
    (o,do),(v,dv)=[[norms(v,S,T) for v in p] for p in pairs]
    b1=float(product_bound(o,dv)+product_bound(do,v))
    b2=float(product_bound(do,dv))
    return b1,b2,dict(occ=o,occ_res=do,vir=v,vir_res=dv)

def quadratic(info,b1,b2,os,energy):
    g=info["denominator_gap"];M=info["denominator_max"]
    if g<=0 or M<=0 or os>=0 or energy>=0:raise Reject("invalid energies")
    upper=(-M*os)**.25
    h=2*(info["occ"]["dE"]+info["vir"]["dE"])
    b=b1+b2
    change=2*upper*b+b*b
    higher=2*upper*b2+b*b
    amp=(-energy/g)**.5
    eta=2*amp*np.sqrt(3.)*higher+(np.sqrt(3.)*change+h*amp)**2/g
    return dict(estimate=float(eta),factor_linear=b1,factor_quadratic=b2,
                nondiagonal=h,integral_change=change,integral_higher=higher,amplitude_norm_bound=amp)

def kinetic(mf,auxbasis,*,threshold=5e-11,fallback=True):
    t=time.perf_counter()
    info={}
    try:
        if not 0<=threshold<=5e-11:raise ValueError("threshold out of range")
        cap=[]
        view,info=projected_state(mf,capture=cap)
        b1,b2,d=charges(view.mol,cap)
        info.pop("coulomb_norm")
        info.update(project_seconds=time.perf_counter()-t,overlap_kinetic=d)
        ans=hybrid(view,auxbasis,allow_fallback=False)
        if ans.route!="hybrid":raise Reject("projected character check failed")
        info.update(quadratic(info,b1,b2,ans.os,ans.total))
        if not np.isfinite(info["estimate"]) or info["estimate"]>threshold:raise Reject("projection bound")
        ans.info.update(info)
        ans.route="kinetic"
        return ans
    except (Reject,np.linalg.LinAlgError,symm.geom.PointGroupSymmetryError) as exc:
        if not fallback:raise
        used=time.perf_counter()-t
        ans=direct(mf,auxbasis)
        ans.info.update(failed=info,reason=str(exc),screen_time=used)
        ans.route="kinetic-fallback"
        return ans
