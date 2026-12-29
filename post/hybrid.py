"""Representatives from arbitrary point isometries and optional abelian parity blocks.
No symmetry-specific three-center integral library is required.
"""
import copy
from time import perf_counter
import numpy as np
import scipy.linalg as la
from pyscf import df,gto
from pyscf.mp import dfmp2
from sector import Result,direct,Reject,atom_group,action,classify
from rotations import representative_3c,isometries
from packed import sum_packed

def cholesky(V,rhs):
    C=la.cholesky(V,lower=True,check_finite=True)
    return la.solve_triangular(C,np.asarray(rhs,order="F"),lower=True,overwrite_b=True,
                               check_finite=False).T

def split_metric(M,raw,labels,move,sign,r,orbit_size):
    """Left and right symmetric character restrictions of the Coulomb metric."""
    images=move[:,r]
    fixed=(images==r)
    ng=len(move)
    out={}
    for h in np.unique(labels):
        chi=np.r_[1,1-2*((h>>np.arange(ng-1))&1)]
        phase=chi[:,None]*sign[:,r]
        a=np.flatnonzero(np.all((phase==1)|~fixed,axis=0))
        cols=np.flatnonzero(labels.ravel()==h)
        if not len(a):
            out[int(h)]=np.zeros((len(cols),0))
            continue
        vv=M[a]
        scale=np.sqrt(orbit_size[a])
        v=np.zeros((len(a),len(a)))
        for g in range(ng):
            v+=vv[:,images[g,a]]*phase[g,a]
        v*=np.outer(scale,scale)/ng
        out[int(h)]=cholesky(v,raw[np.ix_(a,cols)]*scale[:,None])
    return out

def finish_direct(mf,auxbasis,F):
    """PySCF direct contraction with our in-core factor. Active rows in i,a order."""
    v=copy.copy(mf)
    v.with_df=df.DF(mf.mol,auxbasis)
    mp=dfmp2.DFRMP2(v)
    eri=mp.ao2mo(ovL=np.ascontiguousarray(F))
    e,_=dfmp2.kernel(mp,eris=eri,with_t2=False)
    return float(e.e_corr_os),float(e.e_corr_ss)

def validate(mf):
    m=mf.mol
    if (not mf.converged or m.spin or mf.mo_coeff.ndim!=2 or mf.mo_coeff.dtype!=np.float64 or
        m.cart or np.any(m._bas[:,gto.KAPPA_OF]!=0) or getattr(m,'a',None) is not None or
        getattr(mf,'xc',None) is not None or mf.mo_energy.dtype!=np.float64):
        raise ValueError("requires canonical molecular real spherical closed-shell RHF")
    if abs(m.omega)>0 or not np.all(np.isin(mf.mo_occ,[0,2])) or not np.isfinite(mf.mo_coeff).all() or not np.isfinite(mf.mo_energy).all():
        raise ValueError("unsupported Coulomb operator or invalid orbitals")
    oc=mf.mo_occ==2
    eo,ev=mf.mo_energy[oc],mf.mo_energy[~oc]
    if not len(eo) or not len(ev) or min(ev)<=max(eo) or not np.array_equal(np.flatnonzero(oc),np.arange(len(eo))):
        raise ValueError("requires occupied before virtual, positive gap")
    return oc,eo,ev

def hybrid(mf,auxbasis,*,blocks=True,allow_fallback=True):
    t=perf_counter()
    m=mf.mol
    oc,eo,ev=validate(mf)
    co=mf.mo_coeff[:,oc];cv=mf.mo_coeff[:,~oc]
    info={"nocc":len(eo),"nvir":len(ev),"group":1}
    try:
        ops=isometries(m)
        labels=None
        if blocks:
            try:
                flips,perms=atom_group(m)
                move,sg,_=action(m,flips,perms)
                tags,err=classify(mf.mo_coeff,move,sg,2e-12)
                labels=tags[oc,None]^tags[None,~oc]
                info.update(group=len(flips),mo_defect=err)
            except Reject as exc:
                info["block_rejection"]=str(exc)
        if labels is None and len(ops)==1:raise Reject("no reducing center map")
        aux=df.addons.make_auxmol(m,auxbasis)
        if np.any(aux._bas[:,gto.KAPPA_OF]!=0):raise Reject("auxiliary spinors")
        info["naux"]=aux.nao
        if labels is None:
            targets=np.arange(m.natm)
            r=np.arange(aux.nao)
        else:
            move,sg,atom=action(aux,flips,perms)
            roots=perms.min(axis=0)
            targets=np.flatnonzero(roots==np.arange(m.natm))
            r=np.flatnonzero(np.isin(atom,targets))
            orbit_size=np.bincount(roots,minlength=m.natm)[atom[r]]
        t1=perf_counter()
        raw=representative_3c(m,aux,co,cv,targets,info,ops)
        t2=perf_counter()
        if labels is None:
            V=aux.intor("int2c2e",hermi=1)
            F=cholesky(V,raw)
            elements=F.size
        else:
            left=aux.copy(deep=False)
            left._bas=np.ascontiguousarray(aux._bas[np.isin(aux._bas[:,gto.ATOM_OF],targets)])
            M=gto.intor_cross("int2c2e",left,aux)
            F=split_metric(M,raw,labels,move,sg,r,orbit_size)
            elements=sum(v.size for v in F.values())
        t3=perf_counter()
        if labels is None:
            os,ss=finish_direct(mf,auxbasis,F)
            route="orbit"
        else:
            os,ss=sum_packed(F,labels,eo,ev)
            route="hybrid"
        info.update(setup=t1-t,three_center=t2-t1,metric_fit=t3-t2,energy=perf_counter()-t3,
                    factor_elements=elements)
        if not np.isfinite(os+ss):raise Reject("nonfinite result")
        return Result(os+ss,os,ss,route,info)
    except (Reject,la.LinAlgError) as exc:
        if not allow_fallback:raise
        spent=perf_counter()-t
        ans=direct(mf,auxbasis)
        ans.route="fallback"
        ans.info.update(reason=str(exc),screen_time=spent)
        return ans
