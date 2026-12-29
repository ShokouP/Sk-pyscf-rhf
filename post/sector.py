"""Energy-only symmetry-reduced closed-shell DF-MP2. Real spherical GTOs.
Input is a converged canonical molecular RHF. Never modifies PySCF sources.
"""
from time import perf_counter
from dataclasses import dataclass
import numpy as np
import scipy.linalg as la
from pyscf import df,gto,lib
from pyscf.mp import dfmp2,dfmp2_native
from pyscf.ao2mo import _ao2mo
from pyscf.symm.param import SPHERIC_GTO_PARITY_ODD as PARITY
from itertools import product
import copy

@dataclass
class Result:
    total:float
    os:float|None
    ss:float|None
    route:str
    info:dict
    def vector(self):
        return np.array([self.total] if self.os is None else [self.total,self.os,self.ss])

def direct(mf,auxbasis):
    t=perf_counter()
    # Supply the fixed MP2 fit basis directly. Avoid looking up a default
    # basis in the PySCF constructor and then paying again to replace it.
    view=copy.copy(mf)
    view.with_df=df.DF(mf.mol,auxbasis)
    m=dfmp2.DFRMP2(view)
    eri=m.ao2mo()
    t1=perf_counter()
    e,_=dfmp2.kernel(m,eris=eri,with_t2=False)
    t2=perf_counter()
    return Result(float(e),float(e.e_corr_os),float(e.e_corr_ss),"direct",
                  dict(build=t1-t,energy=t2-t1,naux=eri.naux,nocc=eri.nocc,nvir=eri.nvir))

def native(mf,auxbasis):
    m=dfmp2_native.DFRMP2(mf,auxbasis=auxbasis)
    try:e=m.kernel()
    finally:
        if getattr(m,'_intsfile',None) is not None:m._intsfile.close()
    return Result(float(e),None,None,"native",{})

class Reject(Exception):
    """Use the full, unsymmetrized target algorithm instead."""

def atom_group(m):
    xyz=m.atom_coords()
    keys=[(m.atom_symbol(i),*v) for i,v in enumerate(xyz)]
    idx=dict(zip(keys,range(len(keys))))
    if len(idx)!=len(keys) or not np.isfinite(xyz).all():raise Reject("coincident or nonfinite centers")
    flips=[];perms=[]
    for op in product((1,-1),repeat=3):
        try:perms.append([idx[(keys[i][0],*v)] for i,v in enumerate(xyz*op)])
        except KeyError:continue
        flips.append(op)
    if len(flips)<2:raise Reject("no exact axis symmetry")
    return np.asarray(flips),np.asarray(perms)

def action(m,flips,perms):
    """Signed permutation of real spherical AOs. Require equivalent contracted shells."""
    sl=m.aoslice_by_atom()
    start=sl[:,2]
    atom=m._bas[:,gto.ATOM_OF]
    ell=m._bas[:,gto.ANG_OF]
    ctr=m._bas[:,gto.NCTR_OF]
    if max(ell)>=len(PARITY) or m.cart:raise Reject("unsupported AO convention")
    if np.any(m._bas[:,gto.KAPPA_OF]!=0):raise Reject("spinor GTOs")
    if np.any(sl[:,1]==sl[:,0]):raise Reject("empty atom")
    # Confirm equality of the contracted functions on a mapped atom.
    shapes=[]
    for beg,end,_,_ in sl:
        shapes.append(tuple((int(ell[k]),int(ctr[k]),m.bas_exp(k).tobytes(),
                             m._libcint_ctr_coeff(k).tobytes()) for k in range(beg,end)))
    if any(shapes[j]!=shapes[i] for p in perms[1:] for i,j in enumerate(p)):
        raise Reject("center basis mismatch")
    p=np.asarray([v for l,n in zip(ell,ctr) for v in PARITY[l]*int(n)],dtype=int)
    labels=np.repeat(atom,(2*ell+1)*ctr)
    sign=1-2*(((flips<0).astype(int)@p.T)&1)
    move=np.arange(len(labels))+(start[perms[:,labels]]-start[labels])
    return move,sign,labels

def classify(C,move,sign,tol):
    k=abs(C).argmax(axis=0)
    peak=C[k,np.arange(C.shape[1])]
    if (peak==0).any():raise Reject("null orbital")
    tags=np.zeros(C.shape[1],int)
    deviation=0.
    for g in range(1,len(move)):
        cp=C[move[g],:]*sign[g,:,None]
        negative=(cp[k,np.arange(len(k))]*peak)<0
        delta=cp-C*(1-2*negative)
        deviation=max(deviation,float(np.max(np.max(abs(delta),axis=0)/abs(peak))))
        tags|=negative.astype(int)<<(g-1)
    if deviation>tol:raise Reject("mixed symmetry orbitals")
    return tags,deviation

def three_center(m,am,co,cv):
    """Packed lower triangle, then both sides of the MO transform."""
    pqL=df.incore.aux_e2(m,am,aosym="s2ij")
    lpq=np.asarray(pqL.T,order='C')
    mo=np.asarray(np.hstack((co,cv)),order='F')
    no=co.shape[1]
    return _ao2mo.nr_e2(lpq,mo,(0,no,no,mo.shape[1]),aosym='s2')

def fit(m,aux,flips,perms,co,cv,labels,info,*,full_aux=False):
    t=perf_counter()
    move,sign,atom=action(aux,flips,perms)
    reps=perms.min(axis=0)==np.arange(m.natm)
    r=np.where(reps[atom])[0]
    part=aux.copy(deep=False)
    part._bas=np.ascontiguousarray(aux._bas[reps[aux._bas[:,gto.ATOM_OF]]])
    size=np.bincount(perms.min(axis=0),minlength=m.natm)[atom[r]]
    nr=len(r);ng=len(flips)
    if nr!=part.nao:raise AssertionError("auxiliary layout")
    if m.nao**2*(aux.nao if full_aux else nr)*8>590e6:raise Reject("3c memory budget")
    m2=gto.intor_cross('int2c2e',part,aux)
    t1=perf_counter()
    if full_aux:raw=three_center(m,aux,co,cv)[r]
    else:raw=three_center(m,part,co,cv)
    t2=perf_counter()
    images=move[:,r]
    sig=sign[:,r]
    fixed=(images==r)
    scales=np.sqrt(size)
    result={}
    for h in np.unique(labels):
        char=np.r_[1,1-2*((h>>np.arange(ng-1))&1)]
        phase=char[:,None]*sig
        allowed=np.flatnonzero(np.all((phase==1)|~fixed,axis=0))
        cn=labels.ravel()==h
        if not len(allowed):
            result[int(h)]=np.zeros((cn.sum(),0))
            continue
        # V_h = W_h.T V W_h from representative rows only.
        a=allowed
        S=np.zeros((len(a),len(a)))
        sub=m2[a,:]
        for z in range(ng):
            S+=sub[:,images[z,a]]*phase[z,a]
        scale=scales[a]
        S*=scale[:,None]*scale[None,:]/ng
        chol=la.cholesky(S,lower=True,check_finite=True)
        idx=np.flatnonzero(cn)
        rhs=np.asarray(raw[np.ix_(a,idx)]*scale[:,None],order="F")
        result[int(h)]=la.solve_triangular(chol,rhs,lower=True,overwrite_b=True,check_finite=False).T
    t3=perf_counter()
    info.update(aux_reps=nr,naux=aux.nao,metric=t1-t,three_center=t2-t1,fit=t3-t2,
                factor_elements=sum(x.size for x in result.values()),nocc=co.shape[1],nvir=cv.shape[1])
    return result

def sum_numpy(factors,labels,eo,ev):
    """Small-system control: explicit four-index array from block Grams."""
    no,nv=labels.shape
    n=no*nv
    if 8*n*n>130e6:raise Reject("dense numpy reference limit")
    g=np.zeros((n,n))
    for h,T in factors.items():
        v=np.flatnonzero(labels.ravel()==h)
        g[np.ix_(v,v)]=T@T.T
    g=g.reshape(no,nv,no,nv)
    os=ss=0.
    for i in range(no):
        d=eo[i]+eo[None,:,None]-ev[:,None,None]-ev[None,None,:]
        a=g[i]/d
        val=np.einsum('ajb,ajb->',a,g[i])
        os+=val
        ss+=val-np.einsum('ajb,bja->',a,g[i])
    return float(os),float(ss)

def solve(mf,auxbasis,*,summation=sum_numpy,full_aux=False,tol=2e-12,fallback=True):
    t0=perf_counter()
    m=mf.mol
    if not mf.converged or m.spin or mf.mo_coeff.ndim!=2 or mf.mo_coeff.dtype!=np.float64:
        raise ValueError("requires converged real closed-shell canonical RHF")
    if not np.all(np.isin(mf.mo_occ,[0,2])) or not np.isfinite(mf.mo_coeff).all() or not np.isfinite(mf.mo_energy).all():
        raise ValueError("invalid canonical input")
    oc=mf.mo_occ==2
    eo,ev=mf.mo_energy[oc],mf.mo_energy[~oc]
    if not len(eo) or not len(ev) or min(ev)<=max(eo):raise ValueError("empty space or nonpositive gap")
    try:
        flips,perms=atom_group(m)
        move,sg,_=action(m,flips,perms)
        C=mf.mo_coeff
        tags,err=classify(C,move,sg,tol)
        aux=df.addons.make_auxmol(m,auxbasis)
        labels=tags[oc,None]^tags[None,~oc]
        info=dict(group=len(flips),mo_defect=err,setup=perf_counter()-t0)
        F=fit(m,aux,flips,perms,C[:,oc],C[:,~oc],labels,info,full_aux=full_aux)
        t1=perf_counter()
        os,ss=summation(F,labels,eo,ev)
        if not np.isfinite(os+ss):raise Reject("nonfinite contraction")
        info.update(energy=perf_counter()-t1)
        return Result(os+ss,os,ss,"full_aux" if full_aux else "sector",info)
    except (Reject,la.LinAlgError) as exc:
        if not fallback:raise
        spent=perf_counter()-t0
        res=direct(mf,auxbasis)
        res.route="fallback"
        res.info.update(reason=str(exc),screen_time=spent)
        return res
