"""Recover a parity frame without assuming individual MO labels.
The projection estimate is conditional on exact isometries, not a rounding proof.
"""
import copy,time
from itertools import product
import numpy as np
from scipy.spatial.distance import cdist
from pyscf import gto,symm
from pyscf.symm.geom import detect_symm,as_subgroup
from rotations import matrices,shells
from sector import atom_group,action,Reject,direct
from hybrid import validate,hybrid

def align(m,C,tol=2e-12):
    # Use PySCF only to suggest an origin and axes. Independently check all
    # surviving signed permutations, including the actual basis below.
    top,center,axes=detect_symm(m._atom,m._basis,0)
    if top=="C1":raise Reject("C1")
    sub,R=as_subgroup(top,axes)
    if max(abs(R@R.T-np.eye(3)).ravel())>2e-13:raise Reject("nonorthogonal frame")
    X=(m.atom_coords()-center)@R.T
    symb=np.asarray([m.atom_symbol(i) for i in range(m.natm)])
    flips=[];perms=[]
    for op in product((1,-1),repeat=3):
        D=cdist(X*op,X)
        p=D.argmin(axis=1)
        if D[np.arange(len(X)),p].max()>tol:continue
        if not np.array_equal(symb[p],symb) or len(set(p))!=len(X):continue
        flips.append(op);perms.append(p)
    flips=np.array(flips)
    perms=np.array(perms)
    if len(flips)<2:raise Reject("no verified nontrivial parity frame")
    if not np.any(perms!=np.arange(m.natm)):raise Reject("no equivalent centers")
    group={tuple(g):p for g,p in zip(flips,perms)}
    for g,p in zip(flips,perms):
        for h,q in zip(flips,perms):
            if not np.array_equal(group.get(tuple(g*h)),p[q]):raise Reject("nonclosed group")
    # Symmetric rounding: first average, then assign equal magnitudes from a
    # single representative. Max displacement is reported separately.
    Y=np.zeros_like(X)
    for i in np.flatnonzero(perms.min(axis=0)==np.arange(m.natm)):
        a=np.mean(X[perms[:,i]]*flips,axis=0)
        a[np.any(flips[perms[:,i]==i]<0,axis=0)]=0.
        Y[perms[:,i]]=a*flips
    shift=float(np.linalg.norm(X-Y,axis=1).max())
    if shift>tol:raise Reject("coordinate displacement")
    b=m.copy(deep=True)
    b.set_geom_(Y,unit="Bohr",symmetry=False)
    g,p=atom_group(b)
    if not np.array_equal(g,flips) or not np.array_equal(p,perms):raise Reject("post-alignment group mismatch")
    move,sign,_=action(b,g,p)
    D=matrices(R,int(m._bas[:,gto.ANG_OF].max()))
    A=np.asarray(C,order="C").copy()
    for l,idx in shells(m)[2].items():
        if l:A[idx]=D[l]@A[idx]
    return b,A,move,sign,dict(suggested=str(top),subgroup=str(sub),n_ops=len(g),coordinate_shift=shift)

def norm(X):
    return float(np.linalg.norm(X,2)) if X.size else 0.

def parity(C,e,move,sign,S,*,capture=None):
    # The signed average is an orthogonal projector for each character.
    # An orthogonal change of basis within the supplied occupied (or virtual)
    # space is exact when its energy operator is transformed with it.
    acted=[C[p]*s[:,None] for p,s in zip(move,sign)]
    w=2**np.arange(len(acted)-1)
    Z=sum(float(t)*v for t,v in zip(w,acted[1:]))
    A=C.T@S@Z
    val,U=np.linalg.eigh((A+A.T)*.5)
    # Read character signs in a basis adapted by diagonalizing one linear
    # combination of the compressed group actions. Independently check them.
    R=C@U
    idx=np.argmax(abs(R),axis=0)
    peak=R[idx,np.arange(R.shape[1])]
    if min(abs(peak))<1e-14:raise Reject("vanishing column")
    phases=np.array([np.where(R[p[idx],np.arange(R.shape[1])]*s[idx]*peak<0,-1,1) for p,s in zip(move,sign)])
    code=w@(phases[1:]<0)
    if np.max(abs(val-w@phases[1:]))>1e-5:raise Reject("no nearly invariant orbital subspace")
    # Verify the group action for non-free generators, using signed AO
    # permutations, not an assumption that all sign combinations are valid.
    table={(p.tobytes(),s.tobytes()):j for j,(p,s) in enumerate(zip(move,sign))}
    for i,(p,u) in enumerate(zip(move,sign)):
        for j,(q,v) in enumerate(zip(move,sign)):
            k=table.get((q[p].tobytes(),(u*v[p]).tobytes()))
            if k is None or np.any(phases[i]*phases[j]!=phases[k]):raise Reject("not a character")
    projected=sum(R[p]*s[:,None]*a for p,s,a in zip(move,sign,phases))/len(move)
    if capture is not None:capture.append((projected,R-projected))
    K=U.T@(e[:,None]*U)
    off=K.copy()
    energy=np.empty_like(e)
    fitted=np.empty_like(R)
    for h in np.unique(code):
        j=np.flatnonzero(code==h)
        loc=np.ix_(j,j)
        ev,L=np.linalg.eigh(K[loc])
        off[loc]=0.
        fitted[:,j]=projected[:,j]@L
        energy[j]=ev
    return fitted,energy,dict(dC=norm(R-projected),C=norm(projected),dE=norm(off),
                              n_char=len(set(code)),orthogonality=norm(U.T@U-np.eye(len(e))))

def coulomb_bound(m):
    """Upper bound ||V^(-1/2) I||_F using only shell self integrals."""
    val=0.
    for k in range(m.nbas):
        A=m.intor_by_shell("int2e_sph",(k,k,k,k))
        d=np.einsum("iiii->i",A)
        if np.any(d<=0):raise Reject("invalid self repulsion")
        val+=np.sqrt(d).sum()
    return float(val)

def estimate(o,v,L,dmin,dmax,os,energy,*,gap0=None):
    if min(dmin,dmax)<=0 or os>=0 or energy>=0:raise Reject("invalid energy or gap")
    gap0=dmin if gap0 is None else gap0
    b1=L*(o["C"]*v["dC"]+o["dC"]*v["C"])
    b2=L*o["dC"]*v["dC"]
    h=2*(o["dE"]+v["dE"])
    M=(-dmax*os)**.25
    dg=2*M*(b1+b2)+(b1+b2)**2
    dg2=2*M*b2+(b1+b2)**2
    u=(-energy/gap0)**.5
    bound=2*u*np.sqrt(3.)*dg2+(np.sqrt(3.)*dg+h*u)**2/dmin
    return dict(estimate=float(bound),coulomb_norm=L,denominator_gap=dmin,denominator_max=dmax,
                factor_linear=b1,factor_quadratic=b2,nondiagonal=h,integral_change=dg,
                integral_higher=dg2,amplitude_norm_bound=u)

def projected_state(mf,*,capture=None):
    oc,eo,ev=validate(mf)
    m,C,move,sign,diag=align(mf.mol,mf.mo_coeff)
    S=m.intor_symmetric("int1e_ovlp")
    Co,Eo,o=parity(C[:,oc],eo,move,sign,S,capture=capture)
    Cv,Ev,v=parity(C[:,~oc],ev,move,sign,S,capture=capture)
    dmin=2*float(min(ev)-max(eo))
    dmax=2*float(max(ev)-min(eo))
    if 2*float(min(Ev)-max(Eo))<.999999*dmin:raise Reject("gap lost")
    L=coulomb_bound(m) if capture is None else None
    view=copy.copy(mf)
    view.mol=m
    view.mo_coeff=np.column_stack((Co,Cv))
    view.mo_energy=np.r_[Eo,Ev]
    diag.update(occ=o,vir=v,coulomb_norm=L,denominator_gap=dmin,denominator_max=dmax)
    return view,diag

def frame(mf,auxbasis,*,threshold=5e-11,fallback=True):
    t=time.perf_counter()
    info={}
    try:
        if not 0<=threshold<=5e-11:raise ValueError("threshold out of range")
        view,info=projected_state(mf)
        info["project_seconds"]=time.perf_counter()-t
        result=hybrid(view,auxbasis,allow_fallback=False)
        if result.route!="hybrid":raise Reject("projected character check failed")
        facts=estimate(info["occ"],info["vir"],info["coulomb_norm"],info["denominator_gap"],
                       info["denominator_max"],result.os,result.total)
        info.update(facts)
        if not np.isfinite(facts["estimate"]) or facts["estimate"]>threshold:raise Reject("projection bound")
        result.info.update(info)
        result.route="frame"
        return result
    except (Reject,np.linalg.LinAlgError,symm.geom.PointGroupSymmetryError) as exc:
        if not fallback:raise
        used=time.perf_counter()-t
        result=direct(mf,auxbasis)
        result.info.update(failed=info,reason=str(exc),screen_time=used)
        result.route="frame-fallback"
        return result
