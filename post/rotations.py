"""Exact-isometry formulas with conservative floating-point checks.
Any accepted operation is a witness by itself. Group closure is not required.
"""
from collections import defaultdict
import warnings
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
from pyscf import gto,df
from pyscf.ao2mo import _ao2mo
from pyscf.symm.Dmatrix import Dmatrix
from sector import Reject

def frame(a,b):
    u=a/np.linalg.norm(a)
    v=b-u*(u@b)
    v/=np.linalg.norm(v)
    return np.column_stack((u,v,np.cross(u,v)))

def isometries(m,tol=4e-12):
    """Discover a set of nuclear isometries. Coordinates in bohr."""
    X=m.atom_coords()
    X-=X.mean(axis=0)
    n=len(X)
    sym=np.array([m.atom_symbol(k) for k in range(n)])
    if not n or not np.isfinite(X).all():raise Reject("invalid centers")
    ops={tuple(range(n)):np.eye(3)}
    if n<2:return ops
    r=np.linalg.norm(X,axis=1)
    a=r.argmax()
    if r[a]<1e-7:return ops
    d=np.linalg.norm(np.cross(X[a],X),axis=1)
    b=d.argmax()
    if d[b]<1e-7:return ops  # let the axis method handle linear molecules
    F=frame(X[a],X[b])
    sep=np.linalg.norm(X[a]-X[b])
    for k in np.flatnonzero((sym==sym[a])&(abs(r-r[a])<=2*tol)):
        for l in np.flatnonzero((sym==sym[b])&(abs(r-r[b])<=2*tol)):
            if k==l or abs(np.linalg.norm(X[k]-X[l])-sep)>2*tol:continue
            W=frame(X[k],X[l])
            for direction in (1.,-1.):
                Q=(W*[1.,1.,direction])@F.T
                if np.max(abs(Q@Q.T-np.eye(3)))>8e-14:continue
                dist=cdist(X@Q.T,X)
                p=np.argmin(dist,axis=1)
                if max(dist[np.arange(n),p])>tol:continue
                if not np.array_equal(sym[p],sym) or len(set(p))!=n:continue
                ops.setdefault(tuple(map(int,p)),Q)
    return ops

def shells(m):
    sl=m.aoslice_by_atom()
    angular=m._bas[:,gto.ANG_OF]
    ctr=m._bas[:,gto.NCTR_OF]
    blocks=defaultdict(list)
    by_center=[]
    for a,(lo,hi,i,j) in enumerate(sl):
        if lo==hi:raise Reject("empty shell list")
        lines=[]
        for k in range(lo,hi):
            l=int(angular[k]);n=int(ctr[k])
            step=2*l+1
            lines.append((l,n,m.bas_exp(k).tobytes(),m._libcint_ctr_coeff(k).tobytes()))
            for _ in range(n):
                blocks[l].append(np.arange(i,i+step))
                i+=step
        if i!=j:raise Reject("unexpected AO convention")
        by_center.append(tuple(lines))
    return sl,by_center,{l:np.asarray(v) for l,v in blocks.items()}

def matrices(Q,lmax):
    s=1 if np.linalg.det(Q)>0 else -1
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Gimbal lock.*")
        angles=Rotation.from_matrix(s*Q).as_euler("ZYZ")
    ds=[s**l*Dmatrix(l,*angles,reorder_p=True) for l in range(lmax+1)]
    if lmax and (not np.isfinite(ds[1]).all() or np.max(abs(ds[1]-Q))>2e-12):
        raise Reject("rotation convention or roundoff")
    if any(np.max(abs(v.T@v-np.eye(len(v))))>2e-12 for v in ds):
        raise Reject("unstable spherical representation")
    return ds

def rotated_coeff(C,primal,p,D):
    sl,_,blocks=primal
    center=np.repeat(np.arange(len(sl)),sl[:,3]-sl[:,2])
    move=np.arange(C.shape[0])+sl[p[center],2]-sl[center,2]
    B=C[move]
    for l,idx in blocks.items():
        if l:B[idx]=D[l].T@B[idx]
    return np.asarray(B,order="F")

def aux_rotate(raw,aux,k,D):
    # raw is one auxiliary atom in the common source orientation.
    start,end=aux.aoslice_by_atom()[k,:2]
    i=0
    for l,n in aux._bas[start:end][:,[gto.ANG_OF,gto.NCTR_OF]]:
        width=2*l+1
        if l:
            v=raw[i:i+n*width].reshape(n,width,-1)
            v[:]=D[l]@v
        i+=n*width
    assert i==len(raw)

def representative_3c(m,aux,co,cv,targets,info,ops=None):
    """Return all requested atoms in AO order, no MO representation hypothesis."""
    if m.cart or aux.cart or m.natm!=aux.natm:raise Reject("requires paired spherical centers")
    if ops is None:ops=isometries(m)
    primal=shells(m)
    sl,sig,_=shells(aux)
    shells_p=primal[1]
    if any(shells_p[j]!=shells_p[i] or sig[j]!=sig[i] for p in ops for i,j in enumerate(p)):
        raise Reject("mapped centers have unequal basis")
    if not np.array_equal(aux.atom_coords(),m.atom_coords()):raise Reject("auxiliary center positions")
    # Only use actual witnessed source-target permutations. Choose a source
    # among target centers. Identity on each source avoids any rotation.
    targets=list(map(int,targets))
    if not targets or targets!=sorted(set(targets)):raise ValueError("ordered targets")
    todo=set(targets)
    assignments={}
    for a in targets:
        if a not in todo:continue
        for p,Q in ops.items():
            if p[a] in todo:
                assignments[p[a]]=(a,p,Q)
                todo.remove(p[a])
    assert not todo
    reps=sorted(set(k[0] for k in assignments.values()))
    subset=aux.copy(deep=False)
    subset._bas=np.ascontiguousarray(aux._bas[np.isin(aux._bas[:,gto.ATOM_OF],reps)])
    nr=subset.nao
    if nr*m.nao**2*8>590e6:raise Reject("representative integral budget")
    lpq=np.ascontiguousarray(df.incore.aux_e2(m,subset,aosym="s2ij").T)
    no=co.shape[1];nv=cv.shape[1]
    M=np.asarray(np.column_stack((co,cv)),order='F')
    ranges={}
    i=0
    for k in reps:
        j=i+sl[k,3]-sl[k,2]
        ranges[k]=slice(i,j)
        i=j
    assert nr==i
    def mo_transform(t,C):
        return _ao2mo.nr_e2(t,C,(0,no,no,M.shape[1]),aosym="s2")
    unrotated=mo_transform(lpq,M)
    if len(reps)==len(targets):
        info.update(computed_aux=int(nr),targets=int(nr),operations=len(ops),rotations=0)
        return unrotated
    lmax=int(max(m._bas[:,gto.ANG_OF].max(),aux._bas[:,gto.ANG_OF].max()))
    transforms={}
    out=np.empty((sum(sl[a,3]-sl[a,2] for a in targets),no*nv))
    front=0;maxmisfit=0.
    X=m.atom_coords();X-=X.mean(axis=0)
    for dest in targets:
        a,p,Q=assignments[dest]
        pos=ranges[a]
        if a==dest:
            block=unrotated[pos]
        else:
            if p not in transforms:
                D=matrices(Q,lmax)
                P=np.asarray(p)
                maxmisfit=max(maxmisfit,float(np.max(np.linalg.norm(X@Q.T-X[P],axis=1))))
                transforms[p]=(D,rotated_coeff(M,primal,P,D))
            D,C=transforms[p]
            block=mo_transform(lpq[pos],C)
            aux_rotate(block,aux,a,D)
        out[front:front+len(block)]=block
        front+=len(block)
    info.update(computed_aux=int(nr),targets=len(out),operations=len(ops),rotations=len(transforms),max_displacement=maxmisfit)
    return out
