"""Dense rotations restricted to two-index matrices. No rotation of a four-index array."""
import math
from dataclasses import dataclass
import numpy as np
from pyscf import gto
from rotations import matrices,isometries,shells
from channels import score,layout,Reject

def require(cond,msg):
    if not cond:raise Reject(msg)

def signed(op):
    a=np.eye(3)
    if op.swap:a=a[[1,0,2]]
    return np.asarray(op.flip)[:,None]*a

def disjoint_witness(m,P,h):
    # Two s functions at distinct centers. If possible mark the second
    # center by using its second radial function. Test the unordered stabilizer.
    radial=np.bincount(m._bas[:,gto.ATOM_OF],
                    weights=m._bas[:,gto.NCTR_OF]*(m._bas[:,gto.ANG_OF]==0),minlength=m.natm)
    outsider=np.ones(len(P),bool)
    outsider[h]=False
    for i in np.flatnonzero(radial):
        for j in np.flatnonzero(radial):
            if i==j:continue
            stab=(P[:,i]==i)&(P[:,j]==j)
            second=int(radial[j]>1)
            if not second:stab|=(P[:,i]==j)&(P[:,j]==i)
            if not (stab&outsider).any():
                return dict(centers=[int(i),int(j)],s_indices=[0,second],stabilizer=int(stab.sum()))
    return None

def finite_table(m,H,tol=4e-12):
    """Nonlinear geometry. A permutation and determinant determine an isometry."""
    X=m.atom_coords()
    X-=X.mean(axis=0)
    if len(X)<3:raise Reject("need a nonlinear geometry")
    expected={tuple(a.atom) for a in H.ops}
    v=isometries(m,tol=tol)
    if len(v)<=len(expected):raise Reject("no additional equivalent centers")
    require(len(v)<=48,"too many rotations")
    _,s,R=np.linalg.svd(X,full_matrices=False)
    require(s[1]>1e-6,"collinear")
    planar=s[2]<=tol
    reflect=np.eye(3)-2*np.outer(R[-1],R[-1])
    bykey={}
    for p,A in v.items():
        det=1 if np.linalg.det(A)>0 else -1
        bykey[p,det]=A
        if planar:bykey[p,-det]=A@reflect
    hs=[]
    for op in H.ops:
        q=signed(op);key=(tuple(op.atom),int(np.linalg.det(q)))
        require(key in bykey and np.max(abs(bykey[key]-q))<=4e-12,"missing subgroup action")
        bykey[key]=q
        hs.append(key)
    ids={x:i for i,x in enumerate(bykey)}
    h=[ids[k] for k in hs]
    P=np.asarray([x[0] for x in bykey])
    parity=np.asarray([x[1] for x in bykey])
    Q=np.asarray(list(bykey.values()))
    n=len(P)
    require(1<=n<=48 and h[0]==0 and n%len(h)==0,"unsupported order")
    defect=float(np.max(np.linalg.norm(X@Q.transpose(0,2,1)-X[P],axis=-1)))
    require(defect<=tol and np.max(abs(Q@Q.transpose(0,2,1)-np.eye(3)))<1e-12,"isometry residual")
    try:
        T=np.array([[ids[tuple(p[q]),int(a*b)] for q,b in zip(P,parity)] for p,a in zip(P,parity)])
    except KeyError:raise Reject("not closed on centers") from None
    multdef=float(np.max(abs(Q[:,None]@Q[None,:]-Q[T])))
    require(multdef<4e-12 and np.array_equal(T[0],np.arange(n)),"matrix group residual")
    reps=[];seen=set()
    for i in range(n):
        if i not in seen:
            reps.append(i)
            seen.update(T[i,h])
    require(len(reps)*len(h)==n and len(seen)==n,"cosets")
    info=dict(order=n,num_atom_perms=len(v),subgroup=len(h),cosets=len(reps),
              witness=disjoint_witness(m,P,h),
              coordinate_defect=defect,product_defect=multdef)
    return P,Q,T,reps,info

def rational_table(T):
    """Propose central character rows numerically, accept only exact integer witnesses."""
    n=len(T)
    inv=np.argmin(T,axis=1)
    ix=np.full(n,-1)
    sets=[]
    for i in range(n):
        if ix[i]>=0:continue
        cl=np.unique(T[T[:,i],inv])
        ix[cl]=len(sets)
        sets.append(cl)
    require(np.array_equal(ix,ix[inv]),"some class is not inverse stable")
    k=len(sets)
    size=np.asarray(list(map(len,sets)),np.int64)
    # N[i,j,r] counts pairs with product equal to one specified member of C_r.
    ind=(np.arange(k)[:,None]==ix[None,:]).astype(np.int64)
    N=np.empty((k,k,k),np.int64)
    for r,C in enumerate(sets):
        N[:,:,r]=ind@(T==C[0]).astype(np.int64)@ind.T
    B=N.transpose(0,2,1)*np.sqrt(size[:,None]/size[None,:])
    require(np.max(abs(B-B.transpose(0,2,1)))<1e-10,"inconsistent class ring")
    for p in (1,2,3,4):
        weights=(np.arange(1,k+1)**p)%101
        val,V=np.linalg.eigh(np.einsum("i,ijk->jk",weights,B))
        if k<=1 or min(np.diff(val))>1e-6:break
    else:raise Reject("failed to separate class eigenvectors")
    W=np.rint(np.einsum("jl,ijk,kl->li",V,B,V)).astype(np.int64)
    require(np.all(W[:,0]==1) and
            np.array_equal(np.einsum("ijr,lr->lij",N,W),W[:,:,None]*W[:,None,:]),
            "nonintegral central characters")
    den=np.sum(W*W*(n//size),axis=1)
    d=np.array([math.isqrt(n*n//int(z)) for z in den])
    require(np.all(d*d*den==n*n) and np.all((d[:,None]*W)%size==0),"nonrational characters")
    char=(d[:,None]*W//size)[:,ix]
    require(np.array_equal(char@char.T,n*np.eye(k,dtype=np.int64)),"character orthogonality")
    require(np.all(char[:,T.diagonal()].sum(axis=1)==n),"not all representations of real type")
    return char

def full_types(m,P,Q,T):
    char=rational_table(T)
    L=m._bas[:,gto.ANG_OF]
    na=m._bas[:,gto.NCTR_OF]
    loc=m._bas[:,gto.ATOM_OF]
    det=np.where(np.linalg.det(Q)>0,1,-1)
    u=det*np.trace(Q,axis1=1,axis2=2)-1
    a=np.rint(u).astype(np.int64)
    require(np.max(abs(a-u))<=1e-10,"nonintegral rotation angles")
    z=np.ones((int(max(L))+1,len(Q)),np.int64)
    aa,bb=2,a
    for l in range(1,len(z)):
        z[l]=z[l-1]+bb
        aa,bb=bb,a*bb-aa
    z*=det[None,:]**np.arange(len(z))[:,None]
    fixed=(P[:,loc]==loc)
    tr=(z[L].T*fixed*na).sum(axis=1)
    u=char@tr
    require(np.all(u>=0) and np.all(u%len(T)==0),"multiplicities")
    types=sorted((int(d),int(w)) for d,w in zip(char[:,0],u//len(T)) if w)
    require(sum(d*v for d,v in types)==m.nao,"AO dimension")
    return types

def matrix(m,Q,P,sl,blocks):
    # Column j is the image of AO j. Orthogonal in AO coefficient coordinates.
    ds=matrices(Q,max(blocks))
    atoms=np.repeat(np.arange(m.natm),sl[:,3]-sl[:,2])
    move=np.arange(m.nao)+(sl[P[atoms],2]-sl[atoms,2])
    A=np.zeros((m.nao,m.nao))
    for l,ii in blocks.items():
        A[move[ii][:,:,None],ii[:,None,:]]=ds[l]
    return A

@dataclass
class Cosets:
    perms:np.ndarray
    factors:list
    info:dict

    def apply(self,D):
        # Input already fixed by H. Representatives are of left cosets gH.
        out=D.copy()
        for A in self.factors:out+=A@D@A.T
        return out*(1./(1+len(self.factors)))

def quotient(m,H,metric=True):
    P,Q,T,reps,info=finite_table(m,H)
    sl,shapes,blocks=shells(m)
    if any(shapes[k]!=shapes[l] for p in P for k,l in enumerate(p)):
        raise Reject("unequal shell lists")
    if metric:
        ty=full_types(m,P,Q,T)
        lo,hi=score(ty)
        if hi>=H.score[0]:raise Reject("no certified decrease of the ATG cost")
        info.update(types=ty,score=[lo,hi],atg=lo/2**52,dimension=sum(t*(t+1)//2 for d,t in ty),
                    **layout(ty))
    where=m._bas[:,gto.ATOM_OF]
    perms=np.ascontiguousarray(np.arange(m.nbas)+(sl[P[:,where],0]-sl[where,0]),dtype=np.int32)
    factors=[matrix(m,Q[i],P[i],sl,blocks) for i in reps[1:]]
    return Cosets(perms,factors,info)
