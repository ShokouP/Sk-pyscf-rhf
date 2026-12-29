"""Restrict a representative-shell operator to the full symmetric commutant.
Only the group projector is factored. No singular direction of the ERI is screened."""
import ctypes as ct
import time
import numpy as np
from scipy import sparse as sp
from scipy.linalg.blas import dspmv
from engine import _LIB,ptr,I,Reject,density_guard

_pack=_LIB.pack_project
_pack.argtypes=[I,I,ptr,I,ptr,ptr,ptr,ptr,ptr]
_pack.restype=I
def demand(x,message):
    if not x:raise Reject(message)
def maxrow(A):
    return np.asarray(abs(A).sum(axis=1)).max().item()

def projector(c,outer):
    # Matrix of P_G in the orthonormal basis Z_H W_H^{-1/2}.
    # P_G X is H-invariant. One seed per pair orbit extracts its coordinates.
    r=c.r
    B=sp.eye(r,format="csr")
    i,j=divmod(c.seeds,c.n)
    for A in outer.factors:
        row,col=np.nonzero(A)
        count=np.bincount(row,minlength=c.n)
        width=int(count.max())
        demand(r*width**2<3_000_000,"projector workspace")
        ids=np.zeros((c.n,width),np.int32)
        a=np.zeros((c.n,width))
        idx=np.arange(len(row))-(np.cumsum(count)-count)[row]
        ids[row,idx]=col
        a[row,idx]=A[row,col]
        code=c.code[ids[i,:,None],ids[j,None,:]]
        weight=a[i,:,None]*a[j,None,:]
        u,k,l=np.nonzero((code!=0)&(weight!=0))
        q=code[u,k,l]
        B+=sp.csr_matrix((np.sign(q)*weight[u,k,l],(u,np.abs(q)-1)),shape=(r,r))
    w=np.sqrt(c.weight)
    B=B.tocoo()
    B.data*=w[B.row]/w[B.col]/(len(outer.factors)+1)
    return B.tocsr()

def sparse_basis(B,expected):
    # Tiny entries affect only the proposed block pattern. Verify against
    # all entries of the original B after assembling the orthonormal columns.
    pattern=B.copy()
    pattern.data[np.abs(pattern.data)<2e-13]=0.
    pattern.eliminate_zeros()
    n,L=sp.csgraph.connected_components(pattern,directed=False)
    r=len(L)
    sizes=np.bincount(L,minlength=n)
    demand(max(sizes)<=256,"unusually large projector block")
    order=np.argsort(L,kind="stable")
    offset=np.cumsum(sizes)-sizes
    loc=np.empty_like(order)
    loc[order]=np.arange(r)-offset[L[order]]
    b=B.tocoo()
    lr,lc=L[b.row],L[b.col]
    ind=[];col=[];values=[];a=0
    for width in np.unique(sizes):
        which=np.flatnonzero(sizes==width)
        dst=np.zeros(n,int)
        dst[which]=np.arange(len(which))
        k=(sizes[lr]==width)&(lr==lc)
        S=np.zeros((len(which),width,width))
        S[dst[lr[k]],loc[b.row[k]],loc[b.col[k]]]=b.data[k]
        S=(S+S.transpose(0,2,1))*.5
        rank=np.rint(np.trace(S,axis1=1,axis2=2)).astype(int)
        demand(np.all((0<=rank)&(rank<=width)),"local projector ranks")
        nodes=order[offset[which,None]+np.arange(width)]
        for _ in range(int(max(rank))):
            active=np.flatnonzero(rank>0)
            pv=S.diagonal(axis1=1,axis2=2)[active].argmax(axis=1)
            piv=S[active,pv,pv]
            demand(np.min(piv)>1e-8,"numerical pivot")
            Q=S[active,:,pv]/np.sqrt(piv[:,None])
            S[active]-=Q[:,:,None]*Q[:,None,:]
            rank[active]-=1
            ind.append(nodes[active].ravel())
            col.append(np.repeat(np.arange(a,a+len(active)),width))
            values.append(Q.ravel())
            a+=len(active)
    demand(a==expected and a>0,"full-group symmetric dimension")
    Y=sp.csr_matrix((np.concatenate(values),(np.concatenate(ind),np.concatenate(col))),shape=(r,a))
    Y.eliminate_zeros()
    err=maxrow(B-Y@Y.T)
    orth=maxrow(Y.T@Y-sp.eye(a,format="csr"))
    demand(max(err,orth)<=2e-11,"sparse projection verification")
    return Y,dict(blocks=int(n),max_block=int(max(sizes)),projector_inf=err,orth_inf=orth)

def pack_restricted(ap,T):
    n,r=T.shape
    C=T.tocsc()
    offsets=np.ascontiguousarray(C.indptr,np.int32)
    rows=np.ascontiguousarray(C.indices,np.int32)
    values=np.ascontiguousarray(C.data,np.float64)
    demand(ap.size==n*(n+1)//2 and ap.flags.c_contiguous and ap.dtype==np.float64,"input packing")
    tmp=np.empty(n)
    answer=np.zeros(r*(r+1)//2)
    code=_pack(n,r,ap.ctypes.data,len(values),offsets.ctypes.data,rows.ctypes.data,
               values.ctypes.data,tmp.ctypes.data,answer.ctypes.data)
    if code:raise ArithmeticError(f"sparse congruence error {code}")
    return answer

class Compact:
    def __init__(self,op):
        t=time.perf_counter()
        c=op.c
        B=projector(c,op.outer)
        Y,d=sparse_basis(B,op.outer.info["dimension"])
        T=sp.diags(np.sqrt(c.inv))@Y
        T=T.tocsr()
        start=time.perf_counter()
        p=pack_restricted(op.ap,T)
        self.info=op.info
        self.info["compact"]=dict(d,packed_dimension=T.shape[1],coefficients=T.nnz,
            transfer_bytes=sum(x.nbytes for x in [T.indptr,T.data,T.indices]),
            packed_bytes=p.nbytes,overlap_map_bytes=p.nbytes+op.ap.nbytes,
            total=time.perf_counter()-t,congruence=time.perf_counter()-start)
        self.c=c;self.d=op.defect
        self.ap=p;self.T=T;self.R=T.T
    def veff(self,mol=None,dm=None,dm_last=0,vhf_last=0,hermi=1):
        start=time.perf_counter()
        c=self.c
        if (dm is None or dm.shape!=(c.n,c.n) or dm.dtype!=np.float64 or hermi!=1):
            raise Reject("expected a real closed-shell density")
        z=np.bincount(c.addr,c.sg*dm.ravel(),minlength=c.r+1)[1:]
        x=self.R@z
        density_guard(c.lift(self.T@x)-dm,self.info,self.d)
        result=c.lift(self.T@dspmv(len(x),1.,self.ap,x,lower=0))
        self.info["updates"]+=1
        self.info["apply"]+=time.perf_counter()-start
        return result
