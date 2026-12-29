"""Stream the direct and exchange energies over sector Grams. No T2 allocations."""
from pathlib import Path
import ctypes as ct
import os
import numpy as np
from sector import Reject
P=Path(__file__).resolve().parent
dll=ct.CDLL(str(P/"work"/("fold.dll" if os.name=="nt" else "fold.so")))
reduce=dll.reduce_mp2
reduce.restype=None
reduce.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*7

def sum_packed(factors,labels,eo,ev):
    no,nv=labels.shape
    if no*nv>=2**30 or no*nv==0 or eo.shape!=(no,) or ev.shape!=(nv,):
        raise ValueError("input shape")
    if not np.array_equal(labels,(labels[:,0,None]^labels[None,0,:]^labels[0,0])):
        raise ValueError("exchange closure requires xor labels")
    keys=sorted(factors)
    if set(keys)!=set(np.unique(labels)):raise ValueError("incomplete factors")
    loc=[np.flatnonzero(labels.ravel()==h) for h in keys]
    n=np.array([len(v) for v in loc],dtype=np.int32)
    if sum(int(x)**2 for x in n)*8>280_000_000:raise Reject("packed Gram budget")
    ia=np.concatenate(loc).astype(np.int32)
    within=np.empty((no*nv,2),dtype=np.int32)
    offset=np.empty(no*nv,dtype=np.int64)
    gram=[]
    for k,(h,v) in enumerate(zip(keys,loc)):
        T=factors[h]
        if T.ndim!=2 or T.shape[0]!=len(v) or T.dtype!=np.float64:raise ValueError("factor shape/type")
        within[v,0]=k
        within[v,1]=np.arange(len(v))
        offset[v]=np.arange(len(v),dtype=np.int64)*len(v)
        gram.append(np.ascontiguousarray(T@T.T))
    gap=np.ascontiguousarray(eo[:,None]-ev[None,:],dtype=np.float64)
    if np.max(gap)>=0 or not np.isfinite(gap).all():raise ValueError("nonnegative denominator")
    ptrs=np.array([g.ctypes.data for g in gram],dtype=np.uintp)
    out=np.zeros(2)
    reduce(len(n),nv,*(a.ctypes.data for a in (n,ia,offset,within,gap,ptrs,out)))
    return tuple(map(float,out))
