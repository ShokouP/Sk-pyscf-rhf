"""Finite monomial groups in a real spherical GTO basis.
Character multiplicities computed with integer traces. ATG costs use the 3 by 4 rectangle.
"""
from dataclasses import dataclass
import math
from itertools import product
import numpy as np
from pyscf import gto
from pyscf.symm.param import SPHERIC_GTO_PARITY_ODD as PARITY
from sector import Reject
from rotations import shells

@dataclass
class Op:
    flip: tuple
    swap: bool
    atom: np.ndarray
    shell: np.ndarray
    move: np.ndarray
    sign: np.ndarray
    @property
    def trace(self):
        return int(self.sign[self.move==np.arange(len(self.sign))].sum())

@dataclass
class Group:
    name:str
    ops:list
    types:list
    score:tuple    # outward rounded integer multiples of 2^-52
    size:int       # dimension of invariant *symmetric* real densities
    @property
    def order(self):return len(self.ops)
    @property
    def budget(self):return self.score[0]/2**52 if self.score else None
    def summary(self):
        record=dict(name=self.name,order=int(self.order),types=[list(t) for t in self.types],
                    score=list(self.score) if self.score else None,atg=self.budget,dimension=int(self.size))
        if self.score:record.update(layout(self.types))
        return record

def shell_swap(l):
    if l==1:return [1,0,2],[1,1,1]
    move=[];sg=[]
    for m in range(-l,l+1):
        k=abs(m)
        if k%2:
            move.append(l-m);sg.append((-1)**((k-1)//2))
        else:
            move.append(l+m);sg.append((-1)**(k//2+(m<0)))
    return move,sg

def operations(m):
    if m.cart or m.nbas>=512 or m.nao>1000 or np.any(m._bas[:,gto.KAPPA_OF]) or m.has_ecp():
        raise Reject("only ordinary all-electron spherical molecular bases")
    X=m.atom_coords()
    sy=[m.atom_symbol(i) for i in range(len(X))]
    bypos={(a,*p):i for i,(a,p) in enumerate(zip(sy,X))}
    if len(bypos)!=len(X) or not np.isfinite(X).all():raise Reject("invalid or coinciding centers")
    sl,shapes,blocks=shells(m)
    shatom=m._bas[:,gto.ATOM_OF]
    aoatom=np.repeat(np.arange(m.natm),sl[:,3]-sl[:,2])
    sign_table=np.empty((m.nao,3),dtype=int)
    switch=np.empty(m.nao,int);phase=np.empty(m.nao,int)
    for l,ids in blocks.items():
        if l>=len(PARITY):raise Reject("angular momentum outside parity table")
        sign_table[ids]=PARITY[l]
        p,q=shell_swap(l)
        switch[ids]=ids[:,p];phase[ids]=q
    plain=np.arange(m.nao);ones=np.ones(m.nao,int)
    gens=[]
    for swap in (False,True):
        orient=X[:,[1,0,2]] if swap else X
        idx,sg=(switch,phase) if swap else (plain,ones)
        for flip in product((1,-1),repeat=3):
            try:perm=np.asarray([bypos[(a,*x)] for a,x in zip(sy,orient*flip)],int)
            except KeyError:continue
            if any(shapes[i]!=shapes[p] for i,p in enumerate(perm)):continue
            sc=np.arange(m.nbas)+(sl[perm[shatom],0]-sl[shatom,0])
            mv=idx+(sl[perm[aoatom],2]-sl[aoatom,2])
            par=(sign_table[idx]@(np.asarray(flip)<0))&1
            gens.append(Op(flip,swap,perm,sc,mv,sg*(1-2*par)))
    if not gens or gens[0].flip!=(1,1,1) or gens[0].swap:raise Reject("identity missing")
    return gens

def root7(n):
    """Integer floor of a seventh root, including exact endpoint checks."""
    if n<0:raise ValueError(n)
    if n<=1:return n
    h=1<<((n.bit_length()+6)//7)
    while True:
        q=(6*h+n//(h**6))//7
        if q>=h:break
        h=q
    assert h**7<=n<(h+1)**7
    return h

def score(types,power=10):
    low=high=0
    for d,m in types:
        k=(d**6*m**power)<<(52*7)
        a=root7(k);low+=a;high+=a+int(a**7<k)
    return low,high

def layout(types):
    # Transposing each input multiplicity block represents the same map
    # on symmetric densities. The rank cut below is for arbitrary extensions.
    lo,hi=score(types,8)
    r=sum(m*(m+1)//2 for d,m in types)
    return dict(transposed=[lo,hi],symmetric_budget=lo/2**52,cut=r**(4/7))

def multiplicities(K,t=None):
    # K is the subgroup of sign flips. A swapping involution t normalizes it.
    # Every character of K extends to {+1,-1}^3; remove duplicates on restriction.
    a=len(K)
    chars={tuple(math.prod(x for x,v in zip(k.flip,bits) if v) for k in K)
           for bits in product((0,1),repeat=3)}
    assert len(chars)==a
    mult={}
    for c in chars:
        z=sum(f*k.trace for f,k in zip(c,K))
        assert z>=0 and z%a==0
        mult[c]=z//a
    if t is None:return sorted((1,m) for m in mult.values() if m)
    which={k.flip:i for i,k in enumerate(K)}
    conj=[which[(x.flip[1],x.flip[0],x.flip[2])] for x in K]
    tktr=[]
    for k in K:
        v=t.move[k.move]
        tktr.append(int((k.sign*t.sign[k.move])[v==np.arange(len(v))].sum()))
    types=[]
    for c,m in mult.items():
        if not m:continue
        twin=tuple(c[i] for i in conj)
        if twin!=c:
            assert m==mult[twin]
            if twin>c:types.append((2,m))
        else:
            z=sum(h*q for h,q in zip(c,tktr))
            assert z%a==0 and abs(z//a)<=m and (m+z//a)%2==0
            types.extend((1,k) for k in [(m+z//a)//2,(m-z//a)//2] if k)
    return sorted(types)

def group(name,ops):
    K=[t for t in ops if not t.swap]
    t=next((x for x in ops if x.swap and x.flip[0]==x.flip[1]),None)
    if len(K)!=len(ops) and (t is None or len(ops)!=2*len(K)):
        raise Reject("not a split extension")
    types=multiplicities(K,t)
    assert sum(d*m for d,m in types)==len(K[0].move)
    size=sum(m*(m+1)//2 for d,m in types)
    return Group(name,ops,types,score(types),size)

def ordinary_group(name,ops):
    # Dimension by trace on Sym^2, without roots or irrep decomposition.
    t=0
    for op in ops:
        v=op.move[op.move]
        trace2=(op.sign*op.sign[op.move])[v==np.arange(len(v))].sum()
        t+=op.trace**2+int(trace2)
    assert t%(2*len(ops))==0
    return Group(name,ops,[],(),t//(2*len(ops)))

def choices(m,make=group):
    ops=operations(m)
    K=[t for t in ops if not t.swap]
    result=[make("identity",K[:1])]
    if len(K)>1:result.append(make("flips",K))
    if len(ops)>len(K) and any(x.swap and x.flip[0]==x.flip[1] for x in ops):
        result.append(make("extended",ops))
    return result

def choose(m,mode="atg"):
    gs=choices(m,group if mode=="atg" else ordinary_group)
    if mode=="order":chosen=max(gs,key=lambda x:x.order)
    elif mode=="size":chosen=min(gs,key=lambda x:(x.size,-x.order))
    elif mode=="plain":chosen=gs[0]
    elif mode=="axis":chosen=next((x for x in gs if x.name=="flips"),gs[0])
    elif mode=="atg":
        ordered=sorted(gs,key=lambda x:(x.score[1],x.size,-x.order))
        chosen=ordered[0]
        for alt in ordered[1:]:
            if chosen.score[1]>alt.score[0] and chosen.types!=alt.types:
                raise Reject("ATG cost intervals overlap")
    else:raise ValueError(mode)
    return chosen,gs

class Coordinates:
    """Integer orbit coordinates for a real invariant symmetric density."""
    def __init__(self,g):
        n=len(g.ops[0].move)
        best=np.full((n,n),n*n,np.int32)
        val=np.zeros_like(best)
        for op in g.ops:
            a=op.move[:,None];b=op.move[None,:]
            label=np.maximum(a,b)*n+np.minimum(a,b)
            sign=op.sign[:,None]*op.sign[None,:]
            smaller=label<best
            val[(label==best)&(sign!=val)]=0
            val[smaller]=sign[smaller]
            best[smaller]=label[smaller]
        # A nontrivial sign in a stabilizer kills the entire pair coordinate.
        seeds=np.unique(best[val!=0])
        lookup=np.zeros(n*n,np.int32)
        lookup[seeds]=np.arange(1,len(seeds)+1)
        code=val*lookup[best]
        if len(seeds)!=g.size or not np.array_equal(code,code.T):raise ArithmeticError("invariant dimension")
        self.n=n;self.r=len(seeds)
        self.code=np.ascontiguousarray(code,dtype=np.int32)
        self.addr=np.abs(code.ravel())
        self.sg=np.sign(code.ravel()).astype(float)
        self.weight=np.bincount(self.addr,minlength=self.r+1)[1:].astype(float)
        assert min(self.weight)>0 and np.array_equal(code.ravel()[seeds],np.arange(1,self.r+1))
        self.seeds=seeds
        self.inv=1./self.weight
        self.shellmap=np.ascontiguousarray([o.shell for o in g.ops],dtype=np.int32)
    def reduce(self,D):
        return np.bincount(self.addr,self.sg*D.ravel(),minlength=self.r+1)[1:]*self.inv
    def lift(self,x):
        return (self.sg*np.concatenate(([0.],x))[self.addr]).reshape(self.n,self.n)
    def apply(self,D):
        return self.lift(self.reduce(D))
    def diagnose(self,op):
        # Columns of Z are fixed by the induced signed pair permutations.
        q=self.code[np.ix_(op.move,op.move)]*op.sign[:,None]*op.sign[None,:]
        assert np.array_equal(q,self.code)
