"""Alternative partial-orbit count via cycle masks. No PySCF or four-index arrays."""
from collections import Counter
from fractions import Fraction

def require(ok,label):
    if not ok:raise ValueError(label)

def check_sign_table(P,flags,sizes):
    """Check the action on atom labels for the supplied sign group."""
    n=len(sizes)
    require(n and all(type(x) is int and x>0 for x in sizes),"shell multiplicities")
    require(len(P)==len(set(flags))==len(flags) and flags[0]==0,"group elements")
    require(P[0]==list(range(n)) and all(0<=f<8 for f in flags),"identity")
    for g in P:
        require(len(g)==n and all(-1<=x<n for x in g),"map domain")
        for j,k in enumerate(g):
            if k>=0:
                require(g[k]==j and sizes[j]==sizes[k],"inverse or shell count")
    index={f:i for i,f in enumerate(flags)}
    for a,g in zip(flags,P):
        for b,h in zip(flags,P):
            require((a^b) in index,"sign product")
            gh=P[index[a^b]]
            for j,k in enumerate(h):
                if k>=0 and g[k]>=0:require(gh[j]==g[k],"partial composition")

def lift(single,square):
    """Fixed unordered pairs. Products intersect masks, squares use the swap term."""
    c=Counter(square)
    for x,a in single.items():
        for y,b in single.items():
            c[x&y]+=a*b
    require(all(y%2==0 for y in c.values()),"integral pair count")
    return {mask:y//2 for mask,y in c.items()}

def cycle_masks(g,mask,sizes):
    """Fixed counts of g, g^2, g^4 on the complete cycles of the partial map g."""
    n=len(sizes)
    done=set()
    f={k:Counter() for k in (1,2,4)}
    for j in range(n):
        if j in done:continue
        i=j
        length=0
        support=mask[j]
        while i>=0 and i not in done:
            done.add(i)
            support &= mask[i]
            length+=1
            i=g[i]
        if i!=j:continue  # open chain
        for k,h in f.items():
            if k%length==0:h[support]+=length*sizes[j]
    return f

def classes(P,sizes):
    """R14. Assumes restrictions of a finite action, preserving within-atom slots."""
    domains=[sum((g[j]>=0)<<i for i,g in enumerate(P)) for j in range(len(sizes))]
    total=Fraction(0)
    for g in P:
        f=cycle_masks(g,domains,sizes)
        fixed=lift(lift(f[1],f[2]),lift(f[2],f[4]))
        total+=sum(Fraction(v,key.bit_count()) for key,v in fixed.items())
    require(total.denominator==1,"integral class count")
    return total.numerator

def certify(report):
    P=report["atom_images"]
    sizes=report["shell_multiplicities"]
    check_sign_table(P,report["flags"],sizes)
    valid=[sum(j>=0 for j in g) for g in P]
    require(len(P)==report["operations"] and valid==report["group_domains"]
            and sum(valid)==report["matched"],"match totals")
    require(0<=report["max_displacement"]<=4e-12,"match distance")
    calls=classes(P,sizes)
    require(calls==report["calls"],"independent count")
    if report["policy"]=="count":require(calls==min(report["candidate_calls"]),"frame choice")
    p=sum(sizes)*(sum(sizes)+1)//2
    return calls,p*(p+1)//2
