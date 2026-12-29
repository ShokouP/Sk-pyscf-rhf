"""Exhaust all invariant symmetric density columns on small examples.
Check energies and gradients separately, using unfurled ERIs on original coordinates.
"""
from shared import *
from channels import choices,Coordinates,shell_swap
from rotations import matrices
import argparse,gc
DZ,TZ="cc-pvdz","cc-pvtz"
CORE=[("water",DZ),("methane",DZ),("square",DZ),("ethylene",TZ),
      ("benzene",DZ),("rotated_benzene",DZ),("distorted_benzene",DZ),
      ("ethane00",TZ),("ethane30",TZ),("ethane60",TZ)]

def native_trace(n,eri):
    i,j=np.tril_indices(n)
    k=np.arange(len(i))
    return float(np.dot(eri.ravel()[k*(k+3)//2],2-(i==j).astype(int)))

def ratio(E):
    n=len(E)
    i,j=np.tril_indices(n)
    w=np.sqrt(2-(i==j).astype(float))
    A=E-.25*(E.transpose(0,2,1,3)+E.transpose(0,2,3,1))
    mat=A[i[:,None],j[:,None],i,j]*np.outer(w,w)
    eigen=np.linalg.eigvalsh(mat)
    tau=float(np.einsum("ijij",E))
    rho=float(max(abs(eigen[0]),abs(eigen[-1]))/tau)
    if rho>1-.5/n+1e-12:raise ArithmeticError("operator bound")
    return rho

def operators():
    rng=np.random.default_rng(471129)
    swap=[]
    for l,d in enumerate(matrices(np.array([[0.,1,0],[1.,0,0],[0,0,1]]),7)):
        p,q=shell_swap(l)
        swap.append(float(np.max(abs(d-np.eye(len(d))[:,p]*q))))
    if max(swap)>1e-13:raise ArithmeticError("angular phases")
    rows=[]
    for name,bas in [("water",DZ),("tilted",DZ),("methane",DZ),("water",TZ),("square",DZ)]:
        m=molecule(SERIES[name][0],bas)
        n=m.nao
        all_columns=n<=35
        if all_columns:
            E=m.intor("int2e",aosym="s1")
            T=(E-.5*E.transpose(0,2,1,3)).reshape(n*n,n*n)
            tau=float(np.einsum("ijij",E))
            rho=ratio(E)
        else:
            eri=m.intor("int2e",aosym="s8")
            tau=native_trace(n,eri)
            rho=None
        for g in choices(m):
            A=Map(m,g)
            if abs(A.info["pair_trace"]/tau-1)>1e-11:raise ArithmeticError("trace error")
            c=A.c
            for op in g.ops:c.diagnose(op)
            worst=0.
            if all_columns:
                Z=np.array([c.lift(x).ravel() for x in np.eye(c.r)])
                raw=Z@T.T
                new=np.array([c.lift(A.action(x)).ravel() for x in np.eye(c.r)])
                worst=float(np.max(abs(raw-new)))
            for _ in range(3):
                D=c.apply(rng.normal(size=(n,n)))
                if all_columns:ref=(T@D.ravel()).reshape(n,n)
                else:
                    j,k=scf.hf.dot_eri_dm(eri,D,hermi=1)
                    ref=j-.5*k
                worst=max(worst,float(np.max(abs(A.veff(m,D)-ref))))
            if not worst<=3e-11:raise ArithmeticError((name,worst))
            rejected=False
            if g.order>1 and g.size<n*(n+1)//2:
                x=rng.standard_normal((n,n))
                try:A.veff(m,(x+x.T)*.5)
                except Reject:rejected=True
                if not rejected:raise ArithmeticError("missed broken density")
            rows.append(dict(case=name,basis=bas,order=g.order,dim=g.size,types=g.types,
                   columns=c.r if all_columns else 0,random=3,max_error=worst,
                   pair_trace=A.info["pair_trace"],native_trace=tau,norm_ratio=rho,
                   bad_density_rejected=rejected,quartet_calls=A.info["calls"]))
            del A
    ref=run("water",DZ,"native")
    trial=run("water",DZ,"atg",limit=1)
    if not trial["fallback"] or max(errors(trial,ref).values())>1e-10:raise ArithmeticError("fallback")
    return dict(swap=swap,operators=rows,forced_limit=trial,limit_error=errors(trial,ref))

def extra_test(m,eri):
    # Three unrestricted random matrices projected by the *complete* group,
    # using every distinct operation, not the implementation's coset sum.
    from dense import finite_table,matrix
    from rotations import shells
    b,R,h,detail=select(m,"atg")
    try:
        g=quotient(b,h)
    except Reject as e:return dict(skipped=str(e))
    P,Q,_,_,_=finite_table(b,h)
    sl,_,blocks=shells(b)
    factors=[matrix(b,q,p,sl,blocks) for q,p in zip(Q,P)]
    nc=sum(np.trace(A)**2+np.einsum("ij,ji",A,A) for A in factors)/(2*len(P))
    assert abs(nc-g.info["dimension"])<1e-8
    B=Map(b,h,outer=g)
    from compact import Compact
    C=Compact(B)
    Z=np.eye(b.nao) if R is None else R
    rng=np.random.default_rng(19267)
    worst=worst_compact=0.
    for _ in range(3):
        X=rng.standard_normal((b.nao,b.nao))
        X=(X+X.T)*.5
        D=sum(A@X@A.T for A in factors)/len(P)
        F=Z.T@B.veff(b,D)@Z
        Fc=Z.T@C.veff(b,D)@Z
        j,k=scf.hf.dot_eri_dm(eri,Z.T@D@Z,hermi=1)
        worst=max(worst,float(np.max(abs(F-(j-.5*k)))))
        worst_compact=max(worst_compact,float(np.max(abs(Fc-(j-.5*k)))))
    if not max(worst,worst_compact)<=3e-11:raise ArithmeticError((b.nao,worst,worst_compact))
    return dict(random=3,dim=nc,max_error=worst,compact_error=worst_compact,
                compact=B.info["compact"],outer=g.info,projection_defect=B.info["max_defect"])

def verify(name,basis,gtol,methods):
    geom,group=SERIES[name]
    ref,state=calculate(geom,basis,group,"native",gtol=gtol,return_state=True)
    eri=state[0]._eri
    if eri is None:raise ArithmeticError("expected in-core native RHF")
    ref["residual"]=residual(state,eri)
    tau=native_trace(ref["nao"],eri)
    extra=extra_test(state[2],eri) if "full" in methods else {}
    del state
    trials=[]
    for method in methods:
        gc.collect()
        row,state=calculate(geom,basis,group,method,gtol=gtol,return_state=True)
        row.update(residual=residual(state,eri),error=errors(row,ref))
        if "map" in row["detail"]:
            trace=row["detail"]["map"]["pair_trace"]
            if abs(trace/tau-1)>1e-11:raise ArithmeticError(("rotated trace",trace,tau))
        del state
        trials.append(row)
    worst=max(max(x["error"].values()) for x in trials)
    grad=max(x["residual"]["grad"] for x in [ref]+trials)
    check=max(max(x["residual"][y] for y in ["energy","count","orth"]) for x in [ref]+trials)
    ok=worst<=1e-10 and grad<=gtol and check<=1e-10 and not any(x["fallback"] for x in trials)
    print(name,basis,gtol,"err %.4g gradient %.4g other %.4g"%(worst,grad,check),ok,flush=True)
    return dict(case=name,basis=basis,native=ref,tests=trials,ok=ok,dense_control=extra,native_trace=tau)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("dest")
    parser.add_argument("--gtol",type=float,default=5e-9)
    parser.add_argument("--core",type=int,default=4)
    parser.add_argument("--cases",nargs="*")
    parser.add_argument("--methods",nargs="+",default=["atg","full","canonical","compact"])
    parser.add_argument("--resume",action="store_true")
    a=parser.parse_args()
    init(a.core)
    path=out/(a.dest+".json")
    if path.exists():raise FileExistsError(path)
    use=[x for x in CORE if not a.cases or x[0] in a.cases]
    if not use:raise ValueError("no case")
    meta=metadata(["validate.py"])
    ck=WORK/path.name
    spec={k:v for k,v in vars(a).items() if k!="resume"}
    if ck.exists():
        if not a.resume:raise FileExistsError(ck)
        data=json.loads(ck.read_text(encoding="utf-8"))
        if spec!=data["config"] or any(data["meta"][k]!=v for k,v in meta.items() if k!="start"):
            raise RuntimeError("validation settings changed")
        data["sessions"].append(meta["start"])
    else:
        data=dict(meta=meta,config=spec,sessions=[meta["start"]],gtol=a.gtol,checks=[occupied()],rows=[])
        if not a.cases:data.update(operators())
        dump(ck,data)
    for name,bas in use:
        if any(t["case"]==name for t in data["rows"]):continue
        data["checks"].append(occupied())
        data["rows"].append(verify(name,bas,a.gtol,a.methods))
        dump(ck,data)
    if meta["source"]!=signature(["validate.py"]):raise RuntimeError("changing sources")
    data["complete"]=stamp()
    dump(path,data)
    if not all(x["ok"] for x in data["rows"]):raise ArithmeticError("some cases failed quality gate")

if __name__=="__main__":main()
