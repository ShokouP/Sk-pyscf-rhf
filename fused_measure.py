"""Six balanced orders of representative, two-stage compact and one-pass compact assembly."""
from shared import *
from validate import CORE,native_trace
from compact import Compact
from fused import FusedMap,solve,LIBPATH
import argparse,gc,itertools
EXTRA=["build_fragment.py","fused.py","fused.c","fused_measure.py","validate.py"]
ARMS=("full","compact","fused")
TARGETS=["methane","benzene","rotated_benzene","ethane00","ethane30","ethane60"]

def call(name,bas,arm,gtol,keep=False):
    before_job()
    if arm=="fused":
        geom,group=SERIES[name]
        return solve(geom,bas,group,gtol=gtol,return_state=keep)
    return run(name,bas,arm,gtol=gtol,return_state=keep)

def compare(m,eri):
    # Outside the formal clock. Verify the entire upper triangle, including its diagonal.
    b,R,g,detail=select(m,"atg")
    group=quotient(b,g)
    target=group.info["dimension"]
    cap=4*target*(target+1)
    try:Map(b,g,limit=cap,outer=group)
    except Reject as exc:denied=str(exc)
    else:raise ArithmeticError("representative map unexpectedly fits")
    before_job()
    A=Compact(Map(b,g,outer=group))
    before_job()
    B=FusedMap(b,g,group,limit=cap)
    require=A.info["calls"]==B.info["calls"] and B.ap.nbytes==cap and A.ap.shape==B.ap.shape
    if not require:raise ArithmeticError("inconsistent coverage")
    transfer=float(abs(A.T-B.T).max())
    worst=float(np.max(abs(A.ap-B.ap)))
    trace=native_trace(m.nao,eri)
    tau=B.info["pair_trace"]
    if not (transfer<=1e-13 and worst<=3e-11 and abs(tau/trace-1)<=1e-11):
        raise ArithmeticError(("all-entry check",transfer,worst,trace,tau))
    return dict(terms=int(B.ap.size),dimension=target,cap=cap,denied=denied,
                transfer_error=transfer,matrix_error=worst,reference_trace=trace,trace=tau)

def warm(name,bas,gtol):
    start=occupied()
    ref,state=call(name,bas,"native",gtol,True)
    eri=state[0]._eri
    ref.update(residual=residual(state,eri),error=errors(ref,ref))
    diag=compare(state[-1],eri)
    del state
    rows=[ref]
    for method in ARMS:
        gc.collect()
        row,state=call(name,bas,method,gtol,True)
        row.update(residual=residual(state,eri),error=errors(row,ref))
        del state
        rows.append(row)
    ok=all(max(t["error"].values())<=1e-10 and t["residual"]["grad"]<=gtol and
           max(t["residual"][x] for x in ("energy","count","orth"))<=1e-10 and
           not t["fallback"] for t in rows)
    print(name,diag["terms"],"entries, matrix %.3g, energy %.3g, gradient %.3g"%(
          diag["matrix_error"],max(max(t["error"].values()) for t in rows),
          max(t["residual"]["grad"] for t in rows)),ok,flush=True)
    return dict(before=start,after=occupied(),rows=rows,congruence=diag,ok=ok)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dest")
    p.add_argument("--cases",nargs="+",default=TARGETS)
    p.add_argument("--core",type=int,default=4)
    p.add_argument("--gtol",type=float,default=5e-9)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    init(a.core)
    cfg=dict(cycles=2,panel="fused",**{k:v for k,v in vars(a).items() if k!="resume"})
    ck=WORK/("times_"+a.dest+".json")
    path=out/(a.dest+".json")
    if path.exists():raise FileExistsError(path)
    if ck.exists() and not a.resume:raise FileExistsError(ck)
    occupied()
    meta=metadata(EXTRA)
    meta["binaries"][LIBPATH.name]=digest(LIBPATH)
    if ck.exists():
        data=json.loads(ck.read_text(encoding="utf8"))
        if data["config"]!=cfg or any(data["sessions"][0][i]!=v for i,v in meta.items() if i!="start"):
            raise ValueError("changed experiment")
    else:data=dict(config=cfg,sessions=[],cases={},interrupted=[])
    data["sessions"].append(meta)
    for name in a.cases:
        bas=dict(CORE)[name]
        x=data["cases"].setdefault(name,dict(basis=bas,warm=[],rounds=[]))
        if len(x["rounds"])==6:continue
        w=warm(name,bas,a.gtol)
        x["warm"].append(w)
        x.setdefault("ref",{k:w["rows"][0][k] for k in FIELDS})
        dump(ck,data)
        if not w["ok"]:raise ArithmeticError("warm validation failed")
        for j,order in enumerate(itertools.permutations(ARMS)):
            if j<len(x["rounds"]):continue
            before=occupied()
            rows=[]
            for slot,method in enumerate(order):
                gc.collect()
                for it in range(3 if name=="methane" else 1):
                    row=call(name,bas,method,a.gtol)
                    diff=errors(row,x["ref"])
                    if max(diff.values())>1e-10 or row["fallback"]:
                        raise ArithmeticError((name,method,diff))
                    rows.append(dict(slot=slot,it=it,error=diff,**row))
            item=dict(ordinal=j,session=len(data["sessions"])-1,order=order,before=before,rows=rows)
            try:item["after"]=occupied()
            except (RuntimeError,MemoryError) as e:
                data["interrupted"].append(dict(case=name,reason=str(e),**item))
                dump(ck,data)
                raise
            x["rounds"].append(item)
            dump(ck,data)
            print(name,j," ".join("%s %.4f"%(r["method"],r["wall"]) for r in rows),flush=True)
    if meta["source"]!=signature(EXTRA):raise RuntimeError("sources changed")
    data["complete"]=stamp()
    dump(path,data)
if __name__=="__main__":main()
