"""Paired reorientation control for partial shell symmetries."""
from shared import *
from bench import schedule
from validate import native_trace
from fragment import sample,select_fragment,FragmentMap,fragment_energy
import argparse,gc
EXTRA=["build_fragment.py","fragment.py","fragment.c","fragment_measure.py","validate.py",
       "bench.py","s66.json","interactions.py"]
ARMS=["native","plain_direct","aligned","partial"]
TARGETS=["distorted_benzene","moved_ethane","moved_methane","s66_01"]

def compare(geom,bas,ref,eri):
    original=molecule(geom,bas)
    b,R,P,ids,report=select_fragment(original)
    op=FragmentMap(b,P,ids,report["calls"])
    tau=native_trace(b.nao,eri)
    if abs(op.info["pair_trace"]/tau-1)>1e-11:raise ArithmeticError("Coulomb trace")
    # Every symmetric density is permitted. Do not apply any symmetry projector.
    rng=np.random.default_rng(30721)
    biggest=0.
    for _ in range(4):
        A=rng.standard_normal((b.nao,b.nao));D=.5*(A+A.T)
        v=R.T@op.veff(b,R@D@R.T)@R
        j,k=scf.hf.dot_eri_dm(eri,D,hermi=1)
        biggest=max(biggest,float(np.max(abs(v-(j-.5*k)))))
    if not biggest<=3e-11:raise ArithmeticError(("arbitrary density",biggest))
    return dict(raw_samples=4,matrix_error=biggest,trace=tau,info=op.info,selection=report)

def quality(p,gtol):
    r=p["residual"]
    return (max(p["error"].values())<=1e-10 and r["grad"]<=gtol and
            max(r["orth"],r["count"],r["energy"])<=1e-10 and not p["fallback"] and not p.get("fragment_fallback"))

def warm(name,gtol):
    geom,basis=sample(name)
    before=occupied()
    p,state=fragment_energy(geom,basis,"native",return_state=True,gtol=gtol)
    eri=state[0]._eri
    p["residual"]=residual(state,eri)
    p["error"]=errors(p,p)
    del state
    ref={k:p[k] for k in FIELDS}
    before_job()
    extra=compare(geom,basis,ref,eri)
    rows=[p]
    for method in ARMS[1:]:
        gc.collect()
        before_job()
        trial,state=fragment_energy(geom,basis,method,gtol=gtol,return_state=True)
        trial.update(residual=residual(state,eri),error=errors(trial,ref))
        del state
        rows.append(trial)
    ok=all(quality(x,gtol) for x in rows)
    print(name,"max energy %.3g, gradient %.3g, matrix %.3g"%(
          max(max(x["error"].values()) for x in rows),max(x["residual"]["grad"] for x in rows),
          extra["matrix_error"]),ok,flush=True)
    return dict(before=before,after=occupied(),rows=rows,arbitrary=extra,ok=ok),ref

def fallback_check(gtol):
    x,b=sample("tilted")
    before_job()
    baseline=fragment_energy(x,b,"native",gtol=gtol)
    before_job()
    row=fragment_energy(x,b,"partial",gtol=gtol)
    delta=errors(row,baseline)
    if not row.get("fragment_fallback") or max(delta.values())>1e-10:raise ArithmeticError("negative control")
    return dict(case="tilted",ref=baseline,row=row,error=delta)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest")
    p.add_argument("--cases",nargs="+",default=TARGETS)
    p.add_argument("--core",type=int,default=4)
    p.add_argument("--gtol",type=float,default=5e-9)
    p.add_argument("--cycles",type=int,default=1)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    init(a.core)
    config={k:v for k,v in vars(a).items() if k!="resume"}
    ck=WORK/("times_"+a.dest+".json")
    path=out/(a.dest+".json")
    if path.exists():raise FileExistsError(path)
    if ck.exists() and not a.resume:raise FileExistsError(ck)
    occupied()
    meta=metadata(EXTRA)
    dll=WORK/("fragment.dll" if os.name=="nt" else "fragment.so")
    meta["binaries"][dll.name]=digest(dll)
    if ck.exists():
        data=json.loads(ck.read_text(encoding="utf8"))
        if data["config"]!=config or any(data["sessions"][0][i]!=v for i,v in meta.items() if i!="start"):
            raise ValueError("changed experiment")
    else:
        data=dict(config=config,sessions=[],cases={},interrupted=[],rejection=fallback_check(a.gtol))
    data["sessions"].append(meta)
    for name in a.cases:
        geom,bas=sample(name)
        cases=data["cases"]
        x=cases.setdefault(name,dict(basis=bas,warm=[],rounds=[]))
        recipes=list(schedule(ARMS,a.cycles))
        if len(x["rounds"])==len(recipes):continue
        w,ref=warm(name,a.gtol)
        x["warm"].append(w)
        x.setdefault("ref",ref)
        dump(ck,data)
        if not w["ok"]:raise ArithmeticError("validation failed; see checkpoint")
        for j,arms in enumerate(recipes):
            if j<len(x["rounds"]):continue
            before=occupied()
            rows=[]
            for slot,method in enumerate(arms):
                gc.collect();before_job()
                row=fragment_energy(geom,bas,method,gtol=a.gtol)
                diff=errors(row,x["ref"])
                if max(diff.values())>1e-10 or row.get("fragment_fallback"):
                    raise ArithmeticError((name,method,diff))
                rows.append(dict(slot=slot,it=0,error=diff,**row))
            item=dict(ordinal=j,session=len(data["sessions"])-1,order=arms,before=before,rows=rows)
            try:item["after"]=occupied()
            except (RuntimeError,MemoryError) as e:
                data["interrupted"].append(dict(case=name,reason=str(e),**item))
                dump(ck,data)
                raise
            x["rounds"].append(item)
            dump(ck,data)
            print(name,j," ".join("%s %.4f"%(k,r["wall"]) for k,r in zip(arms,rows)),flush=True)
    if meta["source"]!=signature(EXTRA):raise RuntimeError("sources changed")
    data["complete"]=stamp()
    dump(path,data)
if __name__=="__main__":main()
