"""Frozen-fragment energy differences on the first five S66 geometries.
No relaxation, counterpoise correction or reference-energy fitting."""
from shared import *
import argparse,gc
CASES=json.loads((ROOT/"s66.json").read_text(encoding="utf8"))["cases"]
PARTS=("AB","A","B")
def fragments(case):
    geom,n=case["geometry"],case["a"]
    return [geom,geom[:n],geom[n:]]

def three(case,method,gtol,check=False):
    rows={}
    for tag,x in zip(PARTS,fragments(case)):
        if psutil.virtual_memory().available<2300*2**20:raise MemoryError("shared memory pressure")
        gc.collect()
        before_job()
        args=(x,case["basis"],False,method)
        if check:
            row,state=calculate(*args,gtol=gtol,return_state=True)
            row["residual"]=residual(state)
            del state
        else:row=calculate(*args,gtol=gtol)
        rows[tag]=row
    diff={f:float(rows["AB"][f]-rows["A"][f]-rows["B"][f]) for f in FIELDS}
    wall=sum(r["wall"] for r in rows.values())
    hf=sum(r["hf_time"] for r in rows.values())
    return dict(method=method,wall=wall,hf_time=hf,dimer=rows["AB"]["wall"],parts=rows,delta=diff)

def assess(row,ref,gtol):
    part_err={k:errors(row["parts"][k],ref["parts"][k]) for k in PARTS}
    delta_err=errors(row["delta"],ref["delta"])
    error=max(max(delta_err.values()),max(max(e.values()) for e in part_err.values()))
    row.update(error=part_err,delta_error=delta_err,max_error=error)
    if "residual" in row["parts"]["AB"]:
        row.update(max_grad=max(p["residual"]["grad"] for p in row["parts"].values()),
                   max_check=max(p["residual"][c] for p in row["parts"].values()
                                  for c in ("energy","orth","count")))
    row["ok"]=error<=1e-10 and row.get("max_grad",0.)<=gtol and row.get("max_check",0.)<=1e-10
    return row["ok"]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest")
    p.add_argument("--rounds",type=int,default=6)
    p.add_argument("--core",type=int,default=4)
    p.add_argument("--gtol",type=float,default=5e-9)
    p.add_argument("--method",default="full",choices=METHODS)
    p.add_argument("--cases",nargs="+",default=list(CASES))
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    init(a.core)
    path=out/(a.dest+".json")
    ck=WORK/("series_"+a.dest+".json")
    if path.exists():raise FileExistsError(path)
    if ck.exists() and not a.resume:raise FileExistsError(ck)
    config={k:v for k,v in vars(a).items() if k!="resume"}
    extra=["interactions.py","s66.json"]
    meta=metadata(extra)
    if ck.exists():
        data=json.loads(ck.read_text(encoding="utf8"))
        if data["config"]!=config or any(data["sessions"][0][k]!=v for k,v in meta.items() if k!="start"):
            raise RuntimeError("changed experiment")
    else:data=dict(config=config,cases={},sessions=[],interrupted=[])
    data["sessions"].append(meta)
    good=True
    for name in a.cases:
        case=CASES[name]
        prev=data["cases"].setdefault(name,dict(warm=[],rounds=[]))
        if prev["warm"] and len(prev["rounds"])==a.rounds:continue
        guard=occupied()
        ref=three(case,"native",a.gtol,check=True)
        test=three(case,a.method,a.gtol,check=True)
        ok=all([assess(x,ref,a.gtol) for x in (ref,test)])
        prev["warm"].append(dict(before=guard,after=occupied(),rows=[ref,test],session=len(data["sessions"])-1))
        dump(ck,data)
        print(name,"error %.3g worst grad %.3g"%(test["max_error"],max(ref["max_grad"],test["max_grad"])),
              "3 jobs",ref["wall"],test["wall"],ok,flush=True)
        if not ok:good=False;continue
        for j in range(len(prev["rounds"]),a.rounds):
            guard=occupied()
            methods=["native",a.method][::1 if j%2==0 else -1]
            rows=[three(case,w,a.gtol) for w in methods]
            if not all([assess(x,ref,a.gtol) for x in rows]):good=False
            item=dict(ordinal=j,order=methods,before=guard,session=len(data["sessions"])-1,rows=rows)
            try:item.update(after=occupied())
            except (RuntimeError,MemoryError) as e:
                data["interrupted"].append(dict(case=name,reason=str(e),**item))
                dump(ck,data)
                raise
            prev["rounds"].append(item)
            dump(ck,data)
            print(name,j,[round(x["wall"],4) for x in rows],flush=True)
    if meta["source"]!=signature(extra):raise RuntimeError("changed sources during measurement")
    data["complete"]=stamp()
    dump(path,data)
    if not good:raise ArithmeticError("quality checks failed")
if __name__=="__main__":main()
