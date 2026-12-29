"""Four balanced orders of three-point constrained scans. No electronic warm starts."""
from shared import *
from bench import schedule
from prefix import ARMS,EXAMPLES,LIBPATH,frames_for,walk,compare
import argparse,gc
EXTRA=["prefix_measure.py","prefix.py","prefix.c","build_fragment.py","bench.py","validate.py","s66.json"]

def call(frames,basis,arm,gtol,check,ref):
    gc.collect()
    result=walk(frames,basis,arm,gtol=gtol,check=check,guard=before_job)
    compare(result,ref or result,gtol)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dest")
    p.add_argument("--cases",nargs="+",choices=EXAMPLES,default=list(EXAMPLES))
    p.add_argument("--core",type=int,default=4)
    p.add_argument("--gtol",type=float,default=5e-9)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    init(a.core)
    cfg=dict(cycles=1,panel="prefix",**{k:v for k,v in vars(a).items() if k!="resume"})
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
        frames,basis,steps=frames_for(name)
        x=data["cases"].setdefault(name,dict(basis=basis,warm=[],rounds=[],steps=steps))
        if len(x["rounds"])==len(ARMS):continue
        before=occupied()
        w=[]
        for arm in ARMS:
            trial=call(frames,basis,arm,a.gtol,True,w[0] if w else None)
            w.append(trial)
            print(name,arm,"energy %.3g, grad %.3g, matrix %.3g"%(trial["max_error"],
               max(v["residual"]["grad"] for v in trial["rows"]),
               max(v["residual"].get("matrix_error",0.) for v in trial["rows"])),trial["ok"],flush=True)
        x["warm"].append(dict(before=before,after=occupied(),rows=w,session=len(data["sessions"])-1))
        dump(ck,data)
        if not all(v["ok"] for v in w):raise ArithmeticError("scan validation failed")
        for j,order in enumerate(schedule(ARMS,1)):
            if j<len(x["rounds"]):continue
            before=occupied()
            rows=[]
            for arm in order:
                row=call(frames,basis,arm,a.gtol,False,w[0])
                if not row["ok"]:raise ArithmeticError(("scan error",arm,row["max_error"]))
                rows.append(row)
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
