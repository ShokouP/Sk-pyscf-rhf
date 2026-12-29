"""Balanced from-geometry benchmark. No cross-call integral, state or density cache."""
from shared import *
from validate import CORE,DZ,TZ
from statistics import median
import argparse,gc
ARMS={
    "main":["native","old","canonical","full"],
    "parts":["plain","axis","atg","full","largest","order"],
    "small":["native","full"],
    "routes":["atg","full","largest","order"],
    "strict":["native","canonical"],
    "compact":["full","compact"],
}
def schedule(arms,ncycles):
    n=len(arms)
    assert n%2==0
    a=[0]+[i//2+1 if i%2==0 else n-(i+1)//2 for i in range(n-1)]
    for q in range(ncycles):
        for shift in range(n):
            row=[arms[(i+shift)%n] for i in a]
            yield row[::-1] if q%2 else row

def perform(name,bas,order,gtol,batch,ref):
    rows=[]
    for slot,method in enumerate(order):
        if psutil.virtual_memory().available<2300*2**20:raise MemoryError("shared memory pressure")
        gc.collect()
        for it in range(batch):
            before_job()
            row=run(name,bas,method,gtol=gtol)
            if ref is None:
                if method!="native":raise ValueError("missing reference")
                ref={x:row[x] for x in FIELDS}
            err=errors(row,ref)
            if max(err.values())>1e-10:raise ArithmeticError((name,method,err))
            rows.append(dict(slot=slot,it=it,error=err,**row))
    return rows,ref

def trial(a):
    dest=out/(a.dest+".json")
    ck=WORK/("times_"+a.dest+".json")
    if dest.exists():raise FileExistsError(dest)
    if ck.exists() and not a.resume:raise FileExistsError(f"{ck} exists; use --resume")
    config={k:v for k,v in vars(a).items() if k!="resume"}
    extra=["validate.py","bench.py"]
    first=occupied()
    meta=metadata(extra)
    if ck.exists():
        data=json.loads(ck.read_text(encoding="utf-8"))
        if data["config"]!=config or any(data["sessions"][0][i]!=v for i,v in meta.items() if i!="start"):
            raise ValueError("code, configuration or platform changed")
    else:data=dict(config=config,sessions=[],cases={},interrupted=[])
    arms=ARMS[a.panel]
    data["sessions"].append(meta)
    tests=CORE if not a.cases else [(x,dict(CORE).get(x,DZ)) for x in a.cases]
    for name,bas in tests:
        plans=list(schedule(arms,a.cycles))
        prev=data["cases"].setdefault(name,dict(basis=bas,warm=[],rounds=[]))
        if len(prev["rounds"])==len(plans):continue
        m=a.batch if a.batch else (3 if name in ("water","methane") else 1)
        start=occupied()
        warm,ref=perform(name,bas,["native"]+[x for x in arms if x!="native"],a.gtol,1,None)
        end=occupied()
        prev["warm"].append(dict(before=start,after=end,rows=warm))
        prev.setdefault("ref",ref)
        if max(errors(ref,prev["ref"]).values())>1e-10:raise ArithmeticError("reference mismatch on resumption")
        dump(ck,data)
        for q,order in enumerate(plans):
            if len(prev["rounds"])>q:continue
            start=occupied()
            rows,_=perform(name,bas,order,a.gtol,m,prev["ref"])
            item=dict(ordinal=q,before=start,session=len(data["sessions"])-1,order=order,rows=rows)
            try:item.update(after=occupied())
            except (RuntimeError,MemoryError) as e:
                data["interrupted"].append(dict(case=name,reason=str(e),**item))
                dump(ck,data)
                raise
            prev["rounds"].append(item)
            dump(ck,data)
            print(name,q," ".join(k+" %.4f"%median(x["wall"] for x in rows if x["method"]==k)
                                 for k in order),flush=True)
    if signature(extra)!=meta["source"]:raise RuntimeError("changed sources during measurement")
    data["complete"]=stamp()
    dump(dest,data)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dest")
    p.add_argument("--panel",choices=ARMS,default="main")
    p.add_argument("--cycles",type=int,default=2)
    p.add_argument("--cases",nargs="+")
    p.add_argument("--gtol",type=float,default=5e-9)
    p.add_argument("--batch",type=int,default=0)
    p.add_argument("--core",type=int,default=4)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    init(a.core)
    trial(a)
