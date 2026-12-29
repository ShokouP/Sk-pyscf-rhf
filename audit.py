"""Audit recorded data with the Python standard library only, without SCF or an accelerator."""
from pathlib import Path
from statistics import median
import argparse,csv,hashlib,json,math,sys
ROOT=Path(__file__).resolve().parent
KEYS=("rhf","corr","os","ss","total")
PARTS=("AB","A","B")
LIMIT=1e-10
COUNTS={
    # H order, G order, all quartets, H calls, G calls, r_H, r_G.
    "methane":(8,24,11781,2229,1395,104,53),
    "benzene":(8,24,692076,176492,61000,1074,392),
    "ethane00":(4,12,1103355,305019,123414,2792,1044),
    "ethane30":(2,6,1103355,552231,189348,5256,1783),
}
COUNTS["ethane60"]=COUNTS["ethane00"]
COUNTS["rotated_benzene"]=COUNTS["benzene"]
def check_counts(name,d):
    if name not in COUNTS or "map" not in d:return False
    h,g,allq,qh,qg,rh,rg=COUNTS[name]
    group=d["group"];outer=d.get("outer")
    if group["order"]!=h:return False
    m=d["map"]
    check((m["expanded"],m["dimension"])==(allq,rh),(name,"H size"))
    if not outer:
        check(m["calls"]==qh,(name,"H quartets"))
        return False
    check((outer["order"],m["calls"])==(g,qg),(name,"G quartets"))
    if "dimension" in outer:check(outer["dimension"]==rg,(name,"G size"))
    return True
def check(ok,why):
    if not ok:raise ValueError(why)
def close(a,b):
    return math.isclose(a,b,rel_tol=4e-14,abs_tol=2e-24)
def sha(path):
    x=path.read_bytes()
    if path.suffix in (".py",".c",".json",".md"):x=x.replace(b"\r\n",b"\n")
    return hashlib.sha256(x).hexdigest()
def verify_meta(meta):
    for file,h in meta["source"].items():
        path=ROOT/file
        if not path.exists() or sha(path)!=h:path=ROOT/"editions"/h/file
        check(path.is_file() and sha(path)==h,("source mismatch",file,h))
    check(meta["lib_threads"]==1 and len(meta["affinity"])==1 and meta["cuda"]=="-1","CPU execution")
    check(all(x=="1" for k,x in meta["libraries"].items() if k.endswith("_NUM_THREADS")),"thread limits")
def verify_group(g):
    if not g or not g.get("types"):return
    typ=g["types"]
    check(all(type(d) is int and type(m) is int and min(d,m)>0 for d,m in typ),"multiplicities")
    check(sum(n*(n+1)//2 for d,n in typ)==g["dimension"],"invariant dimension")
    for label,exponent in (("score",10),("transposed",8)):
        low=high=0
        for d,n in typ:
            x=(d**6*n**exponent)<<(7*52);l=0;r=1<<((x.bit_length()+6)//7)
            while r-l>1:
                k=(l+r)//2
                if k**7<=x:l=k
                else:r=k
            low+=l;high+=l+int(x!=l**7)
        check(g[label]==[low,high],"seventh-root interval")
        check(close(g["atg" if label=="score" else "symmetric_budget"],low/2**52),"budget")
    check(g["transposed"][1]<=g["score"][1] and g["cut"]<=g["symmetric_budget"]+1e-10,"cost bounds")

def verify_point(row):
    for k in KEYS:check(math.isfinite(row[k]),k)
    check(abs(row["rhf"]+row["corr"]-row["total"])<=1e-12 and
          abs(row["os"]+row["ss"]-row["corr"])<=1e-12,"energy decomposition")
    check(row["wall"]>0 and row["hf_time"]>0 and row["post_time"]>=0 and
          close(row["wall"],row["hf_time"]+row["post_time"]),"timing decomposition")
    d=row["detail"]
    check(d["cycles"]>0 and d["gap"]>0,"SCF")
    if "map" in d:
        m=d["map"];g=d["group"]
        check(m["max_defect"]<=2e-9 and m["updates"]>0,"projection residual")
        tau=m["pair_trace"]
        v=(1-.5/row["nao"])*tau*m["max_frobenius"]
        check(tau>0 and close(m["fixed_density_fock_estimate"],v) and
              close(m["fixed_density_energy_estimate"],.5*v*m["max_frobenius"]) and
              m["fixed_density_energy_estimate"]<=1e-11,"energy screening")
        size=m.get("direct",{}).get("packed_dimension",g["dimension"])
        check(0<m["calls"]<=m["expanded"] and m["map_bytes"]==4*size*(1+size),"map")
        if "direct" in m:
            z=m["direct"]
            check(row["method"]=="fused" and size==d["outer"]["dimension"] and size<g["dimension"]
                  and z["avoided_bytes"]==4*g["dimension"]*(1+g["dimension"])
                  and z["packed_bytes"]==m["map_bytes"] and z["transfer_bytes"]>0
                  and max(z["projector_inf"],z["orth_inf"])<=2e-11,"direct scatter")
        for item in d["choices"]:verify_group(item)
        if g.get("types"):
            check(all(g["score"][0]<=x["score"][1] for x in d["choices"]),"choice")
        f=d.get("frame")
        if f:check(f["coordinate_shift"]<=2e-12,"frame residual")
        b=d.get("outer")
        if b:
            verify_group(b)
            check(b["order"]==g["order"]*b["cosets"] and b["coordinate_defect"]<=4e-12,"outer group")
            if b.get("types"):check(b["score"][1]<g["score"][0],"strict decrease")
            if b["witness"]:check(g["order"]%b["witness"]["stabilizer"]==0,"witness")
            if "compact" in m:
                z=m["compact"];n=z["packed_dimension"]
                check(n==b["dimension"] and z["packed_bytes"]==4*n*(n+1) and
                      z["overlap_map_bytes"]==z["packed_bytes"]+m["map_bytes"] and
                      max(z["projector_inf"],z["orth_inf"])<=2e-11,"sparse congruence")
    elif not row["fallback"]:
        check(row["method"] in ("native","old") or (row["method"]=="carry_eri" and "raw" in d),"unexpected solver")
    return int(row["fallback"] is not None)
def errors(row,ref):
    return {k:abs(row[k]-ref[k]) for k in KEYS}
def point_error(row,ref):
    verify_point(row)
    e=errors(row,ref)
    check(e==row["error"] and max(e.values())<=LIMIT,"reference errors")
    return max(e.values())
def gates(p,gtol):
    r=p["residual"]
    return r["grad"]<=gtol and max(r[k] for k in ("energy","count","orth"))<=LIMIT

def verify_partial(w,gtol):
    from count_certificate import certify
    t=w["arbitrary"]
    calls,expanded=certify(t["selection"])
    m=t["info"]
    check(0<calls<expanded and (m["calls"],m["expanded"])==(calls,expanded),"partial class coverage")
    check(t["raw_samples"]==4 and m["updates"]==4 and 0<=t["matrix_error"]<=3e-11,"arbitrary densities")
    check(t["trace"]>0 and abs(m["pair_trace"]/t["trace"]-1)<=1e-11,"unprojected trace")
    check(w["ok"] and all(gates(p,gtol) and not p.get("fragment_fallback") and not p["fallback"]
                         for p in w["rows"]),"partial validation")
    return t["selection"]

def verify_fused(w,gtol):
    c=w["congruence"]
    n=c["dimension"]
    check(c["denied"]=="packed map exceeds byte budget" and c["terms"]==n*(n+1)//2
          and c["cap"]==c["terms"]*8 and c["transfer_error"]<=1e-13 and c["matrix_error"]<=3e-11
          and abs(c["trace"]/c["reference_trace"]-1)<=1e-11,"one-pass cross-check")
    check(w["ok"] and all(gates(p,gtol) and not p["fallback"] for p in w["rows"]),"one-pass quality")
    a,b,d=[p["detail"]["map"] for p in w["rows"][1:]]
    check(a["calls"]==b["calls"]==d["calls"] and
          a["map_bytes"]==b["map_bytes"]==d["direct"]["avoided_bytes"] and
          d["map_bytes"]==c["cap"]==b["compact"]["packed_bytes"],"same operator sizes")

def verify_partial_arm(p,selection):
    check(not p.get("fragment_fallback") and p["fallback"] is None,"partial timed fallback")
    if p["method"]=="native":return
    d=p["detail"];m=d["map"]
    check(m["dimension"]==p["nao"]*(p["nao"]+1)//2,"full pair dimension")
    if p["method"]!="plain_direct":
        check(d["fragment"]==selection,"frame changed")
    expected=selection["calls"] if p["method"]=="partial" else m["expanded"]
    check(m["calls"]==expected,"frame control")

def validations(file,data):
    verify_meta(data["meta"])
    if "operators" in data:
        check(max(data["swap"])<1e-13 and data["forced_limit"]["fallback"] and
              max(data["limit_error"].values())<LIMIT,"operator smoke checks")
        for z in data["operators"]:
            check(z["columns"] in (0,z["dim"]) and z["random"]>=3 and z["max_error"]<=3e-11,"columns")
            check(abs(z["pair_trace"]/z["native_trace"]-1)<=1e-11,"trace")
    failures=[];worst=grad=0.;count_examples=set()
    for z in data["rows"]:
        ref=z["native"]
        verify_point(ref)
        passed=gates(ref,data["gtol"])
        ctrl=z.get("dense_control",{})
        if ctrl.get("random"):
            check(max(ctrl["max_error"],ctrl["compact_error"])<=3e-11 and abs(ctrl["dim"]-ctrl["outer"]["dimension"])<1e-8,
                  "all operations vs cosets")
            verify_group(ctrl["outer"])
        for p in z["tests"]:
            verify_point(p)
            if check_counts(z["case"],p["detail"]):count_examples.add(z["case"])
            if "map" in p["detail"]:
                check(abs(p["detail"]["map"]["pair_trace"]/z["native_trace"]-1)<=1e-11,"full trace")
            e=errors(p,ref);check(e==p["error"],"unmatched validation")
            worst=max(worst,max(e.values()))
            passed=passed and gates(p,data["gtol"]) and not p["fallback"] and max(e.values())<=LIMIT
        grad=max(grad,max(p["residual"]["grad"] for p in [ref]+z["tests"]))
        check(bool(passed)==z["ok"],"incorrect quality flag")
        if not passed:failures.append(z["case"])
    return (f"{file}  {len(data['rows'])} cases  max error {worst:.4g}  max gradient {grad:.4g}  "
            f"matched full-group counts {len(count_examples)}  failed {failures}")

def verify_triple(v,ref,gtol):
    for p in v["parts"].values():verify_point(p)
    pe={i:errors(v["parts"][i],ref["parts"][i]) for i in PARTS}
    de=errors(v["delta"],ref["delta"])
    ab,a,b=[v["parts"][k] for k in PARTS]
    check({k:ab[k]-a[k]-b[k] for k in KEYS}==v["delta"],"frozen interaction")
    check(all(close(sum(v["parts"][i][k] for i in PARTS),v[k]) for k in ("wall","hf_time"))
          and v["dimer"]==ab["wall"],"three-job time")
    e=max(max(de.values()),max(max(x.values()) for x in pe.values()))
    check(pe==v["error"] and de==v["delta_error"] and e==v["max_error"],"three-job errors")
    ok=e<=LIMIT and all(gates(x,gtol) for x in v["parts"].values() if "residual" in x)
    check(ok==v["ok"],"quality flag")
    return e

def verify_scan(v,ref,gtol,checked):
    arm=v["method"];rows=v["rows"]
    check(v["checked"]==checked and len(rows)==len(ref["rows"])==3 and
          v["order"]==ref["order"] and v["fixed"]==ref["fixed"],"scan frames")
    pe=[errors(a,b) for a,b in zip(rows,ref["rows"])]
    de=[errors(a,b) for a,b in zip(v["differences"],ref["differences"])]
    worst=max(max(x.values()) for x in pe+de)
    check(pe==v["error"] and de==v["delta_error"] and worst==v["max_error"] and
          worst<=LIMIT and v["ok"],"scan accuracy")
    check(v["wall"]>=sum(r["wall"] for r in rows),"whole-scan timing")
    def packed(n):return n*(n+1)//2
    for j,r in enumerate(rows):
        verify_point(r)
        check(r["method"]==arm and not r["fallback"] and
              v["differences"][j]=={k:r[k]-rows[0][k] for k in KEYS},"change from first frame")
        if checked:
            check(gates(r,gtol) and (arm=="native" or
                    r["residual"]["matrix_error"]<=3e-11),"new full Fock check")
        if arm=="native":continue
        m=r["detail"]["raw" if arm=="carry_eri" else "map"]
        reuse=j>0 and arm!="fresh"
        count=packed(packed(m["shells"]))
        retained=packed(packed(m["fixed_shells"])) if reuse else 0
        check(m["raw"]==(arm=="carry_eri") and m["keep"]==reuse and m["expanded"]==count and
              m["calls"]==count-retained and m["map_bytes"]==8*packed(packed(r["nao"])) and
              m["retained_entries"]==(packed(packed(m["fixed_ao"])) if reuse else 0),"scan reuse")
        if j==0:fixed=m["fixed_trace"]
        else:check(m["fixed_trace"]==fixed,"changed prefix trace")
    return worst

def scan_report(file,data):
    summaries=[]
    cfg=data["config"]
    methods=("native","fresh","carry_eri","carry_map")
    for name,b in data["cases"].items():
        block=b["rounds"];warm=b["warm"]
        refs={w["session"]:w["rows"][0] for w in warm}
        for w in warm:
            check(tuple(t["method"] for t in w["rows"])==methods,"scan warm-up")
            for v in w["rows"]:verify_scan(v,w["rows"][0],cfg["gtol"],True)
        check(len(block)==len(methods),"scan rounds")
        timed={m:[] for m in methods}
        for j,t in enumerate(block):
            check(t["ordinal"]==j and t["order"]==[r["method"] for r in t["rows"]]
                  and sorted(t["order"])==sorted(methods),"scan order")
            for k in ("before","after"):
                a=t[k]
                check(a["free_MiB"]>=2300 and all(x[1]<=1450 for x in a["gpu"] or [])
                      and (file!="prefix" or a["strict"]),"scan isolation")
            for v in t["rows"]:
                verify_scan(v,refs[t["session"]],cfg["gtol"],False)
                timed[v["method"]].append(v)
        for arm,vs in timed.items():
            check(sorted(t["order"].index(arm) for t in block)==list(range(len(methods))),"balanced scans")
            def times(m,k="wall"):
                return [v[k] if k=="wall" else sum(r[k] for r in v["rows"]) for v in timed[m]]
            nt,ct=times("native"),times(arm)
            nh,ch=times("native","hf_time"),times(arm,"hf_time")
            ratios=[a/b for a,b in zip(nt,ct)]
            u=vs[0]["rows"][0]
            ops=[r["detail"].get("map",r["detail"].get("raw")) for r in vs[0]["rows"]]
            summaries.append(dict(file=file,case=name,status="measured",basis=u["basis"],n=u["nao"],
                  arm=arm,base="native",pairs=len(block),calls=len(block),hf_ms=median(ch)*1000,
                  post_ms=median(times(arm,"post_time"))*1000,all_ms=median(ct)*1000,dimer_ms=None,
                  speed=median(nt)/median(ct),hf_speed=median(nh)/median(ch),
                  wins=sum(y>1 for y in ratios),min_speed=min(ratios),max_speed=max(ratios),
                  max_err=max(v["max_error"] for v in vs),fallback=0,group=None,dim=None,
                  map_dim=ops[0]["dimension"] if ops[0] else None,
                  shell_calls=sum(m["calls"] for m in ops) if ops[0] else None,
                  all_shells=sum(m["expanded"] for m in ops) if ops[0] else None,first_total=u["total"]))
    return summaries

def report(file,data):
    for m in data["sessions"]:verify_meta(m)
    master=data["sessions"][0]
    for m in data["sessions"][1:]:
        check(all(m[k]==x for k,x in master.items() if k!="start"),"platform changed")
    cfg=data["config"]
    if cfg.get("panel")=="prefix":return scan_report(file,data)
    triple="rounds" in cfg
    partial="rejection" in data
    if partial:
        r=data["rejection"]
        verify_point(r["ref"]);verify_point(r["row"])
        check(r["case"]=="tilted" and r["row"].get("fragment_fallback")
              and errors(r["row"],r["ref"])==r["error"] and max(r["error"].values())<=LIMIT,
              "partial negative control")
    summaries=[]
    for name,case in data["cases"].items():
        rounds=case["rounds"];warm=case["warm"]
        if triple:
            for w in warm:
                for p in w["rows"]:verify_triple(p,w["rows"][0],cfg["gtol"])
            if not rounds:
                check(not cfg["rounds"] or not all(v["ok"] for v in warm[-1]["rows"]),"missing rounds")
                continue
        else:
            check(case["ref"]=={k:warm[0]["rows"][0][k] for k in KEYS},"warm reference")
            for w in warm:
                if cfg.get("panel")=="fused":verify_fused(w,cfg["gtol"])
                if partial:
                    selection=verify_partial(w,cfg["gtol"])
                    for p in w["rows"]:verify_partial_arm(p,selection)
                for p in w["rows"]:point_error(p,w["rows"][0])
        arms=rounds[0]["order"]
        check(len(rounds)==(cfg["rounds"] if triple else cfg["cycles"]*len(arms)),"block count")
        baseline="native" if "native" in arms else arms[0]
        vals={x:[] for x in arms};worst={x:0. for x in arms}
        fall={x:0 for x in arms};points={x:[] for x in arms}
        for j,r in enumerate(rounds):
            check(j==r["ordinal"] and sorted(r["order"])==sorted(arms),"block order")
            check(list(dict.fromkeys(v["method"] for v in r["rows"]))==r["order"],"execution order")
            for side in ("before","after"):
                guard=r[side]
                check(guard["free_MiB"]>=2300 and all(x[1]<=1450 for x in (guard["gpu"] or [])),"resource guard")
                if file in ("clean_ethane","clean_s66","signed_groups","compact","partial","fused"):
                    check(guard.get("strict"),"missing stricter host check in archived record")
            for x in arms:
                subset=[p for p in r["rows"] if p["method"]==x]
                check(len(subset)*len(arms)==len(r["rows"]),"unequal number of calls")
                for p in subset:
                    if triple:
                        ref=next(z["rows"][0] for z in warm if z["session"]==r["session"])
                        er=verify_triple(p,ref,cfg["gtol"])
                        check(p["ok"],"untolerated interaction error")
                        pp=list(p["parts"].values())
                    else:
                        er=point_error(p,case["ref"]);pp=[p]
                        check_counts(name,p["detail"])
                        if partial:verify_partial_arm(p,warm[0]["arbitrary"]["selection"])
                        if cfg.get("panel")=="fused":
                            op=p["detail"]["map"]
                            check((x=="fused")==("direct" in op) and (x=="compact")==("compact" in op)
                                  and p["fallback"] is None,"unmatched compact arms")
                    worst[x]=max(worst[x],er)
                    fall[x]+=sum(z["fallback"] is not None or bool(z.get("fragment_fallback")) for z in pp)
                    points[x].append(p)
                measures=["wall","hf_time"]+(["dimer"] if triple else ["post_time"])
                vals[x].append({k:median(p[k] for p in subset) for k in measures})
        for x in arms:
            slots=[r["order"].index(x) for r in rounds]
            check(len(set(slots.count(i) for i in range(len(arms))))==1,"unbalanced slots")
            def t(y,k="wall"):return [p[k] for p in vals[y]]
            a,b=t(baseline),t(x)
            ratios=[i/j for i,j in zip(a,b)]
            p=points[x][0];u=p["parts"]["AB"] if triple else p
            d=u["detail"];op=d.get("map",{})
            g=d.get("outer",d.get("group",{}))
            qualified=(file=="main" and name.startswith("ethane")) or file=="s66"
            summaries.append(dict(file=file,case=name,status="exclude_overlap" if qualified else "measured",
                basis=u["basis"],n=u["nao"],arm=x,base=baseline,
                pairs=len(a),calls=len(points[x]),hf_ms=median(t(x,"hf_time"))*1000,
                post_ms=None if triple else median(t(x,"post_time"))*1000,
                all_ms=median(b)*1000,dimer_ms=median(t(x,"dimer"))*1000 if triple else None,
                speed=median(a)/median(b),hf_speed=median(t(baseline,"hf_time"))/median(t(x,"hf_time")),
                wins=sum(y>1 for y in ratios),min_speed=min(ratios),max_speed=max(ratios),
                max_err=worst[x],fallback=fall[x],group=g.get("order"),dim=g.get("dimension"),
                map_dim=op.get("dimension"),shell_calls=op.get("calls"),all_shells=op.get("expanded"),
                first_total=p["delta"]["total"] if triple else u["total"]))
    return summaries

def gather():
    summaries=[];notes=[]
    for path in sorted((ROOT/"results").glob("*.json")):
        data=json.loads(path.read_text(encoding="utf-8"))
        check("complete" in data,("unfinished",path.name))
        if "meta" in data:notes.append(validations(path.stem,data))
        else:summaries.extend(report(path.stem,data))
    check(notes or summaries,"no results")
    return summaries,notes

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--csv",action="store_true")
    a=p.parse_args()
    summaries,notes=gather()
    if a.csv and summaries:
        w=csv.DictWriter(sys.stdout,fieldnames=list(summaries[0]),lineterminator="\n")
        w.writeheader();w.writerows(summaries)
    else:
        for s in notes:print(s)
        for r in summaries:
            print("{file} {case} {arm} {all_ms:.3f} ms {speed:.3f}x {wins}/{pairs} max {max_err:.3g} {status}".format(**r))
        print(len(summaries),"timing rows recomputed")
if __name__=="__main__":main()
