"""Render benchmark tables from archived records. Never runs molecular calculations."""
from audit import ROOT,KEYS,check,gather
import argparse,json,statistics,sys
med=statistics.median

def table(head,lines):
    print("|"+"|".join(head)+"|")
    print("|"+"|".join(["---"]+["---:"]*(len(head)-1))+"|")
    for row in lines:print("|"+"|".join(map(str,row))+"|")
    print()
def read(k):
    return json.loads((ROOT/"results"/(k+".json")).read_text(encoding="utf8"))
def calls(block,arm):
    return [x for r in block["rounds"] for x in r["rows"] if x["method"]==arm]
def slots(block,arm,k):
    return [med(x[k] for x in r["rows"] if x["method"]==arm) for r in block["rounds"]]
def ms(x):return f"{x:.3f}"
def ratio(a,b):return f"{a/b:.3f}×"
def summarize(data,file,replace=None):
    batch=read(file)
    other=read(replace)["cases"] if replace else {}
    for name,b in batch["cases"].items():
        key=file
        if name in other:b=other[name];key=replace
        rr={t["arm"]:t for t in data if t["file"]==key and t["case"]==name and t["status"]=="measured"}
        if rr:yield name,b,rr
def solver(p):
    d=p["detail"]
    if "map" not in d:return "native"
    return str(d.get("outer",d["group"])["order"])
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--main",default="main")
    p.add_argument("--verify",default="validation")
    p.add_argument("--replace",default="clean_ethane")
    p.add_argument("--parts",default="signed_groups")
    p.add_argument("--compact",default="fused")
    p.add_argument("--s66",default="clean_s66")
    p.add_argument("--partial",default="partial")
    p.add_argument("--scan",default="prefix")
    a=p.parse_args()
    data,notes=gather()
    x=read(a.main)
    meta=x["sessions"][0]
    print("# Four-center molecular energy benchmarks\n")
    print("[Protocol](PROTOCOL.md) · [Reproduce](REPRODUCE.md) · [Derivation](METHOD.md) · [All records](results/)\n")
    print(f"Measured on {meta['cpu']}, logical CPU {meta['affinity'][0]}, one thread. PySCF {meta['pyscf']}, NumPy {meta['numpy']}, SciPy {meta['scipy']}. "
          f"All timings below are wall-clock milliseconds. Each method starts with a fresh molecule. "
          f"RHF convergence settings were $10^{{-12}}$ Hartree and a gradient parameter of {x['config']['gtol']:.1e}. "
          "The energy tolerance is $10^{-10}$ Hartree for each component. No serial or parallel comparison to other software is implied.\n")
    print("## End to end\n")
    print(f"[First seven cases](results/{a.main}.json) and [three repeated ethane cases](results/{a.replace}.json). The four columns vary the two-electron operator in RHF and the post-RHF implementation independently. "
          "The final two timing columns use the adaptive correlation step. The first and third use the same direct correlation algorithm. "
          "The speed ratio divides the native median by the full median. Wins compare the two slot times within each matched round. "
          "DZ and TZ denote cc-pVDZ and cc-pVTZ respectively.\n")
    lines=[];rhf=[];evidence=[];tally=[];maxerr={k:0 for k in KEYS};falls=0
    replace=read(a.replace)
    check(set(replace["cases"])=={"ethane00","ethane30","ethane60"},"replacement coverage")
    check(all(x["sessions"][0][s]==replace["sessions"][0][s] for s in ("cpu","numpy","scipy","pyscf","affinity","libraries","binaries")),"different host or binaries")
    check(x["config"]["gtol"]==replace["config"]["gtol"],"inconsistent tolerance")
    for name,b,z in summarize(data,a.main,a.replace):
        u,v,h,f=[z[k] for k in ("native","old","canonical","full")]
        a1=calls(b,"native")[0]
        f1=calls(b,"full")[0]
        full=f1["detail"]
        op=full.get("map",{})
        lab="DZ" if a1["basis"]=="cc-pvdz" else "TZ"
        line=[name,lab,u["n"],ms(u["all_ms"]),ms(h["all_ms"]),ms(v["all_ms"]),ms(f["all_ms"]),
              ratio(u["all_ms"],f["all_ms"]),ratio(v["all_ms"],f["all_ms"]),f"{f['wins']}/{f['pairs']}"]
        lines.append(line)
        rhf.append([name,ms(u["hf_ms"]),ms(f["hf_ms"]),ratio(u["hf_ms"],f["hf_ms"]),
                    ms(med(t["detail"]["map"]["build"] for t in calls(b,"full"))*1000) if op else "—",
                    ms(med(t["detail"]["map"]["apply"] for t in calls(b,"full"))*1000) if op else "—",
                    a1["detail"]["cycles"],full["cycles"],f1["post"]])
        evidence.append([name,op.get("order","—"),solver(f1),op.get("dimension","—"),
                         op.get("expanded","—"),op.get("calls","—"),
                         f'{op.get("map_bytes",0)/1e6:.3f}',f'{max(t["max_err"] for t in z.values()):.3g}'])
        tally.append((u["all_ms"],f["all_ms"]))
        for r in b["rounds"]:
            for sample in r["rows"]:
                falls+=int(sample["fallback"] is not None)
                for k,d in sample["error"].items():maxerr[k]=max(maxerr[k],d)
    table(["Case","Basis","AO","Native","New RHF + direct","Old","Full","Native / full","Old / full","Wins"],lines)
    native,new=map(sum,zip(*tally))
    print(f"For the specified list, the sum of the case medians is {native/1000:.4f} s versus {new/1000:.4f} s "
          f"({ratio(native,new)}, {100*(1-new/native):.1f}% less elapsed time). This is an equal-count example workload containing related geometries. "
          "It does not estimate the speedup on a random molecule.\n")
    print("## Where the time goes\n")
    print("RHF includes molecule creation through completion of the closed-shell solution. Table build and all projected potential updates are included inside the accelerated RHF time. "
          "Cycle counts and the correlation dispatcher refer to the first measured call. Component medians need not add to a median of totals.\n")
    table(["Case","Native RHF","Full RHF","Ratio","Build","Updates","Cycles ref","Cycles full","Post route"],rhf)
    print("## Operator size and errors\n")
    print("H is the signed subgroup, G the group used to select shell quartets. Dimensions count symmetric invariant density coordinates in H. "
          "The full-list count includes the ordinary eightfold permutation symmetry. MB is the one packed table in decimal units. It excludes other arrays.\n")
    table(["Case","H","G","Dimension","Full list","Calls","MB","Worst error (Ha)"],evidence)
    print("Worst main-panel differences across all measured calls against the same-case warmed native energies include the following.\n")
    table(["Component","Max absolute error, Hartree"],[[k,f"{v:.5g}"] for k,v in maxerr.items()])
    print(f"RHF fallback count in the timed main panel was {falls}. Any correlation fallbacks are identified in the route column and raw records.\n")
    print("## Independent energy and orbital checks\n")
    v=read(a.verify)
    print(f"[Validation](results/{a.verify}.json) on original coordinates. The orbital residual is the full RHF orbital gradient norm. "
          "The native Fock uses the ordinary unprojected four-center integral array. The energy column is the largest of the five comparisons across candidate arms. "
          "The last column checks whether all gates pass for this case.\n")
    lines=[]
    for r in v["rows"]:
        fields=[t["residual"] for t in [r["native"]]+r["tests"]]
        lines.append([r["case"],f'{max(max(t["error"].values()) for t in r["tests"]):.4g}',
                     *[f"{max(t[x] for t in fields):.4g}" for x in ("grad","energy","orth","count")],
                     "yes" if r["ok"] else "no"])
    table(["Case","Max error","Gradient","Rebuilt RHF Δ","Orthogonality","Electron count","Pass"],lines)
    if "operators" in v:
        ops=v["operators"]
        ext=[z["dense_control"] for z in v["rows"] if z["dense_control"].get("random")]
        print(f'The small-set operator checks covered {sum(y["columns"] for y in ops)} individual columns plus '
              f'{sum(y["random"] for y in ops)} random tests. The largest element error was {max(y["max_error"] for y in ops):.4g} Hartree. '
              f'{len(ext)} cases used a direct average over every group operation, with '
              f'{sum(y["random"] for y in ext)} random densities and two compressed operators per density. '
              f'The largest entry discrepancy there was {max([max(y["max_error"],y["compact_error"]) for y in ext],default=0):.4g} Hartree.\n')
    print("## Ablations\n")
    print(f"[Ablation data](results/{a.parts}.json). All columns include the adaptive correlation step. "
          "Plain uses identity symmetry, axis uses flips, ATG and order choose a signed subgroup, full and largest allow further rotations. "
          "ATG and full use character information. Order and largest use group size. Ratios near one must be interpreted in light of the matched sample variability.\n")
    methods=["plain","axis","atg","order","full","largest"]
    lines=[]
    for name,b,z in summarize(data,a.parts):
        f=slots(b,"full","wall");g=slots(b,"largest","wall")
        ratios=[j/i for i,j in zip(f,g)]
        lines.append([name,*[ms(z[x]["all_ms"]) for x in methods],
                      ratio(med(g),med(f)),f"{min(ratios):.3f}–{max(ratios):.3f}"])
    table(["Case",*methods,"Largest / full","Paired range"],lines)
    print("## Final table versus build memory\n")
    print(f"[Compression timing](results/{a.compact}.json). The three routes use the same representative shell list. "
          "Compact transforms an existing H table. [Fused](FUSED.md) assembles the G table directly. Table sizes and transfer arrays are MB. "
          "Overlap includes both tables during the two-stage conversion. The directly assembled table has the size in After. "
          "These are **not peak process memory**. Times include all setup, SCF and correlation work.\n")
    lines=[];timing=[]
    for name,b,z in summarize(data,a.compact):
        row=calls(b,"compact")[0]
        d=row["detail"].get("map",{})
        c=d.get("compact")
        if c:
            fc=calls(b,"fused")[0]["detail"]["map"]["direct"]
            checks=[w["congruence"] for w in b["warm"]]
            lines.append([name,d["dimension"],c["packed_dimension"],ms(d["map_bytes"]/1e6),
                          ms(c["packed_bytes"]/1e6),ms(fc["transfer_bytes"]/1e6),ms(c["overlap_map_bytes"]/1e6),
                          checks[0]["terms"],f'{max(w["matrix_error"] for w in checks):.3g}'])
            full,two,one=[z[k]["all_ms"] for k in ("full","compact","fused")]
            speed=[i/j for i,j in zip(slots(b,"full","wall"),slots(b,"fused","wall"))]
            timing.append([name,ms(full),ms(two),ms(one),ratio(full,two),ratio(full,one),ratio(two,one),
                           f"{min(speed):.3f}–{max(speed):.3f}",f'{max(q["max_err"] for q in z.values()):.3g}'])
        else:raise ValueError("missing compressed operator")
    table(["Case","H dim","G dim","Before","After","Transfer","Overlap","Entries checked","Max Δ"],lines)
    table(["Case","Full","Compact","Fused","Full / compact","Full / fused","Compact / fused","Full / fused range","Max error"],timing)
    print("Every entry of the directly assembled table was checked against a separate two-stage congruence. "
          "At a cap equal to the G table size the H allocator declined all six examples. "
          "The timed calls used the ordinary 500 MB table limit for every arm.\n")
    print("## S66 energy differences\n")
    print(f"[Frozen-monomer records](results/{a.s66}.json). Each total time is the sum of three fresh jobs per invocation. "
          "The two monomers are computed in their own bases. Interaction energies are in millihartree and omit counterpoise. "
          "Error is the worst absolute **Hartree** error over all five components of each job and all five differences. These are same-method consistency checks.\n")
    lines=[]
    for name,b,z in summarize(data,a.s66):
        n,f=z["native"],z["full"]
        w=b["warm"][-1]["rows"]
        lines.append([name,n["n"],f'{w[0]["delta"]["total"]*1000:.7f}',f'{w[1]["delta"]["total"]*1000:.7f}',
                     ms(n["all_ms"]),ms(f["all_ms"]),ratio(n["all_ms"],f["all_ms"]),
                     f"{f['wins']}/{f['pairs']}",f'{max(n["max_err"],f["max_err"]):.3g}'])
    table(["Case","Dimer AO","Native mHa","Full mHa","Native ms","Full ms","Ratio","Wins","Error"],lines)
    print("## Partial matches without density symmetry\n")
    print(f"[Four matched orders](results/{a.partial}.json) for a follow-up to the displaced-H case. "
          "All four methods use the direct correlation algorithm. Plain builds a full pair table in the input frame. "
          "Aligned pays for the same search and reorientation as Partial but computes every block. "
          "The aligned / partial ratio isolates the gain from reusing integrals, including the cost of scattering images. "
          "A ratio below one is a slowdown. The [derivation](FRAGMENTS.md) gives two counts based solely on atom matches. "
          "The stored map still covers all symmetric densities.\n")
    lines=[];checks=[]
    for name,b,z in summarize(data,a.partial):
        w=b["warm"]
        sample=w[0]["arbitrary"]
        m=sample["info"]
        t={x:y["all_ms"] for x,y in z.items()}
        times=["native","plain_direct","aligned","partial"]
        pairs=[i/j for i,j in zip(slots(b,"aligned","wall"),slots(b,"partial","wall"))]
        lines.append([name,m["expanded"],m["calls"],*[ms(t[x]) for x in times],
                      ratio(t["native"],t["partial"]),ratio(t["plain_direct"],t["partial"]),
                      ratio(t["aligned"],t["partial"]),f"{min(pairs):.3f}–{max(pairs):.3f}"])
        checks.append([name,m["dimension"],ms(m["map_bytes"]/1e6),
                       f'{max(v["arbitrary"]["matrix_error"] for v in w):.3g}',
                       f'{max(x["residual"]["grad"] for v in w for x in v["rows"]):.3g}',
                       f'{max(x["max_err"] for x in z.values()):.3g}'])
    table(["Case","Full list","Partial calls","Native","Plain","Aligned","Partial","Native / partial",
           "Plain / partial","Aligned / partial","Paired range"],lines)
    table(["Case","Dimension","Map MB","Matrix error","Gradient","Energy error"],checks)
    neg=read(a.partial)["rejection"]
    print(f'The matrix check used four arbitrary symmetric densities per warm-up. The negative control on tilted water '
          f'fell back with the reason `{neg["row"]["fragment_fallback"]}`. Its largest energy difference was '
          f'{max(neg["error"].values()):.3g} Hartree.\n')
    print("## Three-point scans with fixed centres\n")
    print(f"[Records](results/{a.scan}.json) · [Construction, inputs and limits](PREFIX.md). "
          "Each invocation includes three new molecules, all SCF solutions from MINAO and all direct correlation work. "
          "Fresh recalculates the packed map. Carry ERI retains raw integrals for PySCF. Carry map retains the same fixed block in the RHF operator. "
          "Every method starts with an empty cache. These are separate from the single-point comparisons.\n")
    lines=[];changes=[]
    for name,b,z in summarize(data,a.scan):
        u,h,e,m=[z[x] for x in ("native","fresh","carry_eri","carry_map")]
        w=b["warm"][0]["rows"]
        lines.append([name,w[0]["fixed"],len(w[0]["order"]),m["all_shells"],m["shell_calls"],
                     *[ms(q["all_ms"]) for q in (u,h,e,m)],ratio(u["all_ms"],m["all_ms"]),
                     ratio(h["all_ms"],m["all_ms"]),ratio(e["all_ms"],m["all_ms"]),f'{m["wins"]}/{m["pairs"]}'])
        for j,s in enumerate(b["steps"]):
            if not j:continue
            changes.append([name,s,f'{w[0]["differences"][j]["total"]*1000:.7f}',
                     f'{w[-1]["differences"][j]["total"]*1000:.7f}',
                     f'{max(max(q["delta_error"][j].values()) for v in b["rounds"] for q in v["rows"]):.3g}',
                     f'{max(q["rows"][j]["residual"]["grad"] for v in b["warm"] for q in v["rows"]):.3g}'])
    table(["Case","Fixed","Atoms","Fresh calls","Retained route calls","Native","Fresh","Carry ERI","Carry map",
           "Native / map","Fresh / map","ERI / map","Wins"],lines)
    print("Energy changes from the first geometry in millihartree. Error covers all five changes at the same point over all arms and rounds in Hartree. "
          "The gradient is the largest full orbital residual from the validation at this point. Displacements are in Å relative to the input geometry.\n")
    table(["Case","Position","Native mHa","Carry map mHa","Error","Gradient"],changes)
    print("## Audit trail\n")
    for message in notes:print("- "+message)
    print("The original three ethane measurements and the first five S66 measurements overlapped with an unrelated GPU process. They are marked exclude_overlap by the audit and are omitted throughout these tables. See [timing history](TIMING-HISTORY.md).\n")
    for f in (a.main,a.replace,a.parts,a.compact,a.s66,a.partial,a.scan):
        r=read(f)
        print(f'- [{f}](results/{f}.json) ran in {len(r["sessions"])} process session(s) with {len(r["interrupted"])} interrupted block(s) excluded by the resource rule.')
    print("\nAll figures below the level of the printed digits are available in the JSON files. Use \x60python -B audit.py --csv\x60 for the per-method values.")
if __name__=="__main__":main()
