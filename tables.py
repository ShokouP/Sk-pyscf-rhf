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
def summarize(data,file):
    batch=read(file)
    for name,b in batch["cases"].items():
        rr={t["arm"]:t for t in data if t["file"]==file and t["case"]==name}
        if rr:yield name,b,rr
def solver(p):
    d=p["detail"]
    if "map" not in d:return "native"
    return str(d.get("outer",d["group"])["order"])
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--main",default="main")
    p.add_argument("--verify",default="validation")
    p.add_argument("--parts",default="parts")
    p.add_argument("--compact",default="compact")
    p.add_argument("--s66",default="s66")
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
    print(f"[Raw records](results/{a.main}.json). The four columns vary the two-electron operator in RHF and the post-RHF implementation independently. "
          "The final two timing columns use the adaptive correlation step. The first and third use the same direct correlation algorithm. "
          "The speed ratio divides the native median by the full median. Wins compare the two slot times within each matched round. "
          "DZ and TZ denote cc-pVDZ and cc-pVTZ respectively.\n")
    lines=[];rhf=[];evidence=[];tally=[];maxerr={k:0 for k in KEYS};falls=0
    for name,b,z in summarize(data,a.main):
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
    print(f"[Compression timing](results/{a.compact}.json). Both routes assemble the same representative shell list. "
          "Compact then transforms the operator to the full invariant symmetric space. Table sizes and transfer arrays are MB. "
          "Overlap includes both tables during conversion only. It is **not peak process memory**. Times include all setup, SCF and correlation work.\n")
    lines=[]
    for name,b,z in summarize(data,a.compact):
        row=calls(b,"compact")[0]
        d=row["detail"].get("map",{})
        c=d.get("compact")
        if c:
            lines.append([name,d["dimension"],c["packed_dimension"],ms(d["map_bytes"]/1e6),
                          ms(c["packed_bytes"]/1e6),ms(c["transfer_bytes"]/1e6),ms(c["overlap_map_bytes"]/1e6),
                          ms(z["full"]["all_ms"]),ms(z["compact"]["all_ms"]),
                          ratio(z["full"]["all_ms"],z["compact"]["all_ms"])])
        else:lines.append([name,"—","—","—","—","—","—",ms(z["full"]["all_ms"]),ms(z["compact"]["all_ms"]),"fallback"])
    table(["Case","H dim","G dim","Before","After","Transfer","Overlap","Full","Compact","Ratio"],lines)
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
    print("## Audit trail\n")
    for message in notes:print("- "+message)
    for f in (a.main,a.parts,a.compact,a.s66):
        r=read(f)
        print(f'- [{f}](results/{f}.json) ran in {len(r["sessions"])} process session(s) with {len(r["interrupted"])} interrupted block(s) excluded by the resource rule.')
    print("\nAll figures below the level of the printed digits are available in the JSON files. Use \x60python -B audit.py --csv\x60 for the per-method values.")
if __name__=="__main__":main()
