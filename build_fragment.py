"""Build an optional kernel after the main build, with the same compiler flags."""
from pathlib import Path
import os,shutil,subprocess,psutil
ROOT=Path(__file__).resolve().parent
WORK=ROOT/"work"
def main(name="fragment"):
    if name not in ("fragment","fused","prefix"):raise ValueError(name)
    WORK.mkdir(exist_ok=True)
    if hasattr(psutil.Process(),"cpu_affinity"):
        proc=psutil.Process();cpus=proc.cpu_affinity()
        proc.cpu_affinity([4 if 4 in cpus else cpus[0]])
    if "CC" in os.environ:compiler=[os.environ["CC"]]
    elif shutil.which("zig"):compiler=["zig","cc"]
    else:compiler=["cc"]
    env={**os.environ,"ZIG_GLOBAL_CACHE_DIR":str(WORK/"global"),"ZIG_LOCAL_CACHE_DIR":str(WORK/"local"),
         "TMP":str(WORK),"TEMP":str(WORK),"TMPDIR":str(WORK)}
    flags=["-O3","-shared","-fno-fast-math","-ffp-contract=off"]
    if os.name!="nt":flags.append("-fPIC")
    path=WORK/(name+(".dll" if os.name=="nt" else ".so"))
    print(subprocess.check_output([*compiler,"--version"],env=env,cwd=WORK,text=True).splitlines()[0],flags,flush=True)
    subprocess.run([*compiler,*flags,str(ROOT/(name+".c")),"-o",str(path)],cwd=WORK,env=env,check=True)
    print(path.name,path.stat().st_size)
if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--fused",action="store_true",help="build direct compact assembly")
    group.add_argument("--prefix",action="store_true",help="build fixed-centre scan support")
    args=parser.parse_args()
    main("fused" if args.fused else "prefix" if args.prefix else "fragment")
