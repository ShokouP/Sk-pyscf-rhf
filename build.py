"""CPU build in a local, non-versioned directory."""
from pathlib import Path
import os,shutil,subprocess,psutil
ROOT=Path(__file__).resolve().parent
WORK=ROOT/"work"
def compile_kernel():
    WORK.mkdir(exist_ok=True)
    if hasattr(psutil.Process(),"cpu_affinity"):
        p=psutil.Process();cpus=p.cpu_affinity()
        p.cpu_affinity([4 if 4 in cpus else cpus[0]])
    if "CC" in os.environ:compiler=[os.environ["CC"]]
    elif shutil.which("zig"):compiler=["zig","cc"]
    else:compiler=["cc"]
    env={**os.environ,"ZIG_GLOBAL_CACHE_DIR":str(WORK/"global"),"ZIG_LOCAL_CACHE_DIR":str(WORK/"local"),
         "TMP":str(WORK),"TEMP":str(WORK),"TMPDIR":str(WORK)}
    flags=["-O3","-shared","-fno-fast-math","-ffp-contract=off"]
    if os.name!="nt":flags.append("-fPIC")
    print(subprocess.check_output([*compiler,"--version"],env=env,cwd=WORK,text=True).splitlines()[0],flags,flush=True)
    for base,name in [(ROOT,"quartets"),(ROOT/"post","fold")]:
        (base/"work").mkdir(exist_ok=True)
        path=base/"work"/(name+(".dll" if os.name=="nt" else ".so"))
        subprocess.run([*compiler,*flags,str(base/(name+".c")),"-o",str(path)],cwd=WORK,env=env,check=True)
        print(path.name,path.stat().st_size)
if __name__=="__main__":compile_kernel()
