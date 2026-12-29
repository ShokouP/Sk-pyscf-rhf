"""Local resource check and compact benchmark provenance. No process command lines saved."""
from workflow import *
import hashlib,subprocess,re,platform,shutil,datetime as dt
import scipy,pyscf

out=ROOT/"results"
POSTFILES="energy.py frame.py sector.py hybrid.py kinetic.py rotations.py packed.py fold.c".split()
SOURCES="quartets.c engine.py channels.py dense.py compact.py workflow.py build.py series.json shared.py".split()
def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")

def digest(p):
    data=p.read_bytes()
    if p.suffix in (".py",".c",".json",".md"):data=data.replace(b"\r\n",b"\n")
    return hashlib.sha256(data).hexdigest()

def signature(extra=()):
    src={x:digest(ROOT/x) for x in [*SOURCES,*extra]}
    src.update({"post/"+x:digest(POST/x) for x in POSTFILES})
    return src

def metadata(extra=()):
    proc=psutil.Process()
    ext="dll" if os.name=="nt" else "so"
    libs={k:os.getenv(k) for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS",
                                   "BLIS_NUM_THREADS","NUMEXPR_NUM_THREADS","OMP_DYNAMIC")}
    model=platform.processor()
    if os.name=="nt":
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
            model=winreg.QueryValueEx(key,"ProcessorNameString")[0].strip()
    return dict(start=stamp(),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
           pyscf=pyscf.__version__,platform=platform.platform(),cpu=model,lib_threads=lib.num_threads(),
           libraries=libs,affinity=proc.cpu_affinity(),cuda=os.getenv("CUDA_VISIBLE_DEVICES"),
           clock="perf_counter seconds",source=signature(extra),
           binaries={x.name:digest(x) for x in [WORK/("quartets."+ext),POST/"work"/("fold."+ext)]})

def _ids(key):
    return {int(x) for x in os.environ.get(key,"").split(",") if x}

def occupied():
    # Strict mode allows only pre-identified idle services and this job.
    # Recheck both Python workers and NVIDIA contexts. No names, PIDs,
    # command lines or system paths are written to the result files.
    free=psutil.virtual_memory().available/2**20
    if free<2300:raise MemoryError("free RAM < 2300 MiB")
    strict=os.getenv("RHF_STRICT_HOST")=="1"
    residents=_ids("RHF_RESIDENT_PIDS") if strict else set()
    me=psutil.Process()
    own={me.pid}
    parent=me.parent()
    if parent is not None and parent.name().lower().startswith("python") and parent.cmdline()[1:]==me.cmdline()[1:]:
        own.add(parent.pid)
    cnt=0
    for p in psutil.process_iter(["pid","name"]):
        name=(p.info["name"] or "").lower()
        if not name.startswith(("ollama","python")) or p.pid in own:continue
        try:args=" ".join(p.cmdline())
        except psutil.NoSuchProcess:continue
        except psutil.AccessDenied:
            if name.startswith("ollama") or strict:raise
            continue
        if name.startswith("python"):
            cnt+=1
            if strict and p.pid not in residents:raise RuntimeError("unclassified Python worker")
            if re.search(os.getenv("RHF_BUSY_PATTERN",r"local_gpu[.]py|[.]latency|timing[.]py|[.]train[.]|train(_|[.])|[\\/]train.py"),args,re.I):
                raise RuntimeError("other compute job present")
        elif re.search("runner|--model",args,re.I):raise RuntimeError("Ollama runner present")
    gpu=None
    contexts=0
    if shutil.which("nvidia-smi") and (os.name=="nt" or strict):
        flags=subprocess.CREATE_NO_WINDOW if os.name=="nt" else 0
        raw=subprocess.check_output(["nvidia-smi","--query-gpu=utilization.gpu,memory.used",
                                   "--format=csv,noheader,nounits"],text=True,creationflags=flags)
        gpu=[list(map(int,x.split(","))) for x in raw.strip().splitlines()]
        if not gpu or any(x[1]>1450 for x in gpu):raise RuntimeError("shared GPU in use")
        if strict:
            active=subprocess.check_output(["nvidia-smi","--query-compute-apps=pid",
                                  "--format=csv,noheader,nounits"],text=True,creationflags=flags)
            seen={int(line.strip()) for line in active.splitlines() if line.strip()}
            if seen-_ids("RHF_IDLE_CONTEXT_PIDS"):raise RuntimeError("unclassified GPU context")
            contexts=len(seen)
    return dict(utc=stamp(),free_MiB=int(free),python=cnt,gpu=gpu,strict=strict,recognized_contexts=contexts)

def before_job():
    if os.getenv("RHF_STRICT_HOST")=="1":occupied()

def dump(path,data):
    path.parent.mkdir(exist_ok=True)
    payload=json.dumps(data,ensure_ascii=False,allow_nan=False,indent=1,default=builtin)
    if path.parent==out:
        with path.open("x",encoding="utf-8") as f:f.write(payload+"\n")
    else:
        temp=path.with_suffix(".tmp")
        temp.write_text(payload+"\n",encoding="utf8")
        temp.replace(path)
