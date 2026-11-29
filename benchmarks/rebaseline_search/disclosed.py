"""Complete the existing nine-target longitudinal panel on the unchanged frozen candidate."""
import argparse
import importlib.util
import json
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

HERE=Path(__file__).resolve().parent
BENCH=HERE.parent
sys.path.insert(0,str(BENCH/"stage_local_structure"))
import external

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

DATA={
    "ESR1":("stage_local_structure/external/inputs.tar.xz",external.structures),
    "BRD4":("search_trial_nov28/external_inputs.tar.xz",
            load("brd_reader",BENCH/"fork_structure/disclosed/replay.py").brd4_inputs),
    "MAPK14":("fork_structure/external/inputs.tar.xz",
              load("p38_reader",BENCH/"fork_structure/holdout.py").structures),
    "HSP90AA1":("gate_round/holdout/inputs.tar.xz",
                load("hsp_reader",BENCH/"gate_round/holdout/run.py").structures),
}

def run(family,binary,work,out):
    assert external.run_panel.digest(binary)==(HERE/"preimage/binary.sha256").read_text().strip()
    work.mkdir(parents=True)
    fixtures=work/"fixtures"
    arc,external.structures=DATA[family]
    with tarfile.open(BENCH/arc) as t:
        t.extractall(fixtures,filter="data")
    external.run(fixtures,work,"candidate",binary)
    external.evaluate.collect(work,out,("candidate",))
    for f in ("commands.json","exclusions.json"):
        shutil.copyfile(work/"candidate"/f,out/f)
    info=external.verify(fixtures,out)
    (out/"verification.json").write_text(json.dumps(info,indent=2)+"\n")

def aggregate(out):
    read=external.evaluate.read
    hist=read(BENCH/"gate_round/pooled/cells.csv")
    stable=[dict(r,arm="stable",key=r["key"].removesuffix("-candidate")+"-stable") for r in hist if r["arm"]=="candidate"]
    fixed=[r for r in read(HERE/"preimage/cells.csv") if r["cohort"]=="reciprocal"]
    added=[]
    for f in DATA:
        src=HERE/"disclosed"/f
        arc,_=DATA[f]
        with tempfile.TemporaryDirectory() as tmp:
            with tarfile.open(BENCH/arc) as t:
                t.extractall(tmp,filter="data")
            assert external.verify(Path(tmp),src)==json.loads((src/"verification.json").read_text())
        added.extend(r for r in read(src/"cells.csv") if r["cohort"]=="reciprocal")
    rows=[r for r in hist if r["arm"] in ("official","parent")]+stable+fixed+added
    assert len({r["key"] for r in rows})==len(rows)==144
    out.mkdir(exist_ok=True,parents=True)
    external.run_panel.csvfile(out/"cells.csv",rows)
    external.evaluate.summaries(out)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="op",required=True)
    r=sp.add_parser("run")
    r.add_argument("family",choices=DATA)
    for arg in ("binary","work","out"):
        r.add_argument(arg,type=lambda s:Path(s).resolve())
    a=sp.add_parser("summarize")
    a.add_argument("--write",action="store_true")
    kw=vars(p.parse_args())
    if kw.pop("op")=="run":
        run(**kw)
    elif kw["write"]:
        aggregate(HERE/"disclosed/pooled")
    else:
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)
            aggregate(dest)
            for path in dest.iterdir():
                assert path.read_bytes()==(HERE/"disclosed/pooled"/path.name).read_bytes()
