"""Rebuild the candidate at its real Git revision with the registered path remapping."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

REV = "b3c5e4696f62319a0bf4e59b252b61298bfda8c3"
TREE = "c8a8b7e7c622e9edf42dc662b73592a937e04b84"
BUILD_ROOT = "/workspace/scratch/8cc2f4a2fd04"
HERE = Path(__file__).resolve().parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("boost",type=Path);p.add_argument("output",type=Path);p.add_argument("--jobs",type=int,default=3)
    args=p.parse_args()
    repo=HERE.parents[2];out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    git=["git","-C",str(repo)]
    if subprocess.check_output(git+["rev-parse",REV+":src"],text=True).strip()!=TREE:
        raise ValueError("Candidate src tree changed")
    compiler=shutil.which("c++")
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/"source";src.mkdir()
        archive=subprocess.check_output(git+["archive",REV,"src","tools/build.py"])
        subprocess.run(["tar","-x","-C",src],input=archive,check=True)
        wrapper=Path(tmp)/"cxx"
        options=[compiler,"-ffile-prefix-map="+str(src)+"="+BUILD_ROOT+"/candidate",
                 "-ffile-prefix-map="+str(args.boost.resolve())+"="+BUILD_ROOT+"/boost"]
        wrapper.write_text("#!/bin/sh\nexec "+shlex.join(options)+' "$@"\n')
        wrapper.chmod(0o755)
        subprocess.run([sys.executable,src/"tools/build.py","--boost-prefix",args.boost.resolve(),
                        "--output-dir",out,"--cxx",wrapper,"--jobs",str(args.jobs)],check=True)
    state=json.loads((HERE/"build.json").read_text())
    digest=hashlib.sha256((out/"vina").read_bytes()).hexdigest()
    print("Rebuilt",TREE,"ELF",digest)
    if digest!=state["candidate_elf_sha256"]:
        raise SystemExit("Separate compiler/dependency identity; named reference ELF was not reproduced")


if __name__=="__main__":
    main()
