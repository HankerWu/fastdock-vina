"""Restore the archived candidate and independently rebuild the registered CLI."""
import argparse
import hashlib
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
SOURCE="66e616972d30057f82f773d4ccdb98c4b088a784"
SRC_TREE="651fa120e1a7a406210df832d7f5c6817c3fe15e"
BUILD_SRC="/workspace/scratch/be4269cdadd5/rbsource"
BOOST="/tmp/fastdock-ache-tools/boost"

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rebuild(work, boost, expected, jobs):
    work=work.resolve()
    work.mkdir(parents=True)
    src=work/"source"
    subprocess.run(["git","clone","--local","--no-checkout",str(ROOT),str(src)],check=True)
    subprocess.run(["git","-C",src,"fetch",str(HERE/"candidate.bundle"),"HEAD"],check=True)
    got=subprocess.check_output(["git","-C",src,"rev-parse","FETCH_HEAD","FETCH_HEAD:src"],text=True).splitlines()
    assert got==[SOURCE,SRC_TREE]
    # This is a fresh --no-checkout clone. Detach HEAD before populating just
    # the candidate source, so later instrumentation sees its actual revision.
    subprocess.run(["git","-C",src,"update-ref","--no-deref","HEAD",SOURCE],check=True)
    subprocess.run(["git","-C",src,"restore","--source=HEAD","--staged","--worktree",
                    "--","src","tools/build.py"],check=True)
    wrapper=work/"cxx"
    flags=[f"-ffile-prefix-map={src}={BUILD_SRC}"]
    # RUNPATH is recorded in ELF; map source paths and keep the original Boost path.
    wrapper.write_text("#!/usr/bin/env python3\nimport os,sys\n"
                       +f"os.execv('/usr/bin/c++', ['c++', {flags[0]!r}] + "
                       +f"[x.replace({str(boost)!r}, {BOOST!r}) for x in sys.argv[1:]])\n")
    wrapper.chmod(0o755)
    cmd=[sys.executable,str(src/"tools/build.py"),"--boost-prefix",str(boost),"--cxx",str(wrapper),
         "--jobs",str(jobs),"--output-dir",str(work/"build")]
    t=time.monotonic()
    with (work/"build.log").open("w") as log:
        p=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT)
        _,status,usage=os.wait4(p.pid,0)
        p.returncode=os.waitstatus_to_exitcode(status)
    binary=work/"build/vina"
    assert p.returncode==0,work/"build.log"
    data={"revision":SOURCE,"src_tree":SRC_TREE,"command":cmd,"returncode":p.returncode,
          "boost_header_version":next(line for line in (boost/"include/boost/version.hpp").read_text().splitlines()
                                      if line.startswith("#define BOOST_VERSION ")),
          "compiler_version":subprocess.check_output(["c++","--version"],text=True).splitlines()[0],
          "binary_sha256":digest(binary),
          "first_build_sha256":digest(expected) if expected else (HERE/"preimage/binary.sha256").read_text().strip(),
          "build_cpu_s":usage.ru_utime+usage.ru_stime,
          "build_wall_s":time.monotonic()-t,"peak_rss_kib":usage.ru_maxrss,
          "patch_sha256":digest(HERE/"preimage.patch"),"checked_help":{}}
    for flag in ("--version","--help","--help_advanced"):
        actual=subprocess.check_output([binary,flag])
        measured=hashlib.sha256(actual).hexdigest()
        if expected:
            assert actual == subprocess.check_output([expected,flag])
        else:
            assert measured == json.loads((HERE/"rebuild.json").read_text())["checked_help"][flag]
        data["checked_help"][flag]=measured
    (work/"receipt.json").write_text(json.dumps(data,indent=2)+"\n")
    assert data["binary_sha256"]==data["first_build_sha256"],data


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("work","boost"):
        p.add_argument(arg,type=lambda s:Path(s).resolve())
    p.add_argument("expected",nargs="?",type=lambda s:Path(s).resolve(),help="optional first-build binary")
    p.add_argument("--jobs",type=int,default=2)
    rebuild(**vars(p.parse_args()))
