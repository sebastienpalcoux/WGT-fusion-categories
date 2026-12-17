#!/usr/bin/env python3
"""Run the exact finite checks. See README.md for the mathematical scope."""
import argparse
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PY = sys.executable
CXX = os.environ.get("CXX","g++")
ENV = dict(os.environ, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
PARTS = ("profiles","dyadic","six","quintic","seventy-two","paired","ternary","degree18","shortlist","positive9","ternary-twenty","ordinary-twenty","positive6","ordinary-seventy","ordinary-contacts","ordinary-eighteen","d72","orbit40","ot5","ordinary-low","eighty","twocolor" ,"ordinary-shadow","inertia13","neutral80","ordinary-forty","p7","ordinary-all","positive-forced","positive20","positive-active","positive-144","seven","transfer","twelve-hom","twelve-type-I","twelve-targets","twelve-coverage","twelve-shape-four","twelve-shape-three-local","twelve-phase","negative48","common48","twelve-negative","twelve-combine72","degree36","degree144","degree72","fourth72","line48","twelve-neutral-six","neutral48","columns48","tern48","positive48","twelve-graph","twelve-nine")

def execute(cmd, *, src=None, dst=None, wd=ROOT):
    inp = src.open("rb") if src else subprocess.DEVNULL
    out = dst.open("wb") if dst else subprocess.PIPE
    try:
        p = subprocess.run(cmd, cwd=wd, env=ENV, stdin=inp, stdout=out,
                           stderr=subprocess.PIPE)
    finally:
        if src: inp.close()
        if dst: out.close()
    if p.returncode:
        if p.stdout: print(p.stdout.decode(errors="replace")[-1600:], file=sys.stderr)
        print(p.stderr.decode(errors="replace")[-1600:], file=sys.stderr)
        raise SystemExit(f"Check failed at {cmd}.")
    return (p.stdout or b"").decode(), p.stderr.decode()

def verify(name, build, sanitize):
    def compile_cpp(rel):
        exe=build/rel.replace("/","-")
        flags=["-std=c++17","-O3"]
        if sanitize:
            flags += ["-O2","-fsanitize=undefined","-fno-sanitize-recover=all"]
        _, msg=execute([CXX,*flags,ROOT/(rel+".cpp"),"-o",exe])
        if msg: print(msg,file=sys.stderr)
        return exe

    if name=="twelve-targets":
        return execute([PY,"twelve-targets.py"]+(["--ubsan"] if sanitize else []))[0]
    if name in ("degree36","degree144","degree72","fourth72"):
        wd=build/name
        shutil.copytree(ROOT/name,wd,dirs_exist_ok=True)
        if sanitize:
            for p in wd.rglob("*.py"):
                p.write_text(p.read_text().replace("'g++',","'g++','-fsanitize=undefined','-fno-sanitize-recover=all',"))
            p=wd/"run.sh"
            p.write_text(p.read_text().replace("g++ ","g++ -fsanitize=undefined -fno-sanitize-recover=all "))
        return "".join(execute(["sh","run.sh"],wd=wd))
    if name=="common48":
        sections = ["isolate","pure","seven","low","joint5","common"]
        return "".join("\n"+x+"\n"+execute([PY,"common48/"+x+".py"])[0] for x in sections)
    if name=="transfer":
        return execute([PY,"transfer/run.py"]+(["--ubsan"] if sanitize else []))[0]
    if name in ("twelve-hom","twelve-type-I","twelve-coverage","twelve-shape-four","twelve-shape-three-local","twelve-phase","twelve-negative","twelve-combine72","negative48","line48","twelve-neutral-six","neutral48","columns48","tern48","positive48","twelve-graph","twelve-nine"):
        return execute([PY,name+".py"])[0]
    if name=="ot5":
        wd=build/"ot5"
        shutil.copytree(ROOT/name,wd,dirs_exist_ok=True)
        script=wd/"run.sh"
        if sanitize:
            script.write_text(script.read_text().replace("-O2 ","-O2 -fsanitize=undefined -fno-sanitize-recover=all "))
        p=subprocess.run(["sh","run.sh"],cwd=wd,stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT,env=ENV)
        out=p.stdout.decode()
        if p.returncode: raise SystemExit(out[-1600:])
        return out
    if name=="p7":
        wd=build/"p7"
        shutil.copytree(ROOT/name,wd,dirs_exist_ok=True)
        env=ENV.copy()
        if sanitize:
            env["CXXFLAGS"]="-O2 -fsanitize=undefined -fno-sanitize-recover=all"
        p=subprocess.run(["sh","run.sh"],cwd=wd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env)
        out=p.stdout.decode()
        if p.returncode: raise SystemExit(out[-1600:])
        return out
    if name=="ordinary-all":
        opts=["--sanitize"] if sanitize else []
        out,msg=execute([PY,name+".py",*opts])
        if msg: print(msg,file=sys.stderr)
        return out
    if name=="positive6":
        temp=build/"p6working"
        temp.mkdir(exist_ok=True)
        exe=compile_cpp("positive6/search")
        result=""
        for program in ("joint", "matrices", "degrees", "search", "verify"):
            cmd=[exe] if program=="search" else [PY,ROOT/name/(program+".py")]
            out,err=execute(cmd,wd=temp)
            if err: raise RuntimeError(err)
            result+=out
        return result
    if name in ("shortlist","positive9","ternary-twenty","ordinary-twenty","ordinary-seventy","ordinary-contacts","ordinary-eighteen","d72","orbit40" ,"ordinary-low","eighty","twocolor" ,"ordinary-shadow","inertia13","neutral80","ordinary-forty","positive-forced","positive20","positive-active","positive-144"):
        return "".join(execute([PY,name+".py"]))
    if name=="profiles":
        return "".join(execute([PY,"check_profiles.py"]))
    if name=="dyadic":
        return "".join(execute([compile_cpp("check_dyadic")]))
    if name=="six":
        return "".join(execute([PY,"dyadic6.py",compile_cpp("dyadic6")]))
    if name in ("quintic","seventy-two","paired","ternary"):
        task={"quintic":"quintic", "seventy-two":"dyadic72", "paired":"paired_last", "ternary":"ternary"}[name]
        return "".join(execute([PY,task+".py"]))
    marks=build/(name+".marked")
    gram=build/(name+".gram")
    def stage(s):
        print(f"[{name}] {s}",file=sys.stderr,flush=True)
    stage("marked submatrices")
    _, m=execute([PY,name+"/positive8.py"],dst=marks)
    stage("Gram completions")
    _, g=execute([compile_cpp(name+"/gram8")],src=marks,dst=gram)
    stage("signed degrees and complementary column")
    systems=build/"candidates.txt"
    _,err=execute([compile_cpp(name+"/fastdeg")],src=gram,dst=systems)
    contents=systems.read_text()
    if name=="seven":
        return m+g+err+contents
    before,sep,after=contents.partition("orbits systems congruences norm256 survivors\n")
    if not sep: raise SystemExit("Missing summary of the degree search.")
    cases=before.count("found ")
    if cases!=217 or sum(int(row.split()[-1]) for row in after.splitlines())!=cases:
        raise SystemExit("Unexpected count for the complementary column.")
    systems.write_text(before)
    stage("four additional rows")
    out,stats=execute([compile_cpp(name+"/extra"),"4"],src=systems)
    if out or stats.strip()!="217 systems, 0 passed at depth 4":
        raise SystemExit("Inconsistent additional-row search.")
    return m+g+err+sep+after+stats

def main():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE","") not in ("","0"):
        raise SystemExit("Keep assertions enabled, including in the subprocesses.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--part", action="append", choices=PARTS,
                    help="run only this check (repeatable)")
    ap.add_argument("--sanitize",action="store_true",help="enable C++ undefined behavior checks")
    args=ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        for name in args.part or PARTS:
            print(f"=== {name} ===",flush=True)
            report=verify(name,Path(tmp),args.sanitize).strip()
            print(report,flush=True)
            reference=ROOT/"expected"/(name+".txt")
            if report!=reference.read_text().strip():
                raise SystemExit(f"Transcript differs from {reference}.")
    print("All requested checks completed.",flush=True)
if __name__=="__main__": main()

