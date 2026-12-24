"""Audit the public records. Does not start a GPU, Lean, or a network client."""
import argparse
import gzip
import hashlib
import itertools
import lzma
from pathlib import Path
import re
import subprocess
import sys
import tempfile

if not __debug__ or sys.version_info < (3, 11):
    sys.exit("Use Python 3.11+ without -O.")
root = Path(__file__).resolve().parents[1]
comp = root / "computation"
v = comp / "verification"

def digest(path, op=open):
    with op(path, "rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1<<20),b""):
            h.update(block)
        return h.hexdigest()

def build_record():
    log = (root/"checks/lake-build.txt").read_text()
    assert "Build completed successfully" in log
    assert not re.search(r"warning:|error:|sorryAx", log)
    paths = sorted((root/"lean").glob("*.lean"))
    assert len(paths)==14
    for path in paths+[root/f for f in ("lakefile.toml","lean-toolchain","lake-manifest.json")]:
        assert digest(path)+"  "+path.relative_to(root).as_posix()+"\n" in log, path
    names = set()
    for p in paths:
        text = re.sub(r"/-.*?-/|--[^\n]*","",p.read_text(),flags=re.S)
        assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|bv_decide|extern|opaque)\b",text)
        prints = re.findall(r"^#print axioms (\S+)",text,re.M)
        assert prints == re.findall(r"^theorem (\S+)",text,re.M)
        rows = re.findall("^info: lean/"+re.escape(p.name)+r":\d+:\d+: '([^']+)' (.*)$",log,re.M)
        for n,(full,claim) in zip(prints,rows,strict=True):
            assert n.split(".")[-1]==full.split(".")[-1] and full not in names
            names.add(full)
            if claim!="does not depend on any axioms":
                hit=re.fullmatch(r"depends on axioms: \[([^\]]+)\]",claim)
                assert hit and set(hit[1].split(", ")) <= {"propext","Classical.choice","Quot.sound"}
    assert len(names)==103 and "Seal111.asWords (p : Seal111.Inventory)" in log
    print("Build transcript matches all sources and 103 axiom reports. Inventory is a hypothesis.")

def execute(command,cwd=comp,short=False):
    out=subprocess.run([sys.executable,"-B",*map(str,command)],cwd=cwd,check=True,stdout=subprocess.PIPE,text=True).stdout
    print("\n".join(out.strip().splitlines()[-2:]) if short else out.strip(),flush=True)
    return out

def literal_tables():
    # The scripts are serializers. Compare every byte, without invoking Lean.
    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder)
        for name in ("TermData.json","Example.txt"):
            (target/name).write_bytes((v/name).read_bytes())
        for stem,script in (("Terminal","todefs.py"),("Sample","samplify.py")):
            file=stem.lower()+".in"
            (target/file).write_bytes((comp/"main"/file).read_bytes())
            subprocess.run([sys.executable,"-IB",str(comp/"main"/script)],cwd=folder,check=True)
            lean=stem+".lean"
            assert (target/lean).read_bytes()==(root/"lean"/lean).read_bytes()
    print("Reconstructed Sample.lean and Terminal.lean from the tables byte for byte.")

def source_cases():
    tally=[0,0,0]
    for p in (comp/"mainGPU/logs/rejoin.log",v/"TriadLate.log"):
        lines=p.read_text()
        assert lines.endswith("exit=0\n")
        [row]=re.findall(r"^total cases (\d+) tall (\d+) opp \d+ secondary \d+ survive (\d+) ",lines,re.M)
        tally=[x+int(y) for x,y in zip(tally,row,strict=True)]
    assert tally==[57181,4266534,349]
    raw=(v/"RawBanks.log").read_text()
    split=(comp/"mainGPU/logs/snapA.log").read_text()+(v/"LateSnap.log").read_text()
    def batches(log):
        seen={}
        pending=None
        for s in log.splitlines():
            if s.startswith("pending "):
                assert pending is None
                pending=s
                group=[]
            elif s.startswith(("start ","end ","chart ")):
                group.append(s.split()[0] if not s.startswith("chart ") else s)
            elif s.startswith("out "):
                assert s not in seen and pending is not None
                seen[s]=(pending,group)
                pending=None
        assert pending is None and len(seen)==349
        return seen
    assert batches(raw)==batches(split)
    assert digest(v/"banks.bin.xz")+"  banks.bin.xz\n" in raw
    print("Third-axis counts and 349 single-stream vs split domains match.")

def quick():
    build_record()
    pts=[tuple(map(int,s)) for s in (comp/"inputs/U108.txt").read_text().splitlines()]
    assert len(pts)==len(set(pts))==108
    assert all(len(p)==4 and min(p)>=0 and max(p)<7 for p in pts)
    assert all(any(2<=(a-b)%7<=5 for a,b in zip(x,y)) for x,y in itertools.combinations(pts,2))
    print("108 distinct words, all 5778 pairs checked.")
    assert "complete rows 194 pairs 761608 tests 743669080 PASS" in (v/"Third1.log").read_text()
    jobs=[s[5:] for s in (v/"Census1.log").read_text().splitlines() if s.startswith("task ")]
    assert len(jobs)==3048 and jobs==(comp/"main/tasks.txt").read_text().splitlines()
    for args in [("main/massVerify.py",),("verification/cards.py","second"),("verification/pure.py",),
                 ("verification/one.py",),("verification/multi.py","weighted")]:
        execute(args,short=True)
    source_cases()
    execute([v/"example.py"])
    report=execute([v/"capacity.py"],short=True)
    assert "tested 26 abstract 26 remaining histogram [(107, 14), (109, 12)]" in report
    execute([v/"makeMasks.py"])
    literal_tables()

def complete():
    for n,op,h in [
        ("all32.xz.00",lzma.open,"d8b89da67fb3218abd38a3aa8902fd88cb9a750c85c4f1aabeeb4ef3a96f0442"),
        ("all33.bin.gz",gzip.open,"afe048f022f0d4b2bca8b33fdb75ede2740b8fffddebf2b78574c5a1495b3869"),
        ("catalog33.txt",open,"cbd255fe98d87d3190c15dd8dc28ee09558f9bf6de2553c988d9dc81be48471a")]:
        assert digest(comp/"inputs"/n,op)==h
    execute([v/"banks.py"],short=True)

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--banks",action="store_true",help="also recheck all 1,270,544 initial charts and catalogue byte hashes")
    args=cli.parse_args()
    quick()
    if args.banks:
        complete()
    print("PASS. CPU cross-checks only. Upstream enumerations require a separate replay.")
