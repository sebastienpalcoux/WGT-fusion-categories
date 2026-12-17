"""Run the short, printed dimension tests from this fixed, vetted manuscript.

The file must have the copy's SHA-256 digest. Run only on trusted code.
The longer computations have their own separate verifier.
"""
import hashlib
import re
from pathlib import Path
from sys import argv

DIGEST="805226554d87ee399122eafbe8e4282750ce66fcea3fc825eae5309465de8ff2"

def run(label,code):
    print("Begin",label,flush=True)
    exec(compile(code,label,"exec"),{"__name__":"__main__"})
    print("Passed",label,flush=True)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    doc=Path(argv[1] if len(argv)>1 else Path(__file__).resolve().parents[1]/"Dimension.tex")
    content=doc.read_bytes()
    if hashlib.sha256(content).hexdigest()!=DIGEST:
        raise ValueError("The manuscript has changed. Check that the copy is correct.")
    blocks=re.findall(r'\\begin\{verbatim\}\n(.*?)\\end\{verbatim\}', content.decode(), re.S)
    assert len(blocks)==29
    for i,b in enumerate(blocks):
        if i==3:
            assert b.startswith("python3 positive8.py")
            continue
        if i==26:
            assert "x==-20" in b
            continue
        if i==10:
            assert "if p==4" in b
            continue
        if i==20:
            base=blocks[1]
            spec="A = [v*3**i*5**j for i in range(1,4)"
            assert base.count(spec)==base.count("assert not list(first(3,1))")==1
            b=base.replace(spec,spec[:-2]+'5)').replace("assert not list(first(3,1))",b.strip())
            b+="\nassert len(list(first(1,1)))==28\n"
        assert b.startswith(("import ","from "))
        if i==17:
            b=blocks[9].split("D=[2**i*5**j")[0]+b
        run(f"Listing {i+1}", b)
    a=blocks[9]
    start='    K=[row for row,x in zip(T,f) if x in (-2,4)]'
    stop='    K=[row for i,(row,x) in enumerate(zip(T,f)) if x in (-2,4) or i<n and x==10]'
    assert a.count(start)==a.count('assert count==6')==1
    run("Listing 10 with R marked",a.replace(start,stop).replace("assert count==6","assert count==0"))
    step='                    count+=1'
    assert a.count(step)==1
    run("Listing 10 with listing 11",a.replace(step,blocks[10].rstrip()+'\n'+step))
    assert a.count("range(5) for j in range(3)")==1
    assert a.count("(-2,)+u")==1 and a.count("in (-2,4)")==2
    e=a.replace("range(5) for j in range(3)","range(6) for j in range(3)")
    e=e.replace("(-2,)+u","(4,)+u").replace("in (-2,4)","in (-2,4,-8)")
    mark=start.replace("in (-2,4)","in (-2,4,-8)")
    assert e.count(mark)==1
    r=e.replace(mark,blocks[26].rstrip()).replace("assert count==6","assert count==0")
    v=e.replace(step,"                    if p==4: assert -32 in f[len(m):len(m)+len(U)]\n"+step)
    run("Degree 36 and active 288",v)
    run("Degree 36 with neutral R marked",r)

    print("All printed Python tests passed.")
