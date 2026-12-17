"""Supplement to fam:multisquare for symbolic families. No dimension cutoff."""
EXTRA_CHART={
    (5, 264): (),
    (5, 672): (),
    (5, 784): (),
    (5, 1176): (),
    (5, 1404): ((61, 2, 2),),
    (5, 2376): ((7, 2, 2), (59, 2, 2), (61, 2, 2)),
    (5, 2808): ((23, 2, 2), (61, 2, 2)),
    (5, 4256): (),
    (5, 5472): ((17, 2, 2),),
    (7, 352): (),
    (7, 400): (),
    (7, 540): ((11, 2, 0),),
    (7, 748): (),
    (7, 832): (),
    (7, 1044): (),
    (7, 1116): ((19, 2, 2),),
    (7, 1188): ((5, 2, 4),),
    (7, 1404): (),
    (7, 1824): (),
    (7, 1836): ((29, 2, 2),),
    (7, 1980): (),
    (7, 2340): ((17, 2, 2),),
    (7, 2900): (),
    (7, 6975): (),
    (11, 221): (),
    (11, 520): (),
    (11, 567): (),
    (11, 624): (),
    (11, 735): (),
    (11, 816): ((7, 15, 15),),
    (11, 1176): (),
    (11, 1404): ((5, 4, 4),),
    (13, 189): (),
    (13, 308): (),
    (13, 400): (),
    (13, 460): (),
    (13, 621): (),
    (13, 816): (),
    (17, 140): (),
    (17, 297): (),
    (17, 468): (),
    (17, 540): (),
    (17, 945): (),
    (17, 1300): (),
    (17, 2079): (),
    (17, 2288): (),
    (19, 315): (),
    (23, 540): (),
    (23, 1755): (),
    (31, 700): (),
}

def replay():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    from multiproject import factors, firsts
    from manyrules import CHART
    assert not set(CHART).intersection(EXTRA_CHART)
    raw=pre=triples=exceptions=0
    for (p,N),expected in EXTRA_CHART.items():
        assert p>3 and factors(p)==((p,p),) and N%p and len(factors(N))>=2
        assert N%2 or N%4==0
        before,after,witness=firsts(p,N)
        actual=tuple((t,witness.get((t,False),0),witness.get((t,True),0))
                     for t in sorted({t for t,pos in witness}))
        assert actual==expected,(p,N,actual,expected)
        assert N%2==0 or not actual
        raw+=before
        pre+=after
        triples+=len(actual)
        exceptions+=bool(actual)
        print(p,N,before,after,actual)
    print("Keys",len(EXTRA_CHART),"nonempty",exceptions,"raw",raw,
          "preliminary",pre,"triples",triples)

if __name__=="__main__":
    replay()
