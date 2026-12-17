"""Replay the complete joint chart, independent of any numerical ledger."""
from collections import Counter
from math import prod
from multiproject import firsts, factors
from manyrules import CHART, proof


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    total=Counter()
    print('p N raw preliminary exceptions(t,ordinary,positive)')
    for (p,N),expected in sorted(CHART.items()):
        assert p>3 and factors(p)==((p,p),) and N%p and len(factors(N))>=2
        assert N%2 or N%4==0
        raw,pre,witness=firsts(p,N)
        actual=tuple((t,witness.get((t,False),0),witness.get((t,True),0))
                     for t in sorted({t for t,pos in witness}))
        assert actual==expected,(p,N,actual,expected)
        assert N%2==0 or not actual
        print(p,N,raw,pre,actual)
        total['keys']+=1
        total['exceptional']+=bool(actual)
        total['raw']+=raw
        total['pre']+=pre
        total['triples']+=len(actual)
    print('Totals',dict(total))
    assert proof({2:9,3:7,5:2,7:2},True)==('fam:dual',)
    assert proof({2:4,3:4,5:2,7:2,11:3})==('fam:dual',)
