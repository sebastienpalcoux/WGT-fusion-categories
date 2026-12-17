"""Report each executed continue in profiles() with its actual input multiplicity.

Call with the path to verification/rank as a single argument.
The instrumented function is temporary and its delivered rows must match the original.
This is a control-flow guide to the accompanying mathematical proof.
"""
import ast
import sys
from collections import Counter,defaultdict
from pathlib import Path
from hashlib import sha256
assert __debug__ and len(sys.argv)==2
path=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(path))
import census
original=(path/'census.py').read_text()
program=ast.parse(original)
function=next(t for t in program.body if isinstance(t,ast.FunctionDef) and t.name=='profiles')
branches=defaultdict(Counter)
first=next(n.lineno for n in ast.walk(function) if isinstance(n,ast.For) and isinstance(n.target,ast.Name) and n.target.id=='m')
def record(line,env):
    m=env['m'] if line>first else '-'
    branches[line][m]+=1
class Instrument(ast.NodeTransformer):
    def visit_Continue(self,node):
        call=ast.parse(f'_log({node.lineno},locals())').body[0]
        return [ast.copy_location(call,node),node]
function=Instrument().visit(function)
module=ast.fix_missing_locations(ast.Module(body=[function],type_ignores=[]))
ns=vars(census).copy()
ns['_log']=record
exec(compile(module,'<instrumented profiles>','exec'),ns)
rows=[row for row in ns['profiles']() if census.pure_bound(row)]
assert sha256(''.join(f'{i} {row}\n' for i,row in enumerate(rows)).encode()).hexdigest()=='48b42f30148ba7adaf9b691fed09de13a058cbf2e5df937991ccbe92c4104e80'
refs={
460:'joined-seven kern7general',
462:'seven2exact',
464:'five-seven',
468:'threepackets other-doubled-seven',
471:'packet23',
473:'repeat717',
477:'reserve basicrank',
497:'two-full74',
500:'sparse13six',
503:'packet23',
507:'mixpure4',
511:'mixpure35',
515:'both713',
519:'principal7mix',
521:'tight-eleven',
524:'pair-eleven two-odd-eleven',
526:'pair-thirteen',
528:'two-packet-four three-fours',
534:'mixpure74',
537:'largeshift',
540:'largeshift three71113',
543:'bigone',
548:'mixedpair75 five-seven quartets357',
550:'fixed-five',
552:'eights75',
560:'paired-packets',
566:'higher',
572:'edge513',
574:'five1113',
576:'single-app',
578:'double-four',
582:'mixed717',
584:'four-seventeen',
586:'four-joint',
588:'any13',
590:'all-thirteen',
593:'sparse7six',
599:'two-pair-small',
604:'bigone-general',
607:'mixedtwo75',
613:'mixed61113',
616:'four17m4',
622:'mixed5711last',
626:'61775',
628:'five1119nu',
634:'mixed713six',
641:'four75',
643:'four132',
649:'mixed61113',
652:'oddfour75 mixed51175',
655:'single175711 pure-count',
659:'single7713',
662:'h7odd75',
665:'seven71175',
676:'gram6general',
679:'q2375',
683:'singlefour74',
685:'singlefour74 q71174',
691:'twin6small',
695:'kern7general',
697:'triple1113',
703:'four-weight',
706:'sevenm6',
708:'census',
711:'census',
722:'61775',
773:'four-isolated73',
819:'paired75',
824:'doublegram75 single75',
833:'single75',
848:'high75 paired6more',
854:'dual75runs high75 paired57',
859:'dual75runs high75 paired57',
871:'high75 paired57',
879:'single713',
894:'pairsfast small513',
925:'symbol-5711',
933:'two-eleven two-seventeen joint1113',
940:'joint713',
}
assert set(refs)==set(branches)
print('source_line','total','before_m',*(f'm={x}' for x in [0,1,2,3,4,5,6]),'manuscript_labels',sep='\t')
for line,c in sorted(branches.items()):
    assert set(c)<={'-',0,1,2,3,4,5,6}
    print(line,sum(c.values()),*(c[m] for m in ('-',0,1,2,3,4,5,6)),','.join('sq:'+x for x in refs[line].split()),sep='\t')
