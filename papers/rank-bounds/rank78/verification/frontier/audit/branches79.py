"""Report each executed continue in profiles() with its actual input multiplicity.

From verification/frontier/audit, call with the path to ../rank as a single argument.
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
assert sha256(''.join(f'{i} {row}\n' for i,row in enumerate(rows)).encode()).hexdigest()=='73008bb72c58e3f089f7feb6ecefd5043f125a5937e623ef739659c63d3e3b5d'
refs={
487:'joined-seven kern7general',
489:'seven2exact',
491:'five-seven',
495:'threepackets other-doubled-seven',
498:'packet23',
504:'reserve basicrank',
527:'sparse13six',
530:'packet23',
548:'tight-eleven',
551:'pair-eleven two-odd-eleven',
553:'pair-thirteen',
555:'two-packet-four three-fours',
564:'largeshift',
567:'largeshift three71113',
570:'bigone',
575:'mixedpair75 five-seven quartets357',
577:'fixed-five',
579:'eights75',
587:'paired-packets',
590:'extra-packets',
593:'higher',
601:'five1113',
603:'single-app',
605:'double-four',
609:'mixed717',
611:'four-seventeen',
613:'four-joint',
615:'any13',
617:'all-thirteen',
620:'sparse7six',
626:'two-pair-small',
631:'bigone-general',
634:'mixedtwo75',
643:'four17m4',
649:'mixed5711last',
655:'five1119nu',
668:'four75',
670:'four132',
682:'single175711 pure-count fourmore76',
686:'single7713',
689:'h7odd75',
703:'gram6general',
706:'q2375',
710:'singlefour74',
712:'singlefour74 q71174',
718:'twin6small',
722:'kern7general',
724:'triple1113',
735:'census census76',
738:'census census76',
800:'four-isolated73',
846:'paired75',
851:'doublegram75 single75',
860:'single75 fourmore76',
875:'high75 paired6more',
881:'dual75runs high75 paired57 fourmore76',
886:'dual75runs high75 paired57 fourmore76',
898:'high75 paired57',
906:'single713 fourruns76',
952:'symbol-5711',
960:'two-eleven two-seventeen joint1113',
967:'joint713',
}
delta=next(t.lineno for t in program.body if isinstance(t,ast.FunctionDef) and t.name=='profiles')-472
for k in (609,634,668,682,689,846,851,860,875,881,886,898,906):del refs[k]
for k in (514,516,941):refs[k]='eights79'
refs[579]='eights79'
refs[735]=refs[738]='census census76 census77 census78 census79'
for k in (649,):del refs[k]
refs={k+delta:v for k,v in refs.items()}
assert set(refs)==set(branches),(set(refs)-set(branches),set(branches)-set(refs),delta)
print('source_line','total','before_m',*(f'm={x}' for x in [0,1,2,3,4,5,6,7,8]),'manuscript_labels',sep='\t')
for line,c in sorted(branches.items()):
    assert set(c)<={'-',0,1,2,3,4,5,6,7,8}
    print(line,sum(c.values()),*(c[m] for m in ('-',0,1,2,3,4,5,6,7,8)),','.join('sq:'+x for x in refs[line].split()),sep='\t')
