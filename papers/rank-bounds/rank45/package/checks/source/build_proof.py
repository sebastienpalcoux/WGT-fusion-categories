#!/usr/bin/env python3
"""Build the shared overview.pdf and diagram.pdf from the adjacent proof.json.

Requires Python, ReportLab and Matplotlib. Both outputs are vector PDFs.
Example from the delivery root:
    python3 checks/source/build_proof.py --output-dir .
The mathematical displays are drawn from their exact source formulas.
No SVG, PNG, generated imagery or external network resources are used.
"""
from pathlib import Path
import argparse, json, math
from hashlib import sha256
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4, A3, landscape
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.graphics.shapes import Drawing, Rect, Line, String, Circle, Polygon, Path as GPath, Group
from reportlab.graphics import renderPDF
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, KeepTogether
from reportlab.lib.styles import ParagraphStyle
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties, findfont
import matplotlib
matplotlib.rcParams['mathtext.fontset']='dejavuserif'
ROOT=Path(__file__).resolve().parent
OUTPUT_DIR=ROOT
SPEC_BYTES=(ROOT/"proof.json").read_bytes()
SPEC=json.loads(SPEC_BYTES)
CORRECTIONS={item['id']:item for item in SPEC['proof_corrections']}
RETAINED={item['id']:item for item in SPEC['retained_proof_corrections']}
assert set(CORRECTIONS)=={'categorical_s_convention','global_stabilizer','finite_kernel','mixed_reservations'}
assert set(RETAINED)=={'rotation_dual','normalization_residue','nonsquare_phase_count','valuation_one_dependency'}
assert all(item['lean_source_changed'] is False for item in list(CORRECTIONS.values())+list(RETAINED.values()))
assert SPEC['rendering']['vector_pdf_outputs_only'] is True
PROOF_STRUCTURE_SUBJECT='proof_structure_sha256='+sha256(SPEC_BYTES).hexdigest()
assert sum(o['count'] for o in SPEC['obstructions'])==SPEC['archive']['total']
assert SPEC['archive']['square']+SPEC['archive']['nonsquare']==SPEC['archive']['total']
assert SPEC['formal_scope']['retained_stronger_arithmetic_inputs']==['P44','Plo','C']
assert SPEC['formal_scope']['preprocessing_inputs_used_conventionally']==['P44','Plo']
assert SPEC['formal_scope']['successful_square_planning_used_conventionally'] is True
assert SPEC['formal_scope']['direct_coverage_predicate']=='Rank45Theory.SpecializedCoverage'
assert SPEC['formal_scope']['direct_rank_endpoint']=='Rank45Theory.conclusion_of_elementary_coverage'
assert SPEC['formal_scope']['stronger_arithmetic_C_asserted_by_this_revision'] is False
assert SPEC['formal_scope']['coverage_preservation_recovered'] is True
assert SPEC['coverage_recovery']['actual_data_necessity_already_proved'] is True
assert SPEC['coverage_recovery']['historical_run_remains_external'] is True
DRAWN_EDGES=[['D','R'],['D','S'],['R','N'],['S','N'],['N','C'],['C','Q'],['S','E'],['E','Q']]
assert {tuple(e) for e in SPEC['logical_dependencies']}=={tuple(e) for e in DRAWN_EDGES}
assert SPEC['visual_edges']==SPEC['logical_dependencies']
assert SPEC['rank_bound']==45 and SPEC['hypothetical_rank_max']==44
FONT=Path('/usr/share/fonts/truetype/dejavu')
def resolve_font(filename, family, weight='normal', style='normal'):
    system_font=FONT/filename
    if system_font.is_file():
        return str(system_font)
    # Matplotlib includes DejaVu fonts, so the sources also build on machines
    # without the Linux system-font directory used for the supplied PDFs.
    return findfont(FontProperties(family=family,weight=weight,style=style),
                    fallback_to_default=False)
for alias,filename,family,weight,style in [
    ('Sans','DejaVuSans.ttf','DejaVu Sans','normal','normal'),
    ('SansBold','DejaVuSans-Bold.ttf','DejaVu Sans','bold','normal'),
    ('Serif','DejaVuSerif.ttf','DejaVu Serif','normal','normal'),
    ('SerifItalic','DejaVuSerif-Italic.ttf','DejaVu Serif','normal','italic')]:
    pdfmetrics.registerFont(TTFont(alias,resolve_font(filename,family,weight,style)))
pdfmetrics.registerFontFamily('Sans',normal='Sans',bold='SansBold',italic='Sans',boldItalic='SansBold')
pdfmetrics.registerFontFamily('Serif',normal='Serif',bold='Serif',italic='SerifItalic',boldItalic='SerifItalic')
INK=colors.HexColor('#172A3A'); MUTED=colors.HexColor('#536578'); RULE=colors.HexColor('#D5DFE8')
ACC=[colors.HexColor(x) for x in ['#B34B21','#7050B2','#007E91','#B83766']]
PALE=[colors.HexColor(x) for x in ['#FBF4F0','#F5F2FB','#EFF8FA','#FCF2F6']]
GOLD=colors.HexColor('#945B0B'); GOLDPALE=colors.HexColor('#FFF2DC')
GREEN=colors.HexColor('#23695D'); GREENPALE=colors.HexColor('#E5F2EE')
WHITE=colors.white

def mathdrawing(expr,size=16,color=INK):
    tp=TextPath((0,0),'$'+expr+'$',size=size,prop=FontProperties(family='DejaVu Serif'))
    bb=tp.get_extents(); p=GPath(fillColor=color,strokeColor=None)
    verts=tp.vertices; codes=tp.codes; i=0; cur=(0,0)
    while i<len(codes):
        code=codes[i]; x,y=verts[i]; x-=bb.x0; y-=bb.y0
        if code==1: p.moveTo(x,y); cur=(x,y)
        elif code==2: p.lineTo(x,y); cur=(x,y)
        elif code==3:
            x2,y2=verts[i+1]; x2-=bb.x0; y2-=bb.y0
            p.curveTo(cur[0]+2*(x-cur[0])/3,cur[1]+2*(y-cur[1])/3,x2+2*(x-x2)/3,y2+2*(y-y2)/3,x2,y2)
            cur=(x2,y2); i+=1
        elif code==4:
            x2,y2=verts[i+1]; x3,y3=verts[i+2]; x2-=bb.x0; y2-=bb.y0; x3-=bb.x0; y3-=bb.y0
            p.curveTo(x,y,x2,y2,x3,y3); cur=(x3,y3); i+=2
        elif code==79: p.closePath()
        i+=1
    dr=Drawing(bb.width+2,bb.height+5); dr.add(p); return dr

def formula(d,expr,x,y,w,size=16,color=INK):
    m=mathdrawing(expr,size,color); scale=min(1,w/m.width)
    g=Group(m); g.scale(scale,scale); g.translate(x+(w-m.width*scale)/2,y)
    d.add(g); return m.height*scale

def wrap(text,width,font='Sans',size=10.5):
    rows=[]
    for par in text.split('\n'):
        cur=''
        for word in par.split():
            nxt=(cur+' '+word).strip()
            if cur and pdfmetrics.stringWidth(nxt,font,size)>width:
                rows.append(cur); cur=word
            else: cur=nxt
        rows.append(cur)
    return rows

def text(d,s,x,y,w,size=10.5,leading=14,font='Sans',color=INK):
    lines=wrap(s,w,font,size)
    for j,line in enumerate(lines): d.add(String(x,y-j*leading,line,fontName=font,fontSize=size,fillColor=color))
    return y-len(lines)*leading

def badge(d,s,x,y,w,fill=GOLDPALE,color=GOLD,size=8.2):
    d.add(Rect(x,y,w,18,rx=9,ry=9,fillColor=fill,strokeColor=None))
    d.add(String(x+w/2,y+5.3,s,textAnchor='middle',fontName='SansBold',fontSize=size,fillColor=color))

def card(d,x,y,w,h,color,title,node=None):
    d.add(Rect(x+1.2,y-2,w,h,rx=9,ry=9,fillColor=colors.HexColor('#DDE5EC'),strokeColor=None))
    d.add(Rect(x,y,w,h,rx=9,ry=9,fillColor=WHITE,strokeColor=RULE,strokeWidth=.55))
    d.add(Line(x+2,y+10,x+2,y+h-10,strokeColor=color,strokeWidth=2.5))
    text(d,title,x+12,y+h-21,w-43,11.4,14,'SansBold')
    if node:
        d.add(Circle(x+w-18,y+h-18,8.6,fillColor=color,strokeColor=None))
        d.add(String(x+w-18,y+h-21.1,node,textAnchor='middle',fontName='SansBold',fontSize=8,fillColor=WHITE))

def arrow(d,x1,y1,x2,y2,color=MUTED):
    d.add(Line(x1,y1,x2,y2,strokeColor=color,strokeWidth=.85))
    a=math.atan2(y2-y1,x2-x1); s=4.5
    pts=[x2,y2,x2-s*math.cos(a)+s*.55*math.sin(a),y2-s*math.sin(a)-s*.55*math.cos(a),x2-s*math.cos(a)-s*.55*math.sin(a),y2-s*math.sin(a)+s*.55*math.cos(a)]
    d.add(Polygon(pts,fillColor=color,strokeColor=None))

def make_picture():
    W,H=landscape(A3); d=Drawing(W,H); d.add(Rect(0,0,W,H,fillColor=WHITE,strokeColor=None))
    text(d,'PROOF ARCHITECTURE',26,H-27,600,9,12,'SansBold',MUTED)
    text(d,'Rank ≥ 45: the proof in one picture',26,H-61,1000,25,29,'SansBold')
    text(d,SPEC['title'],26,H-83,700,11.5,15,color=MUTED)
    text(d,'Sebastian Burciu  ·  Jingcheng Dong  ·  Sébastien Palcoux',W-427,H-83,402,9.8,13,color=MUTED)
    text(d,'One structural theory gives two outputs: necessary search rules and five direct archive obstructions.',26,H-107,W-52,11.2,14)
    margin=26; gap=24; cw=(W-2*margin-3*gap)/4; xs=[margin+i*(cw+gap) for i in range(4)]
    top=H-127; bottom=113
    headings=['INTEGER COORDINATES','NECESSARY STRUCTURE','SOURCE AND ARCHIVE','FIVE DIRECT OBSTRUCTIONS']
    subs=['Turn dimensions into an exact mass equation.','Characters and twists force companions.','Genuine datum → recorded row.','Each row has one assigned contradiction.']
    for i,x in enumerate(xs):
        d.add(Rect(x,bottom,cw,top-bottom,rx=11,ry=11,fillColor=PALE[i],strokeColor=None))
        text(d,headings[i],x+10,top-21,cw-20,10.3,12,'SansBold',ACC[i])
        text(d,subs[i],x+10,top-39,cw-20,9.5,12,color=MUTED)
    inner=cw-16; xx=[x+8 for x in xs]
    # D and R: character coordinates and the two budgets.
    x=xx[0]; card(d,x,543,inner,115,ACC[0],'Assume rank at most 44','D')
    text(d,'Non-pointed, based-simple integral data with all hypotheses of Theorem A.',x+12,617,inner-24,10.1,13)
    formula(d,r'D=\sum_{i=0}^{r-1}d_i^2,\qquad r\leq44',x+12,559,inner-24,15)
    arrow(d,x+inner/2,542,x+inner/2,524)
    card(d,x,296,inner,228,ACC[0],'Reciprocal-square coordinates','R')
    text(d,'Character arithmetic gives integral codegrees. Only the unit has degree one; nonunit degrees have gcd one.',x+12,482,inner-24,10.1,13)
    formula(d,r'D=qM^2,\quad b_i=M/d_i\in\mathbb{N}',x+12,404,inner-24,15)
    text(d,'Here q is square-free and',x+12,387,inner-24,10.1,13)
    formula(d,r'M=\operatorname{lcm}(b_1,\ldots,b_{r-1}).',x+12,364,inner-24,14)
    d.add(Rect(x+11,303,inner-22,48,rx=5,ry=5,fillColor=PALE[0],strokeColor=None))
    formula(d,r'q=\frac{1}{M^2}+\sum_{i=1}^{r-1}\frac{1}{b_i^2}',x+18,307,inner-36,16)
    card(d,x,143,inner,130,ACC[0],'Two competing budgets')
    formula(d,r'r\leq44,\qquad qB^2\leq r-2',x+12,215,inner-24,15)
    text(d,'B is the least nonunit denominator. Large degrees supply mass quickly; their forced companions consume the available rank.',x+12,197,inner-24,10.1,13)
    # S: one structural input with three mechanisms, no false stage sequence.
    x=xx[1]; card(d,x,228,inner,430,ACC[1],'Characters, blocks and phases','S')
    y=615
    for h,body in [
        ('Conductors and local blocks','Global row stabilizers and Fourier projection bound conductors. A common residue field supports local orders and block projectors.'),
        ('Primary phases and companions','Exact fibers count phases for arbitrary q. At q = 1, finite group descent and disjoint activity sets justify packet reservations.'),
        ('One row-trace argument','Integral traces unify rows and block averages. Component moments precede the packet bound.')]:
        y=text(d,h,x+12,y,inner-24,10.5,14,'SansBold',ACC[1])-3
        y=text(d,body,x+12,y,inner-24,10.1,13)-15
    d.add(Rect(x+11,249,inner-22,87,rx=6,ry=6,fillColor=PALE[1],strokeColor=None))
    text(d,'One primitive-support principle',x+20,318,inner-40,10.1,13,'SansBold')
    text(d,'Algebraic-integer coefficients:',x+20,302,inner-40,9.4,12,color=MUTED)
    formula(d,r'\sum_{d\in A}d a_d=-1\quad\Longrightarrow\quad\gcd A=1',x+20,271,inner-40,14)
    text(d,'A may include unused degrees.',x+20,255,inner-40,9.1,12,color=MUTED)
    arrow(d,x+inner/2,227,x+inner/2,208)
    card(d,x,143,inner,65,ACC[1],'Odd dimension at rank ≤ 44')
    text(d,'Required packets exceed the rank or mass budget below rank 45.',x+12,170,inner-24,9.8,12)
    # N follows the actual datum under finite preprocessing. Stage C is
    # collection and establishes H, not the stronger arithmetic assertion C.
    x=xx[2]; card(d,x,392,inner,266,ACC[2],'The actual path is retained','N')
    text(d,'Residual mass bounds the next denominator. A completed list has M = L and E = 1.',x+12,614,inner-24,10.1,13)
    formula(d,r'E(M/L)^2=1+\sum_{\mathrm{remaining}\ b}(M/b)^2',x+12,553,inner-24,13.3)
    text(d,'Necessary prefix tests retain the actual next denominator. Source induction follows it through the worker and exact continuation.',x+12,532,inner-24,10.1,13)
    text(d,'Grouped tasks, full fixed prefixes and cache lookups preserve the actual path.',x+12,477,inner-24,10.1,13)
    text(d,'Source implications are reviewed.',x+12,432,inner-24,10.1,13)
    badge(d,'USES PREPROCESSING P44 AND P<44',x+12,405,inner-24,size=8.1)
    # Break the necessity-to-coverage connector where the independent
    # structural-to-exclusion edge crosses it; no dependency junction.
    d.add(Line(x+inner/2,391,x+inner/2,385,strokeColor=MUTED,strokeWidth=.85))
    arrow(d,x+inner/2,377,x+inner/2,370)
    card(d,x,143,inner,227,ACC[2],'Collection establishes H','C')
    text(d,'Successful planning and completed tasks retain every emitted row. Exact import preserves its full degree multiset, giving coverage H.',x+12,326,inner-24,10.1,13)
    text(d,f"{SPEC['archive']['square']:,} square + {SPEC['archive']['nonsquare']:,} nonsquare",x+12,250,inner-24,9.9,13)
    d.add(String(x+inner/2,215,f"{SPEC['archive']['total']:,}",textAnchor='middle',fontName='SansBold',fontSize=27,fillColor=ACC[2]))
    text(d,'archived occurrences',x+12,194,inner-24,10,13,'Sans',MUTED)
    badge(d,'ACTUAL-DATA COVERAGE H',x+12,156,inner-24,size=8.3)
    # E: five parallel alternatives, exactly the same record as overview.
    x=xx[3]; card(d,x,263,inner,395,ACC[3],'Five impossible alternatives','E')
    text(d,'One assigned witness per occurrence.',x+12,615,inner-24,9.8,12.5)
    # E2 and E3 share an arithmetic conclusion, but have different
    # support hypotheses. The grouping retains every certificate family.
    d.add(Rect(x+8,428,inner-16,110,rx=6,ry=6,fillColor=PALE[1],strokeColor=None))
    text(d,'PRIMITIVE SUPPORT',x+14,526,inner-28,8.0,10,'SansBold',ACC[1])
    text(d,'Different hypotheses; one gcd-one conclusion.',x+14,514,inner-28,7.8,10,color=MUTED)
    ys={'E1':574,'E2':494,'E3':454,'E4':407,'E5':351}
    short={
        'mass':'A required prime packet exceeds the mass bound.',
        'principal':'Permitted block degrees have gcd > 1.',
        'primeSquare':'Allowed prime-free degrees have gcd > 1.',
        'isolatedTriple':'The degree class cannot split into triples.',
        'trace':'226 + 18 cases; impossible mod 81 or mod 9.'
    }
    for o in SPEC['obstructions']:
        y=ys[o['id']]
        d.add(String(x+12,y,o['id'],fontName='SansBold',fontSize=8.4,fillColor=ACC[3]))
        title_lines=wrap(o['label'],inner-88,'SansBold',9.6)
        for j,line in enumerate(title_lines):
            d.add(String(x+33,y-j*12,line,fontName='SansBold',fontSize=9.6,fillColor=INK))
        d.add(String(x+inner-12,y,f"{o['count']:,}",textAnchor='end',fontName='SansBold',fontSize=12,fillColor=ACC[3]))
        by=y-len(title_lines)*12-2
        text(d,short[o['key']],x+33,by,inner-45,9.1,11.5,color=MUTED)
    for line_y in [545,470,423,370]:
        d.add(Line(x+12,line_y,x+inner-12,line_y,strokeColor=RULE,strokeWidth=.5))
    badge(d,'NO PREPROCESSING OR COVERAGE INPUT',x+12,275,inner-24,fill=GREENPALE,color=GREEN,size=7.8)
    arrow(d,x+inner/2,262,x+inner/2,240)
    card(d,x,143,inner,97,ACC[3],'No counterexample remains','Q')
    text(d,'Coverage supplies a represented occurrence; exclusion rules it out.',x+12,198,inner-24,9.9,12)
    formula(d,r'r\geq45',x+12,151,inner-24,26,ACC[3])
    # Exact proof dependencies, matching proof.json. Crossing
    # connectors have a visible gap, so they do not become false junctions.
    # D -> S: the original algebraic datum supplies the structural identities.
    arrow(d,xx[0]+inner,600,xx[1],600)
    # R -> N: the coordinates supply the recurrence. Route above S.
    rx=xx[0]+inner+20
    d.add(Line(xx[0]+inner,493,rx,493,strokeColor=ACC[0],strokeWidth=.85))
    d.add(Line(rx,493,rx,597,strokeColor=ACC[0],strokeWidth=.85))
    d.add(Line(rx,603,rx,667,strokeColor=ACC[0],strokeWidth=.85))
    d.add(Line(rx,667,xx[2]+inner/2,667,strokeColor=ACC[0],strokeWidth=.85))
    arrow(d,xx[2]+inner/2,667,xx[2]+inner/2,658,color=ACC[0])
    # S -> N and S -> E are independent uses of the same structural theory.
    arrow(d,xx[1]+inner,449,xx[2],449,color=ACC[1])
    arrow(d,xx[1]+inner,381,xx[3],381,color=ACC[1])
    # C -> Q combines actual-data coverage H with independent exclusion.
    arrow(d,xx[2]+inner,190,xx[3],190,color=ACC[2])
    # Formal boundary in the same notation as the overview.
    d.add(Line(26,96,W-26,96,strokeColor=RULE,strokeWidth=.7))
    text(d,'LEAN SCOPE',26,77,100,8.7,12,'SansBold',MUTED)
    text(d,'Lean proves H ⇒ r ≥ 45. Preprocessing, source correspondence and completed planning/execution establish H externally. The stronger P44 ∧ P<44 ∧ C route is retained; C is not asserted.',135,77,W-161,9.3,12)
    text(d,'APPLICATION',26,56,100,8.7,12,'SansBold',MUTED)
    formula(d,r'S_{ij}=S^{\mathrm{mon}}_{i^*,j},\quad U_{i,i^*}',135,49,265,12)
    text(d,'give the categorical application; this interface remains outside Lean.',410,56,W-436,9.3,12)
    text(d,'READING KEY',26,35,100,8.7,12,'SansBold',MUTED)
    text(d,'Stage C means collection. The overview links both manuscripts; counts are archived occurrences. Full hypotheses and proofs are in the manuscripts.',135,35,W-161,9.1,12)
    c=canvas.Canvas(str(OUTPUT_DIR/'diagram.pdf'),pagesize=(W,H))
    c.setTitle('Rank at least 45: the proof in one picture')
    c.setAuthor('; '.join(SPEC['authors']))
    c.setSubject(PROOF_STRUCTURE_SUBJECT)
    renderPDF.draw(d,c,0,0); c.showPage(); c.save()

ST={
    'title':ParagraphStyle('title',fontName='SansBold',fontSize=23,leading=28,textColor=INK,spaceAfter=6),
    'sub':ParagraphStyle('sub',fontName='Sans',fontSize=10.2,leading=14,textColor=MUTED,spaceAfter=15),
    'body':ParagraphStyle('body',fontName='Sans',fontSize=11,leading=15.1,textColor=INK,spaceAfter=7),
    'small':ParagraphStyle('small',fontName='Sans',fontSize=8.7,leading=12.3,textColor=MUTED,spaceAfter=6),
    'heading':ParagraphStyle('heading',fontName='SansBold',fontSize=12.4,leading=16,textColor=ACC[2],spaceBefore=9,spaceAfter=6),
    'cell':ParagraphStyle('cell',fontName='Sans',fontSize=9.7,leading=13.2,textColor=INK),
    'cellsmall':ParagraphStyle('cellsmall',fontName='Sans',fontSize=9.7,leading=13.2,textColor=INK),
    'callout':ParagraphStyle('callout',fontName='SansBold',fontSize=10.2,leading=14.5,textColor=INK),
}
def P(s,style='body'): return Paragraph(s,ST[style])
def H(s): return P(s,'heading')
def callout(s):
    t=Table([[P(s,'callout')]],colWidths=[483])
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,-1),PALE[2]),('BOX',(0,0),(-1,-1),.5,RULE),('LEFTPADDING',(0,0),(-1,-1),12),('RIGHTPADDING',(0,0),(-1,-1),12),('TOPPADDING',(0,0),(-1,-1),10),('BOTTOMPADDING',(0,0),(-1,-1),10)]))
    return t

def reading_map():
    stages=['D–R','S','N–C','E','Q']
    rows=[[P('<b>Read in</b>','cellsmall')]+[P('<b>'+x+'</b>','cellsmall') for x in stages]]
    for edition,label in [('compact','Compact'),('expanded','Expanded')]:
        refs=SPEC['manuscripts'][edition]['reading_sections']
        rows.append([P(label,'cellsmall')]+[P(('§§' if '–' in refs[x] else '§')+refs[x],'cellsmall') for x in stages])
    table=Table(rows,colWidths=[100,75,75,85,76,76],hAlign='LEFT')
    table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),PALE[2]),('LINEBELOW',(0,0),(-1,0),.5,RULE),('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),('TOPPADDING',(0,0),(-1,-1),3),('BOTTOMPADDING',(0,0),(-1,-1),3)]))
    return table

def footer(c,doc):
    W,H=A4;c.setStrokeColor(RULE);c.setLineWidth(.5);c.line(54,42,W-54,42)
    c.setFont('Sans',8.2);c.setFillColor(MUTED);c.drawString(54,28,'Proof overview | Shared stages D–Q');c.drawRightString(W-54,28,f'{doc.page}/2')
    if doc.page>1: c.setFont('SansBold',8.7);c.drawString(54,H-34,'WHY THE RANK IS AT LEAST 45')

def make_overview():
    story=[P('Why the rank is at least 45','title'),P('A shared guide to both manuscripts, the Lean interface and the proof diagram','sub'),
    P('Large degrees supply mass; companions consume rank. Preprocessing and coverage place each hypothetical datum in an archive with five direct obstructions.'),
    H('D. Start with a hypothetical datum'),
    P('Take a nonpointed, based-simple commutative integral fusion datum with the symmetric character and rotation hypotheses of Theorem A. Its degrees satisfy'),
    mathdrawing(r'd_0=1,\qquad D=\sum_{i=0}^{r-1}d_i^2,\qquad r\leq44',16),Spacer(1,8),
    P('Only the unit has degree one. Nonunit degrees have gcd one and each has at least two prime divisors. The formal codegrees D/d<sub>i</sub><super>2</super> are integers.'),
    H('R. Change to reciprocal-square coordinates'),
    P('Write D = qM<super>2</super> with q square-free. The integers b<sub>i</sub> = M/d<sub>i</sub> satisfy an exact mass identity, and their least common multiple recovers the scale:'),
    mathdrawing(r'q=\frac{1}{M^2}+\sum_{i=1}^{r-1}\frac{1}{b_i^2},\qquad M=\operatorname{lcm}(b_1,\ldots,b_{r-1}).',16),Spacer(1,8),
    P('Large degrees are small denominators. The least nonunit denominator B satisfies qB<super>2</super>&nbsp;≤&nbsp;r&nbsp;−&nbsp;2, limiting the starting cases without a dimension cutoff.'),
    H('S. One structure, two uses'),
    P(CORRECTIONS['global_stabilizer']['overview_text']+' '+RETAINED['normalization_residue']['overview_text']+' <b>Block invariance and unitarity</b> give integral effective traces. '+RETAINED['nonsquare_phase_count']['overview_text']+' '+CORRECTIONS['finite_kernel']['overview_text']+' '+CORRECTIONS['mixed_reservations']['overview_text']+' '+RETAINED['valuation_one_dependency']['overview_text']),
    P('The odd-dimensional branch closes through rank 44. In even square dimension, M has four prime divisors and B is 4, 5 or 6; nonsquare dimension has separate starting cases.'),
    H('N. Every genuine datum survives the fixed search'),
    P('At each prefix, its lcm L and remaining mass E/L<super>2</super> determine a finite interval for the next denominator and preserve'),
    mathdrawing(r'E(M/L)^2=1+\sum_{\mathrm{remaining}\ b}(M/b)^2.',15),Spacer(1,7),
    P('At a complete list, M = L and E&nbsp;=&nbsp;1. Finite preprocessing supplies the starting tables and exceptional checks. The source argument follows the actual next denominator through grouping, fixed workers, caches and unbounded continuation.'),
    PageBreak(),
    H('C. Emission and collection give actual-data coverage H'),
    P('Recorded complete square planning and worker execution retain every emitted row, including rejected rows. Fresh checks regenerate nonsquare keys and verify the full-multiset import: <b>18,199 occurrences, 7,314 square and 10,885 nonsquare</b>. Together with N, this establishes H.'),
    H('E. Five direct alternatives exclude the whole archive'),
    P('<b>Primitive support (E2–E3).</b> A degree relation ∑<sub>d∈A</sub> d a<sub>d</sub> = −1 with algebraic-integer coefficients forces gcd A = 1. Unused permitted degrees may be included.'),
    ]
    descriptions={
      'mass':'E<sub>p</sub> sums squared degrees of labels with p-divisible codegree. A selected degree x violates<br/>2pxE<sub>p</sub> ≥ (p − 1)D.',
      'principal':'The principal-block relation is supported on a permitted set whose gcd is greater than one.',
      'primeSquare':'Equal-block traces restrict the relation to p-free degrees, whose permitted set has gcd greater than one.',
      'isolatedTriple':'Equal ternary blocks partition the selected degree class, whose multiplicity is not divisible by three.',
      'trace':'Each of two four-column shapes would give an impossible principal trace congruence modulo 81 or 9 (226 and 18 occurrences).'
    }
    rows=[[P('<b>Obstruction</b>','cell'),P('<b>Count</b>','cell'),P('<b>Why the witness is impossible</b>','cell')]]
    for o in SPEC['obstructions']:
        rows.append([P(f"<b>{o['id']}. {o['label']}</b>",'cell'),P(f"{o['count']:,}",'cell'),P(descriptions[o['key']],'cellsmall')])
    rows.append([P('<b>Total</b>','cell'),P('<b>18,199</b>','cell'),P('One checked obstruction for every archived occurrence.','cellsmall')])
    t=Table(rows,colWidths=[132,67,288],hAlign='LEFT')
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),PALE[2]),('LINEBELOW',(0,0),(-1,0),.8,ACC[2]),('LINEBELOW',(0,1),(-1,-2),.4,RULE),('LINEABOVE',(0,-1),(-1,-1),.8,ACC[2]),('VALIGN',(0,0),(-1,-1),'TOP'),('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),('TOPPADDING',(0,0),(-1,-1),8),('BOTTOMPADDING',(0,0),(-1,-1),8)]))
    story.extend([t,Spacer(1,6),
    H('Q. Combine coverage with exclusion'),
    P('The source path and completed collection give H; archive exclusion gives the contradiction. The existing direct Lean endpoint has precisely this form:'),
    mathdrawing(r'\mathsf{H}\quad\Longrightarrow\quad r\geq45.',17),Spacer(1,10),
    P('<b>Exact formal boundary.</b> H is SpecializedCoverage, established conventionally using preprocessing, source correspondence and recorded execution. The stronger P<sub>44</sub> ∧ P<sub>&lt;44</sub> ∧ C route is retained; C is not asserted. '+CORRECTIONS['categorical_s_convention']['overview_text']),
    P('<b>Proof correspondence.</b> Source review: checks/coverage.md. Accounting and import: checks/coverage.py. The direct endpoint and Lean sources are unchanged; no fresh kernel build or full census run is claimed.','small'),
    reading_map()])
    doc=SimpleDocTemplate(str(OUTPUT_DIR/'overview.pdf'),pagesize=A4,rightMargin=54,leftMargin=54,topMargin=52,bottomMargin=56,title='Why the rank is at least 45',author='Sebastian Burciu; Jingcheng Dong; Sébastien Palcoux',subject=PROOF_STRUCTURE_SUBJECT)
    doc.build(story,onFirstPage=footer,onLaterPages=footer)
    assert doc.page==2, f"Overview pagination changed to {doc.page} pages; review before delivery."

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT,help='Directory receiving overview.pdf and diagram.pdf')
    args=parser.parse_args()
    OUTPUT_DIR=args.output_dir.resolve()
    OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
    make_picture();make_overview()
    print('Built overview.pdf (two A4 pages) and diagram.pdf (one A3 landscape page).')
