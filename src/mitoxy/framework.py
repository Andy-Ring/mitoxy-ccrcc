"""Three-column Figure 8. Study data drive the plots. Conceptual art is separate."""
import base64
import json
import subprocess
from xml.etree.ElementTree import Element, SubElement, ElementTree
import numpy as np
import pandas as pd

from .data import ROOT, sha256

TITLE = 'Mitoxyperiosis-related transcriptional states in ccRCC'
INK, MUTED, RULE = '#172E43', '#42596C', '#D4E0E7'
BLUE, GREEN, PURPLE = '#14567B', '#196750', '#694685'
ART = 'config/figure8_illustrations.png'
GRADE = 'data/processed/figure_1_clean/panel_b_grade_summary.csv'
PAIRS = 'results/GSE159115/patient_celltype_scores.csv'
OMNIBUS = 'results/round2_revision/tracerx_omnibus.csv'
POINTS = 'results/round2_revision/tracerx_points.csv'
EVOLUTION = 'results/round2_revision/tracerx_matched_models.csv'
CLASS = 'results/TCGA_sensitivities/ClearCode34_score_summary.csv'
WIDTH, HEIGHT = 1500, 1260
# Viewports on the single embedded illustration plate. No specimen images.
ART_BOUNDS = {
    'macrophage': (18, 36, 408, 369),
    'contact': (413, 61, 816, 373),
    'rupture': (836, 132, 1234, 338),
    'kidney': (44, 415, 388, 827),
    'cell_pair': (824, 470, 1230, 732),
    'transport': (22, 883, 408, 1164),
    'clones': (422, 864, 821, 1165),
    'culture': (824, 886, 1233, 1176),
}


def tag(parent, kind, **kw):
    return SubElement(parent, kind, {k.replace('_', '-'):str(v) for k,v in kw.items()})


def rect(g, x, y, w, h, fill, radius=0, **opts):
    return tag(g, 'rect', x=x, y=y, width=w, height=h, fill=fill, rx=radius, **opts)


def line(g, x, y, xx, yy, color=RULE, width=1.6, **opts):
    return tag(g, 'line', x1=x, y1=y, x2=xx, y2=yy, stroke=color, stroke_width=width, **opts)


def label(g, x, y, s, size=22, color=INK, bold=False, anchor='start'):
    node = tag(g, 'text', x=x, y=y, fill=color, font_family='Liberation Sans,Arial,sans-serif',
               font_size=size, font_weight=700 if bold else 400, text_anchor=anchor)
    node.text = s


def lines(g, x, y, phrases, size=22, leading=27, color=INK, bold=False):
    for i, s in enumerate(phrases):
        label(g,x,y+i*leading,s,size,color,bold)


def art(g, key, cx, cy, width, height):
    """Place one illustration in a clipped SVG group using the original art."""
    x1,y1,x2,y2=ART_BOUNDS[key]
    k=min(width/(x2-x1), height/(y2-y1))
    px,py=cx-(x2-x1)*k/2,cy-(y2-y1)*k/2
    z=tag(g,'g',id='art-'+key, transform=f'translate({px} {py}) scale({k})')
    clip=tag(z,'clipPath',id='mask-'+key,clipPathUnits='userSpaceOnUse')
    rect(clip,0,0,x2-x1,y2-y1,'white')
    view=tag(z,'g',clip_path=f'url(#mask-{key})')
    tag(view,'use',x=-x1,y=-y1,**{'xlink:href':'#plate'})


def start(root,x,key,title,subtitle,c):
    g=tag(root,'g',id='panel-'+key,transform=f'translate({x} 0)')
    rect(g,0,106,480,1060,'white',13,stroke=c,stroke_width=1.7)
    rect(g,0,106,480,84,c,12)
    rect(g,0,158,480,32,c)
    label(g,19,160,key,40,'white',True)
    line(g,61,123,61,173,'white',1.4,opacity=.55)
    label(g,78,141,title,29,'white',True)
    label(g,78,171,subtitle,20.5,'white')
    return g


def arrow(g, x, y, end):
    line(g,x,y,x,end-11,BLUE,4.5)
    tag(g,'path',d=f'M{x-11},{end-15}h22l-11,17Z',fill=BLUE)


def experimental(g):
    art(g,'macrophage',115,307,207,193)
    label(g,228,247,'Combined stress',25,BLUE,True)
    lines(g,228,285,['LPS triggers innate',
                     'immune signaling',
                     'during carbon',
                     'starvation.'])
    arrow(g,115,397,442)
    art(g,'contact',115,546,207,189)
    lines(g,228,461,['Mitochondrial','contact'],25,29,BLUE,True)
    lines(g,228,526,['mTORC2 regulates',
                     'mitochondrial position.',
                     'Loss of BAX, BAK1',
                     'or BID protects cells.'])
    lines(g,23,674,['Prolonged contact exposes the plasma',
                    'membrane to mitochondrial ROS.'])
    arrow(g,115,726,767)
    art(g,'rupture',115,856,206,155)
    label(g,228,808,'Mitoxyperilysis',25,BLUE,True)
    lines(g,228,844,['Local oxidative injury',
                     'ruptures the plasma',
                     'membrane and causes',
                     'lytic cell death.'])
    rect(g,14,974,452,177,'#EAF4FA',10)
    label(g,30,1011,'Source RNA-seq reanalysis',24,BLUE,True)
    lines(g,30,1046,['Torin attenuated the response to',
                     'combined stress. The study had no',
                     'Torin-only control and could not',
                     'isolate the role of mTORC2.'],21.5,26)


def paired_data(df):
    paired = df.pivot(index='patient',columns='cell_type',values='Equal4')[['Tumor','Macro']].dropna()
    if paired.empty or not np.isfinite(paired.values).all():
        raise ValueError('No valid paired pseudobulk scores')
    return paired


def grade_plot(g, df):
    """Cohort-specific Spearman correlations with the intervals from Figure 2."""
    g=tag(g,'g',id='grade-associations',transform='translate(0 -22)')
    label(g,22,406,'Equal4 and histologic grade',24,GREEN,True)
    label(g,22,436,'Spearman ρ and 95% confidence intervals',20,MUTED)
    if df.empty or not np.isfinite(df[['rho','ci_low','ci_high']].values).all():
        raise ValueError('Invalid grade summary')
    if len(df)!=4:
        raise ValueError('Review the four-cohort layout if the cohort list changes')
    left=min(0,np.floor(df.ci_low.min()*10)/10)
    right=max(.6,np.ceil(df.ci_high.max()*10)/10)
    def pos(v):
        return 162 + 208*(v-left)/(right-left)
    for tick in np.linspace(left,right,4):
        line(g,pos(tick),453,pos(tick),560,RULE,1.4)
        label(g,pos(tick),582,f'{tick:.1f}',17.5,MUTED,False,'middle')
    for i,row in enumerate(df.itertuples(index=False)):
        y=464+28*i
        label(g,22,y+7,row.cohort,19.5)
        line(g,pos(row.ci_low),y,pos(row.ci_high),y,'#459A82',3.5)
        for end in (row.ci_low,row.ci_high):
            line(g,pos(end),y-5,pos(end),y+5,GREEN,2)
        tag(g,'circle',cx=pos(row.rho),cy=y,r=6.6,fill=GREEN,stroke='white',stroke_width=1.5)
        label(g,452,y+7,f'{row.rho:.2f}',20.5,GREEN,True,'end')


def pair_plot(g, pairs):
    """A horizontal link connects each patient's two compartment scores."""
    g=tag(g,'g',id='paired-scores')
    label(g,22,863,'Equal4 by compartment',24,GREEN,True)
    lo=min(-1, np.floor(pairs.values.min()))
    hi=max(1, np.ceil(pairs.values.max()))
    def pos(v):
        return 34+188*(v-lo)/(hi-lo)
    for tick in [lo,0,hi]:
        line(g,pos(tick),914,pos(tick),1025,RULE,1.5)
        label(g,pos(tick),1048,f'{tick:g}'.replace('-','−'),17,MUTED,False,'middle')
    for x,name,c in [(29,'Tumor',BLUE),(111,'Macrophage',GREEN)]:
        tag(g,'circle',cx=x,cy=893,r=5.5,fill=c)
        label(g,x+10,899,name,17.5,c,True)
    for y,row in zip(np.linspace(919,1018,len(pairs)),pairs.sort_values('Tumor').itertuples()):
        line(g,pos(row.Tumor),y,pos(row.Macro),y,'#9CAFB8',2.5)
        for v,c in [(row.Tumor,BLUE),(row.Macro,GREEN)]:
            tag(g,'circle',cx=pos(v),cy=y,r=6.3,fill=c,stroke='white',stroke_width=1.0)
    n=int((pairs.Macro>pairs.Tumor).sum())
    label(g,258,928,f'{n}/{len(pairs)}',45,GREEN,True)
    lines(g,258,961,['patients showed','higher Equal4 in','macrophages than','in tumor cells.'],20.8,25)


def observations(g,grade,pairs,model,subtype,points):
    art(g,'kidney',88,271,140,144)
    label(g,166,225,'Equal4 score',25,GREEN,True)
    lines(g,166,257,['Mean of gene z scores for',
                     'BAK1, BAX, BID and SLC7A11.',
                     'Core3 omits SLC7A11.'],20.5,27)
    line(g,21,350,459,350)
    grade_plot(g,grade)
    med=subtype.set_index('ClearCode34')['median']
    if med['ccB']==med['ccA']:
        comparison='Median Equal4 was equal in ccA and ccB.'
    else:
        relation='higher' if med['ccB']>med['ccA'] else 'lower'
        comparison=f'Median Equal4 was {relation} in ccB than ccA.'
    lines(g,22,593,[comparison,'BAK1 had the strongest independent link',
                    'to grade in adjusted TCGA models.'],20.8,25)
    line(g,21,663,459,663)
    label(g,22,695,'Exploratory tumor evolution',24,GREEN,True)
    if model.beta==0:
        comparison='Adjusted scores were equal between groups.'
    else:
        direction='higher' if model.beta>0 else 'lower'
        comparison=f'Adjusted Equal4 was {direction} in {int(model.punctuated_n)}'
    text = [comparison]
    if model.beta!=0:
        text.append(f'punctuated tumors than in {int(model.other_n)} others.')
    tests=pd.read_csv(ROOT/OMNIBUS).query("scale=='log2p1'")
    if tests.empty or tests.p.isna().any():
        raise ValueError('Missing log-scale omnibus tests')
    if (tests.p>=.05).all():
        text.append('Omnibus tests were nonsignificant.')
    else:
        text.append('At least one omnibus P value was < 0.05.')
    lines(g,22,726,text,21,25)
    cor=points[['Equal4','wgi','ith']].corr(method='spearman').loc['Equal4']
    for x,name in [(22,'WGI'),(221,'ITH')]:
        label(g,x,805,f"{name} ρ = {cor[name.lower()]:.2f}".replace('-','−'),20,GREEN,True)
    line(g,21,826,459,826)
    pair_plot(g, pairs)
    rect(g,14,1080,452,71,'#E9F5EF',10)
    lines(g,29,1109,['No score-by-treatment interaction',
                     'survived correction in either trial.'],21.5,26,GREEN,True)


def hypotheses(g):
    rows=[
        (205,'cell_pair','Cellular compartment',[
            'Does BAK1 reflect tumor',
            'biology while other genes',
            'capture myeloid activity',
            'or redox state?']),
        (428,'transport','Redox buffering',[
            'Does SLC7A11 alter the',
            'threshold for local oxidative',
            'injury without directly',
            'driving cell death?']),
        (651,'clones','Evolution and immune context',[
            'Do nutrient stress, tumor',
            'evolution and macrophage',
            'interactions affect sensitivity',
            'to mitoxyperiosis?'])]
    for y,icon,title,body in rows:
        rect(g,14,y,452,207,'white',10,stroke='#9477AC',stroke_dasharray='7,5',stroke_width=1.7)
        label(g,30,y+37,title,24,PURPLE,True)
        art(g,icon,99,y+124,148,123)
        lines(g,184,y+79,body,21.3,26)
    rect(g,14,875,452,276,'white',10,stroke='#9477AC',stroke_dasharray='7,5',stroke_width=1.7)
    label(g,30,913,'Experimental tests',24,PURPLE,True)
    art(g,'culture',96,985,132,100)
    lines(g,174,946,['Compare Mitoxy-high and',
                     'Mitoxy-low ccRCC models',
                     'under nutrient restriction',
                     'and immune stimulation.'],20.8,25)
    lines(g,30,1060,['Perturb BAK1, BAX, BID, RICTOR and',
                     'SLC7A11. Measure mitochondrial',
                     'redistribution, local ROS, membrane',
                     'injury and lytic cell death.'],20.8,25)


def draw(output):
    root=Element('svg', {'xmlns':'http://www.w3.org/2000/svg','xmlns:xlink':'http://www.w3.org/1999/xlink',
             'viewBox':f'0 0 {WIDTH} {HEIGHT}', 'width':'180mm', 'height':f'{HEIGHT*.12:g}mm',
             'role':'img','aria-labelledby':'title desc'})
    tag(root,'title',id='title').text=TITLE
    tag(root,'desc',id='desc').text=(
        'Mouse macrophage experiments, human tumor associations and hypotheses for future research. '
        'The cellular illustrations are conceptual. Points and intervals represent the four cohort analyses. '
        'Each connecting line represents one patient with matched cell compartments.')
    defs=tag(root,'defs')
    encoded=base64.b64encode((ROOT/ART).read_bytes()).decode('ascii')
    tag(defs,'image',id='plate',width=1254,height=1254,**{'xlink:href':'data:image/png;base64,'+encoded})
    rect(root,0,0,WIDTH,HEIGHT,'white')
    label(root,750,48,TITLE,41,INK,True,'middle')
    label(root,750,83,'Genetic evolution, oxidative stress and immune context',25,MUTED,False,'middle')
    experimental(start(root,14,'A','Source mechanism','Mouse macrophage experiments',BLUE))
    grade=pd.read_csv(ROOT/GRADE)
    pairs=paired_data(pd.read_csv(ROOT/PAIRS))
    model,=pd.read_csv(ROOT/EVOLUTION).query(
        "score=='Equal4' and scale=='log2p1' and adjustment=='Clinical + WGI and ITH'").itertuples()
    subtype=pd.read_csv(ROOT/CLASS)
    points=pd.read_csv(ROOT/POINTS).query("scale=='log2p1'")
    if points.empty or points.patient.duplicated().any():
        raise ValueError("The evolution analysis requires one log-scale record per patient")
    observations(start(root,510,'B','Human ccRCC associations','Observational expression data',GREEN),
                 grade,pairs,model,subtype,points)
    hypotheses(start(root,1006,'C','Testable hypotheses','Require experimental validation',PURPLE))
    label(root,750,1209,'Active mitoxyperiosis has not been demonstrated in human ccRCC.',28,INK,True,'middle')
    label(root,750,1241,'The score overlaps other stress and cell death programs and does not measure active cell death.',21,MUTED,False,'middle')
    ElementTree(root).write(output,encoding='utf-8',xml_declaration=True)


def framework():
    out=ROOT/'figures'
    out.mkdir(exist_ok=True)
    svg=out/'Figure_8.svg'
    draw(svg)
    for ext in ('pdf','png'):
        subprocess.run(['inkscape',str(svg),'--export-dpi=600',
                        '--export-filename='+str(svg.with_suffix('.'+ext))],check=True)
    meta=dict(source='src/mitoxy/framework.py',layout='Adapted from the three-column R2 Figure 8.',
              art='2D conceptual illustrations generated with OpenAI ChatGPT image generation. No specimen imagery.',
              plots='The grade coefficients, intervals, and matched patient lines come from the study CSV files.',
              inputs={p:sha256(ROOT/p)for p in [GRADE,PAIRS,EVOLUTION,CLASS,POINTS,OMNIBUS,ART]})
    (out/'Figure_8.sources.json').write_text(json.dumps(meta,indent=2)+'\n')
