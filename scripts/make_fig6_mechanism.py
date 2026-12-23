#!/usr/bin/env python3
"""Figure 6 / graphical abstract: mechanism schematic (hand-written SVG generator).

Left: one training cycle (CS+: shock -> DAN -| APL via D2R; CS-: APL inhibits the
output of the KCs AB recruits). Right: KC->MBON strength (line width + grey level)
after 1 and 5 cycles, and the resulting relative avoidance (gauges) of A/B vs AB.
KC identities: A-only, A&AB, B&AB, B-only, AB-only, silent. Strengths are
illustrative, not model output.

Fly drawing: flyplotlib's bundled fly.svg (inlined so the output stays one editable SVG).

Usage:  python scripts/make_fig6_mechanism.py
Writes figures/svg/fig6_mechanism.svg and figures/pdf/fig6_mechanism.pdf (needs rsvg-convert).
"""
import re, subprocess, glob
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
try:
    import flyplotlib.core as _fpl
    FLY_SVG = Path(_fpl.get_data_dir()) / "fly.svg"
except ImportError:  # fall back to the uv cache copy
    FLY_SVG = Path(sorted(glob.glob(str(Path.home() / ".cache/uv/archive-v0/*/flyplotlib/data/fly.svg")))[-1])
FLY=FLY_SVG.read_text()
FLY=re.sub(r'^.*?<svg[^>]*>','',FLY,flags=re.S).replace('</svg>','')
FLY=re.sub(r'\sid="[^"]*"','',FLY); FLY=re.sub(r'\sdata-name="[^"]*"','',FLY)
W,H=2000,960
CA,CB,CU,COFF='#9fb6e0','#f3cf6e','#ef9c92','#ececec'
APLC='#3a7d44'; DANC='#c0392b'; INK='#222'; GREY='#777'
o=[]
def t(x,y,s,size=24,anchor='middle',w='normal',fill=INK,it=False):
    st=' font-style="italic"' if it else ''
    o.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" font-weight="{w}" fill="{fill}" font-family="Arial"{st}>{s}</text>')
def line(x1,y1,x2,y2,c=INK,w=3,dash=None,cap='round'):
    d=f' stroke-dasharray="{dash}"' if dash else ''
    o.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}" stroke-linecap="{cap}"{d}/>')
def circ(x,y,r,fill,stroke=INK,sw=2):
    o.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def bolt(x,y,s=1):
    pts=[(0,0),(22,0),(10,26),(26,26),(-4,66),(6,36),(-10,36)]
    o.append('<polygon points="'+' '.join(f'{x+a*s},{y+b*s}' for a,b in pts)+f'" fill="#ffe14d" stroke="{INK}" stroke-width="2"/>')
CLIP=[0]
def cloud(x,y,label,fill,r=24,fs=26,fill2=None):
    pos=[(-r,6),(-r*0.4,-r*0.5),(r*0.4,-r*0.5),(r,6),(0,r*0.45)]
    for dx,dy in pos: circ(x+dx,y+dy,r*0.75,fill,INK,2)
    for dx,dy in pos: o.append(f'<circle cx="{x+dx}" cy="{y+dy}" r="{r*0.75-2}" fill="{fill}"/>')
    if fill2:
        CLIP[0]+=1; cid=f'half{CLIP[0]}'
        o.append(f'<clipPath id="{cid}"><rect x="{x}" y="{y-3*r}" width="{3*r}" height="{6*r}"/></clipPath><g clip-path="url(#{cid})">')
        for dx,dy in pos: circ(x+dx,y+dy,r*0.75,fill2,INK,2)
        for dx,dy in pos: o.append(f'<circle cx="{x+dx}" cy="{y+dy}" r="{r*0.75-2}" fill="{fill2}"/>')
        o.append('</g>')
    t(x,y+fs*0.38,label,fs,w='bold')
def uparrow(x,ybase,h,c='#d9342b',wd=36):
    hw=wd/2; hh=min(26,h*0.5)
    p=f'{x-hw*0.5},{ybase} {x-hw*0.5},{ybase-h+hh} {x-hw},{ybase-h+hh} {x},{ybase-h} {x+hw},{ybase-h+hh} {x+hw*0.5},{ybase-h+hh} {x+hw*0.5},{ybase}'
    o.append(f'<polygon points="{p}" fill="{c}" stroke="{INK}" stroke-width="2"/>')
def gauge(x,ybase,frac,h=150,w=38):
    o.append(f'<rect x="{x-w/2}" y="{ybase-h}" width="{w}" height="{h}" rx="8" fill="#fff" stroke="{INK}" stroke-width="2.5"/>')
    o.append(f'<clipPath id="g{x}{ybase}"><rect x="{x-w/2}" y="{ybase-h}" width="{w}" height="{h}" rx="8"/></clipPath>')
    o.append(f'<rect x="{x-w/2}" y="{ybase-h*frac}" width="{w}" height="{h*frac}" fill="#d9342b" clip-path="url(#g{x}{ybase})"/>')
    o.append(f'<rect x="{x-w/2}" y="{ybase-h}" width="{w}" height="{h}" rx="8" fill="none" stroke="{INK}" stroke-width="2.5"/>')
def fly(cx,cy,size,rot):
    s=size/8.5
    o.append(f'<g transform="translate({cx},{cy}) rotate({rot}) scale({s}) translate(-4.25,-4.33)">{FLY}</g>')
ID=['A','A','AA','AA','BB','BB','B','B','U','U','0','0']
def kc(x,y,r,i,active=True):
    k=ID[i]
    if not active or k=='0': circ(x,y,r,COFF,'#aaa',1.5); return
    if k in('A','B','U'): circ(x,y,r,{'A':CA,'B':CB,'U':CU}[k],INK,2.2); return
    c=CA if k=='AA' else CB
    o.append(f'<path d="M{x},{y-r} A{r},{r} 0 0,0 {x},{y+r} Z" fill="{c}"/><path d="M{x},{y-r} A{r},{r} 0 0,1 {x},{y+r} Z" fill="{CU}"/>')
    circ(x,y,r,'none',INK,2.2)
actA={0,1,2,3}; actB={4,5,6,7}; actAB={2,3,4,5,8,9}

def circuit(x0,y0,shown,apl=None,weights=None,step=36):
    """KC row at y0, APL bar at y0+80 (apl: 'on'/'off'/None), MBON bar at y0+160. weights: per-KC synapse width."""
    xs=[x0+i*step for i in range(12)]; ykc=y0; yapl=y0+80; ymb=y0+160
    for i,x in enumerate(xs):
        on=(i in shown) if shown is not None else ID[i]!='0'
        if weights is not None:
            w=weights[ID[i]]; g=int(200*(1-w)); col=f'#{g:02x}{g:02x}{g:02x}'
            line(x,ykc+13,x,ymb,col,1.5+10*w,cap='butt')
        else:
            line(x,ykc+13,x,ymb+12,INK if on else '#bbb',3.5 if on else 1.5)
    for i,x in enumerate(xs): kc(x,ykc,13,i,(i in shown) if shown is not None else True)
    t(xs[0]-24,ykc+8,'KCs',20,anchor='end')
    # MBON bar
    line(xs[0]-14,ymb,xs[-1]+40,ymb,INK,5)
    o.append(f'<polygon points="{xs[-1]+40},{ymb-10} {xs[-1]+58},{ymb} {xs[-1]+40},{ymb+10}" fill="{INK}"/>')
    t(xs[-1]+64,ymb+8,'MBON',20,anchor='start',w='bold')
    if apl:
        on=apl=='on'; ac=APLC if on else '#9c9c9c'
        o.append(f'<rect x="{xs[0]-16}" y="{yapl-8}" width="{xs[-1]-xs[0]+32}" height="16" rx="8" fill="{ac}" opacity="{1 if on else .45}"/>')
        t(xs[0]-24,yapl+8,'APL',20,anchor='end',w='bold',fill=ac)
        if on:
            for i,x in enumerate(xs):
                if i in shown: line(x+10,yapl-8,x+10,yapl-24,APLC,3); line(x+4,yapl-24,x+16,yapl-24,APLC,5)
    return xs,ykc,yapl,ymb

o.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
o.append(f'<defs><marker id="ahr" markerWidth="8" markerHeight="8" refX="5" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="{DANC}"/></marker>'
         f'<marker id="ahb" markerWidth="6" markerHeight="6" refX="4" refY="3" orient="auto"><path d="M0,0 L6,3 L0,6 z" fill="#6f93c9"/></marker></defs><rect width="{W}" height="{H}" fill="white"/>')

# ---------- left: one training cycle
o.append(f'<rect x="20" y="20" width="720" height="920" rx="24" fill="#f7f7f7" stroke="#ddd" stroke-width="2"/>')
t(380,62,'Ambiguous task (Negative Patterning)',28,w='bold')
t(380,94,'one training cycle',24,fill=GREY)
# CS+
X0=150
t(380,132,'CS+',26,w='bold')
xs,ykc,yapl,ymb=circuit(X0,250,actA|actB,'off')
cloud(xs[1]+18,190,'A',CA); bolt(xs[1]+50,148,0.55)
cloud(xs[5]+18,190,'B',CB); bolt(xs[5]+50,148,0.55)
t(xs[3]+18,198,'or',18,fill=GREY)
dx,dy=xs[-1]+110,290
circ(dx,dy,24,'#fbe3e0',DANC,3); t(dx,dy+6,'DAN',16,w='bold',fill=DANC); bolt(dx+26,dy-60,0.55)
line(dx-24,dy+4,xs[-1]+26,yapl-2,DANC,4); line(xs[-1]+22,yapl-16,xs[-1]+30,yapl+12,DANC,6)
o.append(f'<rect x="{xs[-1]-34}" y="{yapl+14}" width="50" height="24" fill="#f7f7f7"/>'); t(xs[-1]-9,yapl+33,'D2R',17,w='bold',fill=DANC)
# CS-
Y=500
t(380,Y+60,'CS−',26,w='bold')
xs,ykc,yapl,ymb=circuit(X0,Y+200,actAB,'on')
cloud(xs[5]+18,Y+140,'AB',CU,26)
# legend
lx,ly=230,905
t(200,ly+7,'KCs recruited by:',18,anchor='end',fill=GREY)
for j,(lab,k) in enumerate([('A',0),('A &amp; AB',2),('B &amp; AB',4),('B',6),('AB',8)]):
    x=lx+j*102; kc(x,ly,11,k); t(x+18,ly+7,lab,18,anchor='start')


# ---------- repeat arrow
o.append('<polygon points="760,440 830,440 830,410 880,470 830,530 830,500 760,500" fill="#d5d5d5"/>')
def cyc(x,y,n):
    o.append(f'<path d="M{x-20},{y+8} A22,22 0 1,1 {x-6},{y+22}" fill="none" stroke="#6f93c9" stroke-width="6"/>')
    o.append(f'<polygon points="{x-32},{y+2} {x-8},{y+2} {x-20},{y+20}" fill="#6f93c9"/>')
    t(x+2,y+8,f'{n}×',18,w='bold')
# ---------- right: after 1 and 5 cycles
rows=[(60,'After 1 cycle',{'A':0.5,'B':0.5,'AA':0.45,'BB':0.45,'U':0.25,'0':0.0},(0.9,0.85),'generalization','#b33',-90),
      (500,'After 5 cycles',{'A':1.0,'B':1.0,'AA':0.5,'BB':0.5,'U':0.03,'0':0.0},(0.9,0.25),'discrimination','#2a8a50',0)]
for Y,lab,wts,(hA,hAB),verdict,vc,rot in rows:
    t(1180,Y+42,lab,28,w='bold'); cyc(1040,Y+34,1 if '1' in lab else 5)
    xs,ykc,yapl,ymb=circuit(960,Y+150,None,None,wts,step=34)
    # fly choice
    fx,fy=1700,Y+230
    cloud(fx-150,fy+20,'A/B',CA,30,22,fill2=CB); cloud(fx+150,fy+20,'AB',CU,30,24)
    gauge(fx-150,fy-38,hA,h=125); gauge(fx+150,fy-38,hAB,h=125)
    fly(fx,fy+30,120,rot)
    if rot==-90: t(fx,fy-60,'?',44,w='bold')
    t(fx,fy+150,verdict,34,w='bold',fill=vc)
    if Y==60: t(fx,Y+42,'Memory test',28,w='bold'); t(fx,Y+72,'relative avoidance',22)
# repetition arrow: generalization -> discrimination
RC='#6f93c9'
o.append(f'<path d="M1845,{60+230+138} H1945 V{500+230+138} H1862" fill="none" stroke="{RC}" stroke-width="6" stroke-linejoin="round"/>')
o.append(f'<polygon points="1842,{500+230+138} 1866,{500+230+126} 1866,{500+230+150}" fill="{RC}"/>')
o.append(f'<text x="1972" y="{(60+500)/2+230+138}" font-size="26" text-anchor="middle" font-weight="bold" fill="{RC}" font-family="Arial" transform="rotate(90 1972 {(60+500)/2+230+138})">repetition</text>')
o.append('</svg>')
svg = ROOT / "figures/svg/fig6_mechanism.svg"; pdf = ROOT / "figures/pdf/fig6_mechanism.pdf"
svg.write_text("\n".join(o))
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf), str(svg)], check=True)
print(svg); print(pdf)
