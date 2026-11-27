"""Build the article and supplement figures. Run with Python, NumPy, Matplotlib and Pillow."""
import csv
from collections import defaultdict
from pathlib import Path
from datetime import datetime
import argparse
import itertools
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, FancyBboxPatch
import numpy as np
from plate import style, PARENT, IODO, FLUORO, CHLORO
from structures import ROOT, COL, xyz, draw, ion, camera, unit, tilt, fold_frame, whole_crystal

OUT=ROOT/'figures'
def rows(path):
    with (ROOT/path).open() as f:
        return list(csv.DictReader(f))
def getdata(name):
    return rows(f'data/{name}.csv')
def numeric(r,key):
    return np.array([float(v[key]) for v in r])
salts={r['salt_id']:r for r in getdata('salts')}
t1=getdata('t1_vs_sigma')
def series(salt,sampling='dense'):
    return sorted((r for r in t1 if r['salt_id']==salt and r['sampling']==sampling),
                  key=lambda r:float(r['sigma_cm1']))
def result(salt,sigma,key='T1_over_seed',sampling='dense'):
    return float(next(r[key] for r in series(salt,sampling) if float(r['sigma_cm1'])==sigma))
sigma=numeric(series('SEED'),'sigma_cm1')
INK='#253540'; MUT='#51636e'; GRID='#dce2e4'; TEAL='#117e82'; BLUE='#326897'
ACC={'SEED':PARENT,'R5_pI':IODO,'R3_F':FLUORO,'R4_pCl':CHLORO}
MARK={'SEED':'o','R5_pI':'D','R3_F':'^','R4_pCl':'s'}
NAMES=dict(zip(salts,['Parent','dmid (1)','dmid (2)','C₃S₅ (1)','C₃S₅ (2)','C₅H₆S₄',
    'MoO host','NEt₄','AsPh₄','para-F','para-CN','meta-F','para-Cl','para-Br','para-I','meta-Br','para-ethynyl']))
style()
def fig(h):
    return plt.figure(figsize=(180/25.4,h/25.4))
def textat(f,x,y,s,**kw):
    f.text(x,y,s,**kw)
def head(f,x,y,letter,title):
    textat(f,x,y,letter,fontsize=8,fontweight='bold',va='baseline')
    textat(f,x+.033,y,title,fontsize=7,fontweight='bold',va='baseline')
def save(f,name):
    for ext in ['pdf','png']:
        f.savefig(OUT/f'{name}.{ext}',dpi=600,metadata={'Creator':'Matplotlib'} if ext=='pdf' else {})
    plt.close(f)
def grid(ax):
    ax.set_axisbelow(True); ax.grid(False)
def legend_keys(ids):
    return [Line2D([],[],c=ACC[i],marker=MARK[i],lw=1.15,ms=3.6,label=NAMES[i]) for i in ids]
def element_key(f,x,y,elems):
    for j,e in enumerate(elems):
        ax=f.add_axes([x+j*.056,y,.018,.024])
        ax.scatter([0],[0],s=24,c=COL[e],edgecolors='#58636b',linewidths=.35)
        ax.axis('off')
        textat(f,x+j*.056+.019,y+.012,e,va='center',fontsize=6.5)

if __name__=='__main__':
    import runpy
    import supplement
    import si_methods
    def generate(filename):
        runpy.run_path(str(Path(__file__).parent / filename),run_name="__figure__")
    tasks={"rounds":lambda:generate("round_path.py"),"decisions":lambda:generate("decisions.py"),"system":lambda:generate("campaign_system.py"),
           "seed":lambda:generate("seed.py"),
           "contacts":lambda:generate("contacts.py"),"iodine":lambda:generate("iodine.py"),
           "candidates":lambda:generate("lifetimes.py"),"pairs":lambda:generate("pairs.py"),
           "sampling":si_methods.sampling,"communication":si_methods.communication,"network":si_methods.workflow,
           "series":supplement.chemical_series,"screen":supplement.screen,"models":supplement.matrix}
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figures",nargs="*",choices=None,help=", ".join(tasks))
    for name in parser.parse_args().figures or tasks:
        tasks[name]()
