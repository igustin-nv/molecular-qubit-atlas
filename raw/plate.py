"""Paper-size figure layout. Distances are millimetres from the upper-left corner."""
from pathlib import Path
from io import BytesIO
from xml.etree import ElementTree as ET
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.lines import Line2D
from panel_art import INK, MUTED, PINK, scientific_layers

ROOT = Path(__file__).resolve().parents[2]
LIGHT = "#d9dee9"
PARENT, IODO, FLUORO, CHLORO = "#646b73", "#89529b", "#197778", "#34578a"
PLANE_M, PLANE_L = "#508baa", "#be863a"

def style():
    plt.rcParams.update({
        "font.family":["Arial","Helvetica Neue","DejaVu Sans"],
        "font.size":7.4,"axes.labelsize":7.55,"axes.titlesize":7,"axes.titleweight":"normal",
        "font.weight":"normal","text.color":INK,"axes.labelcolor":INK,"axes.edgecolor":MUTED,
        "xtick.color":INK,"ytick.color":INK,"xtick.labelsize":6.9,"ytick.labelsize":6.9,
        "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.62,"axes.grid":False,
        "xtick.major.width":.55,"ytick.major.width":.55,"xtick.major.size":2.3,"ytick.major.size":2.3,
        "xtick.major.pad":2.1,"ytick.major.pad":2.1,"legend.frameon":False,"legend.fontsize":6.95,
        "pdf.fonttype":42,"svg.fonttype":"none","mathtext.fontset":"custom","mathtext.rm":"Arial:style=normal","mathtext.it":"Arial:style=italic","mathtext.bf":"Arial:weight=bold","mathtext.cal":"STIXGeneral",
        "savefig.facecolor":"white","axes.unicode_minus":True,
    })

class Plate:
    def __init__(self,height,width=180):
        style()
        self.w,self.h=width,height
        self.panels=[]
        self.f=plt.figure(figsize=(width/25.4,height/25.4),facecolor="white")
    def axes(self,x,y,w,h):
        return self.f.add_axes((x/self.w,1-(y+h)/self.h,w/self.w,h/self.h))
    def text(self,x,y,string,**kw):
        kw.setdefault("va","center");kw.setdefault("fontsize",7.25)
        return self.f.text(x/self.w,1-y/self.h,string,**kw)
    def panel(self,x,y,letter,name=""):
        letter_art = self.text(x+.55,y,letter,weight="bold",fontsize=9.45,color=PINK)
        title_art = self.text(x+5.5,y,name,fontsize=8.15,weight="bold",color=INK)
        self.panels.append((x,y,letter,name,(letter_art,title_art)))
    def line(self,x0,y0,x1,y1,**kw):
        if "c" not in kw:kw.setdefault("color",MUTED)
        kw.setdefault("lw",.6)
        self.f.add_artist(Line2D([x0/self.w,x1/self.w],[1-y0/self.h,1-y1/self.h],transform=self.f.transFigure,**kw))
    def save(self,name):
        if self.panels:
            layers=scientific_layers(self,name)
            self.save_layered_svg(name,layers)
        for ext in ["pdf","png"]:
            self.f.savefig(ROOT/"figures"/f"{name}.{ext}",dpi=600)
        plt.close(self.f)

    def save_layered_svg(self, figure_name, layers, dpi=460):
        ns = 'http://www.w3.org/2000/svg'
        ET.register_namespace('',ns)
        ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
        buf=BytesIO()
        self.f.savefig(buf, format='svg', dpi=dpi, metadata={'Date': None})
        root=ET.fromstring(buf.getvalue())
        container=root.find(f'{{{ns}}}g')
        grouped={}
        for node in list(container):
            path=layers.get(node.get('id'))
            if not path:
                continue
            parent=container
            for i,name in enumerate(path):
                key=path[:i+1]
                if key not in grouped:
                    grouped[key]=ET.SubElement(parent,f'{{{ns}}}g',{'id':name})
                parent=grouped[key]
            container.remove(node)
            node.attrib.pop('id')
            parent.append(node)
        for el in root.iter():
            for prop in el.attrib.pop('style','').split(';'):
                if ':' in prop:
                    key,val=map(str.strip,prop.split(':',1))
                    el.set(key,'Arial' if key=='font-family' else val)
        for text in root.iter(f'{{{ns}}}text'):
            spans=list(text)
            if not spans or not all(t.tag==f'{{{ns}}}tspan' for t in spans):
                continue
            spans.sort(key=lambda t:float(t.get('x',0)))
            size=max(float(t.get('font-size').removesuffix('px')) for t in spans)
            regular=next(t for t in spans if float(t.get('font-size').removesuffix('px'))==size)
            baseline=float(regular.get('y',0))
            characters=[]
            for t in spans:
                ch=t.text or ''
                if float(t.get('font-size').removesuffix('px'))<size:
                    digits='₀₁₂₃₄₅₆₇₈₉₋' if float(t.get('y',0))>baseline else '⁰¹²³⁴⁵⁶⁷⁸⁹⁻'
                    ch=ch.translate(str.maketrans('0123456789−',digits))
                characters.append(ch)
                text.remove(t)
            text.text=''.join(characters).replace('\xa0',' ')
            for attr in ['font-size','font-family','fill','y']:
                if regular.get(attr):text.set(attr,regular.get(attr))
            text.set('x',spans[0].get('x','0'))
        ET.ElementTree(root).write(ROOT/'figures'/f'{figure_name}.svg',encoding='utf-8')
