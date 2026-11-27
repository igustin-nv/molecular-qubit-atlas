"""Vector drawings of the phenyl group carrying a single substituent on phosphonium."""
import numpy as np
from plate import INK

def aryl(ax,substituent,site='para'):
    ring=np.column_stack((np.cos(np.arange(6)*np.pi/3),np.sin(np.arange(6)*np.pi/3)))
    def stroke(a,b,lw=.83):
        ax.plot([a[0],b[0]],[a[1],b[1]],color=INK,lw=lw,solid_capstyle='round')
    for i in range(6):
        a,b=ring[[i,(i+1)%6]]
        stroke(a,b)
        if i%2==0:stroke(.81*a+.08*(b-a),.81*b-.08*(b-a),.64)
    stroke(ring[3],[-1.62,0])
    ax.text(-1.70,0,'Ph₃P⁺',ha='right',va='center',fontsize=6.7)
    index=0 if site=='para' else 1
    x=ring[index]; tip=1.65*x
    stroke(x,tip)
    if substituent=='C≡CH':
        end=tip+.94*x
        stroke(tip,end)
        ortho=np.array([-x[1],x[0]])*.13
        for side in (-1,1):stroke(tip+side*ortho+.06*x,end+side*ortho-.06*x,.59)
    else:
        ax.text(*(tip+.10*x),substituent,ha='left',va='center',fontsize=7)
    ax.set(xlim=(-3.15,2.83),ylim=(-1.18,1.9 if site=='meta' else 1.18),aspect='equal')
    ax.axis('off')
