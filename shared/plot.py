"""Plot the complete primary grid and paired effort distributions."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
import csv
root=Path(__file__).resolve().parents[1]
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','pdf.fonttype':42,
                     'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,3.55))
fig.subplots_adjust(left=.093,bottom=.29,top=.87,right=.963,wspace=.48)
with open(root/'shared/data/grid.csv') as f:
    rows=[r for r in csv.DictReader(f) if float(r['beta'])==.025 and float(r['delta'])==1.5]
common=np.array([r['H_status']=='returned' for r in rows])
x,y=np.array([[float(r[k]) for r in rows] for k in ('x','y')])
assert len(x)==6328 and common.sum()==5772
colors=['#006292','#BB470C']
handles=[]
for mask,c,m,label in [(common,colors[0],'.','Both'),(~common,colors[1],'x','Projection only')]:
    a.plot(x[mask],y[mask],marker=m,color=c,ms=1.3,mew=.5,linestyle='none')
    handles.append(Line2D([0],[0],marker=m,ls='none',color=c,ms=7,label=label))
a.set(xlim=(-.012,.57),ylim=(-.012,.57),xticks=[0,.1,.2,.3,.4,.5],xlabel='First coordinate',ylabel='Second coordinate')
a.set_aspect('equal',adjustable='box')
a.set_title('(a)  Recovery on the grid',fontsize=10,loc='left')
a.legend(handles=handles,loc='upper center',bbox_to_anchor=(.45,-.29),ncol=2,frameon=False,fontsize=9,handletextpad=.25,columnspacing=.65)
ids=[r for r in rows if float(r['max_action_gap'])>1e-8]
assert len(ids)==882
for metric,c,ls,label in [('J1',colors[0],'-','Absolute'),('J2',colors[1],'--','Squared')]:
    v=np.array([100*(1-float(r['Q_'+metric])/float(r['H_'+metric])) for r in ids])
    b.step(np.sort(v),100*np.arange(1,len(v)+1)/len(v),color=c,ls=ls,lw=1.6,where='post',label=label)
b.set(ylabel='Cumulative share (%)',xlabel='Effort reduction (%)',ylim=(-3,103))
b.set_title('(b)  Differing sequences',fontsize=10,loc='left')
b.legend(loc='upper center',bbox_to_anchor=(.5,-.29),ncol=2,frameon=False,fontsize=9,handletextpad=.4,columnspacing=.8)
description = 'Figure 5. Shared budget. TOP at the upper margin.'
fig.savefig(root/'results/shared.pdf', metadata={'Author':'Bilal Abid Butt','Title':description,'CreationDate':None,'ModDate':None})
fig.set_dpi(800)
fig.canvas.draw()
Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert('RGB').save(root/'build/Butt_Figure_5_TOP.tiff',dpi=(800,800),compression='tiff_lzw',
    tiffinfo={269:'Butt_Figure_5_TOP.tiff',270:description,274:1,315:'Bilal Abid Butt'})
