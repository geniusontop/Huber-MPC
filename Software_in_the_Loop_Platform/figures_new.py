"""Figure 8 and compact data extracts for the text."""
import csv, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from supervisor import dump
from PIL import Image
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','pdf.fonttype':42,
                     'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,3.55))
fig.subplots_adjust(left=.089,bottom=.29,top=.87,right=.975,wspace=.42)
colors=['#B8490A','#00619D','#007659']
rows=list(csv.DictReader(open('results/sensitivity/paired.csv')))
points=[]
for name,x in zip(['jump','delay025','delay1','delay3','delay6'],[0,.25,1,3,6]):
    group={r['reference']:r for r in rows if r['case']==name}
    points.append(dict(seconds=x,Huber=int(group['Huber']['R']),Matched=int(group['Huber']['M']),Physical=int(group['Physical']['R'])))
dump('results/delay_table.csv',points)
for k,c,fmt in zip(['Huber','Matched','Physical'],colors,['o--','s-','^:']):
    a.plot([r['seconds'] for r in points],[r[k]/10 for r in points],fmt,label=k,color=c,ms=4,lw=1.4,mfc='white')
a.set(xlabel='Command delay (s)',ylabel='Returned (%)',ylim=(-3,103),xticks=[0,1,2,3,4,5,6])
a.set_title('(a)  Initial temperature jump',loc='left',fontsize=10)
a.legend(loc='upper center',bbox_to_anchor=(.5,-.29),ncol=3,frameon=False,fontsize=8,handlelength=1.6,handletextpad=.35,columnspacing=.7)
with open('multivariable/data/trials.csv') as f:rows=[r for r in csv.DictReader(f) if r['experiment']=='Initial']
h,p=[[r for r in rows if r['control']==k] for k in ('Huber','Projected')]
assert len(h)==len(p)==1681 and all(r['id']==s['id'] for r,s in zip(h,p))
diff=np.array([int(r['success'])-int(s['success']) for r,s in zip(h,p)])
for sign,marker,color,label in [(1,'o',colors[0],'Huber only'),(-1,'x',colors[1],'Projection only')]:
    sub=[r for r,v in zip(h,diff) if v==sign]
    b.plot([float(r['B0_offset']) for r in sub],[float(r['T0_offset']) for r in sub],ls='none',ms=4,marker=marker,mfc='none',color=color,label=label)
b.set(xlabel='Initial product offset (mol/L)',ylabel='Initial temperature offset (K)',xlim=(-.211,.211),ylim=(-6.4,6.4))
b.set_title('(b)  Two-input reactor',loc='left',fontsize=10)
b.legend(loc='upper center',bbox_to_anchor=(.5,-.29),ncol=2,frameon=False,fontsize=8,handletextpad=.15,columnspacing=.7)
description = 'Figure 8. Input delay and two-input reactor. TOP at the upper margin.'
fig.savefig('results/implementation.pdf', metadata={'Author':'Bilal Abid Butt','Title':description,'CreationDate':None,'ModDate':None})
fig.set_dpi(800)
fig.canvas.draw()
Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert('RGB').save('build/Butt_Figure_8_TOP.tiff',dpi=(800,800),compression='tiff_lzw',
    tiffinfo={269:'Butt_Figure_8_TOP.tiff',270:description,274:1,315:'Bilal Abid Butt'})
