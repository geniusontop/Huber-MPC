"""Generate all six vector figures from the data produced by run_all.py.

Run python figures.py --tiff to also export 800 dpi LZW TIFFs in artwork/.
Mount the panel pair as a single image, upright with the panel titles at the top.
"""
from pathlib import Path
from fractions import Fraction
import argparse
import csv
import itertools
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from scipy.spatial import ConvexHull
from multi import F, B, r, Q, D

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / 'figures'
TIFF = ROOT / 'artwork'
NAMES = ['sizing', 'recovery', 'effort', 'range', 'reactor', 'comparisons']
# Colours are accompanied by distinct line patterns and/or symbol shapes.
BLUE, RED, INK, GREEN = '#0058a6', '#ad3505', '#141b22', '#006d54'
STYLE = {
    'Huber': (RED, (0, (4, 2)), 'o'),
    'Matched': (BLUE, '-', 's'),
    'Physical': (INK, (0, (1, 1.6)), '^'),
}
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10.0, 'pdf.fonttype': 42,
    'text.color': INK, 'axes.edgecolor': INK, 'axes.labelcolor': INK,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.75, 'axes.labelpad': 5.0, 'axes.grid': False,
    'axes.titleweight': 'bold', 'axes.titlepad': 10, 'axes.titlesize': 10.5,
    'axes.titlelocation': 'left', 'axes.unicode_minus': True,
    'xtick.labelsize': 9, 'ytick.labelsize': 9,
    'xtick.color': INK, 'ytick.color': INK,
    'legend.fontsize': 9, 'legend.frameon': False,
    'legend.handletextpad': 0.6, 'legend.columnspacing': 1.55,
    'legend.handlelength': 2.4, 'savefig.facecolor': 'white',
    'lines.solid_capstyle': 'butt', 'lines.linewidth': 1.8,
    'lines.markersize': 5, 'lines.markeredgewidth': 1.0,
})


def data(name):
    with (ROOT / 'data' / (name + '.csv')).open(encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def result(name):
    return json.loads((ROOT / 'data' / (name + '.json')).read_text())


def panels(height=3.3, bottom=.285, left=.105, gap=.285):
    # Fixed physical dimensions so the PDF and the TIFF use the same coordinates.
    fig, ax = plt.subplots(1, 2, figsize=(7.2, height))
    fig.subplots_adjust(left=left, right=.969, top=.855,
                        bottom=bottom, wspace=gap)
    return fig, ax


def key(fig, series, cols=None, y=.025):
    fig.legend(handles=series, ncol=cols or len(series), loc='lower center',
               bbox_to_anchor=(.5, y), borderaxespad=0., borderpad=.25)


def style(label, symbols=False):
    color, line, mark = STYLE[label]
    return dict(label=label, color=color, ls=line, marker=mark if symbols else None)


def interval(ax, x0, x1, y, text, align='center', color=GREEN, dy=6):
    """Mark a closed interval in axis units with full-ink end caps."""
    ax.plot([x0, x1], [y, y], color=color, lw=2.5,
            marker='|', ms=9, mew=1.6, zorder=6)
    xp = {'left': x0, 'center': .5*(x0+x1), 'right': x1}[align]
    ax.annotate(text, (xp, y), xytext=(0, dy), textcoords='offset points',
                fontsize=9, color=color, ha=align, va='bottom', weight='bold')


def sizing():
    fig, (a, b) = panels(3.35, bottom=.212, left=.098, gap=.21)
    grid, test = data('threshold_grid'), result('certificate')
    x, normal, fault = (np.array([float(row[k]) for row in grid])
                        for k in ('delta', 'one_good_from_X', 'two_bad_from_X0'))
    _, lo, hi = next(block for block in test['deadlines'] if block[0] == 14)
    for val in (lo, hi):
        a.vlines(val, .196, .627, INK, lw=.7, ls=(0, (1.6, 3.2)))
    interval(a, lo, hi, .627, 'Feasible', align='center')
    a.plot(x, normal, color=BLUE, label='One ordinary step')
    a.plot(x, fault, color=RED, ls='--', label='Two faulty steps')
    a.axhline(.50, lw=.8, c=INK)
    a.text(.105, .475, r'$X=0.5$', va='center', fontsize=9)
    a.set(xlim=(.10,.36), ylim=(.195,.69), ylabel='Worst state radius',
          xticks=[.10,.15,.20,.25,.30,.35], yticks=np.arange(.2,.65,.1),
          xlabel=r'Huber threshold $\delta$')
    a.set_title('(a)  14-step return')
    a.legend(loc='lower right', bbox_to_anchor=(1,.016), handlelength=2.1,
             borderaxespad=.12, fontsize=8.7, frameon=True, fancybox=False,
             edgecolor='none', facecolor='white', framealpha=1.)

    z = result('deadline_minimum')
    low, high, huber = (z[k] for k in
                        ('clean_matched_minimum', 'burst_ceiling', 'clean_Huber_minimum'))
    # A common horizontal scale locates all three limits without a fictitious y axis.
    b.spines['left'].set_visible(False)
    b.set(yticks=[], xlim=(.205,.304), ylim=(0,1), xticks=[.21,.23,.25,.27,.29],
          xlabel=r'Effective command limit $M$')
    b.set_title('(b)  60-step return')
    interval(b,low,high,.893,'Feasible',align='center')
    for xx, yy, col, ls, marker, name in [
        (low,.70,BLUE,'-','s','Matched minimum'),
        (high,.445,GREEN,'-.','^','Burst ceiling'),
        (huber,.18,RED,'--','o','Huber minimum')]:
        first = xx < huber
        b.vlines(xx,0,.89 if first else yy,colors=col,linestyles=ls,lw=1.1)
        b.plot(xx,yy,marker=marker,ms=5.5,color=col)
        b.annotate(name+'\n'+f'{xx:.6f}',(xx,yy),textcoords='offset points',
                   xytext=(19 if first else -8,0), ha='left' if first else 'right',
                   va='center', fontsize=9.2, color=col)
    return fig


def scalar_plot():
    fig, (a,b) = panels(3.3, bottom=.285, left=.113, gap=.30)
    law = result('results')['demo']
    facets = np.array([[float(Fraction(p[k])) for k in ('left','slope','intercept')]
                       for p in data('facets')])
    peak, gain = law['first_move_cap'], law['local_gain']
    x = np.unique(np.r_[np.linspace(.200,.435,240), facets[:,0], peak/gain,
                        law['RH'],law['RQ']])
    x = x[(x >= .20) & (x <= .435)]
    h = (facets[:,1,None]*x + facets[:,2,None]).min(axis=0)
    q = np.minimum(gain*x,peak)
    a.axhline(0,c=INK,lw=.85)
    for y,lab in [(q,'Matched'),(h,'Huber')]:
        a.plot(x,y-.9*x,**style(lab))
    for keyname,lab,sym,offset in [('RH','Huber',r'$R_{\rm H}$',(-15,-13)),
                                   ('RQ','Matched',r'$R_{\rm Q}$',(12,5))]:
        color,_,mark = STYLE[lab]
        a.plot(law[keyname],0,marker=mark,ms=5.5,color=color)
        a.annotate(sym,(law[keyname],0),textcoords='offset points',
                   xytext=offset,ha='center',va='center',color=color)
    a.set(xlabel='State magnitude',ylabel=r'Margin $g(x)-(a-1)x$',
          xlim=(.2,.435),ylim=(-.086,.030),xticks=np.arange(.2,.41,.05),
          yticks=[-.06,-.04,-.02,0,.02])
    a.set_title('(a)  Contraction margin')
    tr = data('single_spike')[:11]
    series = []
    for label,k in [('Huber','state_H'),('Matched','state_Q')]:
        line, = b.plot([float(t['time']) for t in tr],
                       [float(t[k]) for t in tr], **style(label,True),
                       ms=4.3 if label=='Matched' else 5.1)
        series.append(line)
    b.set(xlabel='Sample',ylabel='True state', xlim=(-.24,10.26),
          ylim=(-.09,2.82),xticks=range(0,11,2))
    b.set_title('(b)  One false reading at rest')
    key(fig, series)
    return fig


def efforts():
    fig, axes = panels(3.25,bottom=.30,left=.091,gap=.28)
    rows = data('effort_boundary')
    x = -np.log10([float(q['relative_gap']) for q in rows])
    for j,a in enumerate(axes):
        series = []
        for suffix, lab in [('H','Huber'),('Q','Matched')]:
            line, = a.plot(x,[float(q['u'+str(j+1)+'_'+suffix]) for q in rows],
                           **style(lab))
            series.append(line)
        a.set_title(['(a)  Total absolute command','(b)  Total squared command'][j])
        a.set(xlabel=r'$-\log_{10}(1-x_0/R_{\rm H})$',
              ylabel=[r'$\sum_{k\geq 0}|u_k|$',r'$\sum_{k\geq 0} u_k^2$'][j],
              xlim=(1,10),xticks=[1,2,4,6,8,10],ylim=(0,[23,5.65][j]))
    key(fig, series)
    return fig


def clipped_edges(vertices, bnd):
    """Partition each exact segment at box-face crossings before projection."""
    rows = []
    for v,w in zip(vertices,np.roll(vertices,-1,axis=0)):
        cuts = {0.,1.}
        for axis,step in enumerate(w-v):
            if step != 0:
                cuts.update(t for side in (-bnd[axis],bnd[axis])
                            if 0 < (t := (side-v[axis])/step) < 1)
        rows += [v+t*(w-v) for t in sorted(cuts)]
    return np.clip(np.array(rows),-bnd,bnd)


def ranges():
    fig, axes = panels(3.35,bottom=.29,left=.097,gap=.317)
    z = -(np.array(list(itertools.product([-1.,1.],repeat=len(D))))*D*Q @ F @ B)/r
    polygon = z[ConvexHull(z).vertices]
    arr = data('inverse_tests')
    box = np.array([.36,.33])
    for j,a in enumerate(axes):
        border, = a.plot(*np.vstack((polygon,polygon[0])).T,ls='-.',lw=1.5,
                         color=GREEN,label='Free boundary')
        if j:
            a.add_patch(Rectangle(-box,*tuple(2*box),facecolor='none',edgecolor=INK,
                                  ls='--',lw=1.35))
            proj, = a.plot(*clipped_edges(polygon,box).T,ls='-',color=RED,
                           lw=1.7,label='Projected boundary')
        pts = [t for t in arr if t['constraints']==('box' if j else 'free')]
        assert len(pts)==150
        a.scatter([float(t['actual1']) for t in pts],[float(t['actual2']) for t in pts],
                  s=6.5,c=BLUE,edgecolors='none',zorder=5)
        a.set(xlabel=r'$u_{0,1}$',ylabel=r'$u_{0,2}$',xlim=(-.85,.85),ylim=(-.53,.53),
              xticks=[-.8,-.4,0,.4,.8],yticks=[-.4,-.2,0,.2,.4])
        a.set_title(['(a)  Free inputs','(b)  Box-constrained inputs'][j])
    key(fig,[border,Line2D([],[],color=INK,ls='--',lw=1.35,label='Input box'),
             proj,Line2D([],[],color=BLUE,ls='none',marker='o',ms=3.5,label='First moves')])
    return fig


def plant():
    rows = data('reactor_trajectories')
    T = result('plant')['T']
    fig,axes = panels(3.3,bottom=.29,left=.088,gap=.26)
    for i,sc in enumerate(('spike','jump')):
        a=axes[i]
        a.axhline(5,lw=.8,color=INK)
        series = []
        for lab in ('Huber','Matched','Physical'):
            sub = [r for r in rows if r['scenario']==sc and r['law']==lab and
                   float(r['amplitude'])==(-1. if i==0 else 1.)]
            time = [float(r['time_min']) for r in sub]
            temp = [float(r['T'])-T for r in sub]
            curve, = a.plot(time,temp,**style(lab),lw=1.9)
            series.append(curve)
            if abs(temp[-1]) >= 5:
                a.plot(time[-1],temp[-1],marker='x',color=INK,ms=6.25,mew=1.45,zorder=6)
        a.set(xlim=(-.085,7.03),ylim=(-.48,5.74),xticks=np.arange(0,8),
              xlabel='Time (min)',ylabel='Temperature error (K)')
        a.set_title(['(a)  False reading of −1 K','(b)  Actual jump of +1 K'][i])
        if i:
            a.text(1.,4.35,'Huber and matched\ntrajectories coincide',va='top',fontsize=9.0)
    key(fig,series+[Line2D([],[],marker='x',ls='none',mew=1.4,ms=6.25,
                            color=INK,label='Band exit')])
    return fig


def compare():
    fig,axes = panels(3.27,bottom=.254,left=.103,gap=.23)
    val, broad = data('validation_summary'), data('paired_summary')
    for j,a in enumerate(axes):
        series = []
        for order,lab in enumerate(STYLE):
            col,_,mark = STYLE[lab]
            vals = [(int(next(z['success'] for z in broad
                              if z['law']==lab and z['scenario']==sc)) if j==0 else
                     int(next(z[lab] for z in val if float(z['clock'])==1.
                              and z['scenario']==sc)))/10.
                    for sc in ('spike','jump','pulse')]
            x = np.arange(3)+.318*(order-1)
            a.vlines(x,0,vals,color=col,lw=1.6)
            points, = a.plot(x,vals,ls='none',color=col,marker=mark,ms=5.8,label=lab)
            series.append(points)
            for xp,yp in zip(x,vals):
                a.annotate(f'{yp:g}',(xp,yp),ha='center',va='bottom',
                           xytext=(0,5),textcoords='offset points',fontsize=8.2,color=col)
        a.set(xticks=np.arange(3),xticklabels=['Spike','Jump','Feed'],
              xlim=(-.51,2.51),ylim=(0,117),yticks=[0,25,50,75,100])
        a.tick_params(axis='x',length=0,pad=6)
        a.set_title(['(a)  Broad stress test','(b)  Selected range'][j])
    axes[0].set_ylabel('Return by sample 100 (%)')
    key(fig,series)
    return fig


def render(number, tiff=False):
    name = NAMES[number-1]
    f = [sizing,scalar_plot,efforts,ranges,plant,compare][number-1]()
    author = 'Bilal Abid Butt'
    desc = f'Figure {number}. {name}. TOP at the upper margin.'
    OUTPUT.mkdir(exist_ok=True)
    f.savefig(OUTPUT / (name+'.pdf'),metadata={'Author':author,'Title':desc,
              'CreationDate':None,'ModDate':None})
    if tiff:
        from PIL import Image
        # Composite on opaque white and discard alpha to keep a standard RGB TIFF.
        TIFF.mkdir(exist_ok=True)
        f.set_dpi(800)
        f.canvas.draw()
        rgb = Image.fromarray(np.asarray(f.canvas.buffer_rgba())[:,:,:3].copy())
        path = TIFF / f'Butt_Figure_{number}_TOP.tif'
        rgb.save(path,format='TIFF',compression='tiff_lzw',dpi=(800,800),
                 tiffinfo={269:path.name,270:desc,274:1,315:author})
    plt.close(f)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tiff',action='store_true',help='also generate print-ready TIFFs')
    args = parser.parse_args()
    for num in range(1,7):
        render(num,args.tiff)
