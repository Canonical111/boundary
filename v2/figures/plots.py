"""Rebuild the five vector plots with Python, Matplotlib and NumPy."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

D = Path(__file__).resolve().parent
def read(stem):
    with open(D.parent/'data'/(stem+'.csv'),encoding='utf-8') as f:
        return list(csv.DictReader(f))

sea, rust, ink, faint = '#006C73', '#B7441B', '#182B40', '#CFD9DE'
plt.rcParams.update({'font.size':8,
    'pdf.fonttype':42, 'font.family':'STIXGeneral', 'mathtext.fontset':'stix',
    'text.color':ink, 'axes.labelcolor':ink, 'axes.edgecolor':ink,
    'ytick.color':ink, 'xtick.color':ink, 'axes.labelsize':9,
    'axes.spines.top':False, 'axes.spines.right':False,
    'axes.linewidth':.55, 'xtick.major.size':2, 'ytick.major.size':2,
    'xtick.major.width':.55,'ytick.major.width':.55,
    'xtick.major.pad':2,'ytick.major.pad':2, 'legend.frameon':False,
    'axes.labelpad':1.7, 'axes.unicode_minus':False})
def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(which='major',axis='y',color=faint,linewidth=.37)
def save(fig,name):
    fig.savefig(D/(name+'-v2.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)

def gaps():
    """Show the fitted locations, including exact or visual coincidences."""
    from matplotlib.patches import Rectangle
    fig=plt.figure(figsize=(7.04,1.82))
    a=fig.add_axes((.068,.204,.545,.752))
    b=fig.add_axes((.69,.204,.297,.752))
    rows=read('gaps')
    data={r['label']:(float(r['c']),float(r['gap'])) for r in rows}
    index=read('catalogue')
    assert all(data[r['theory']]==(float(r['c_fit']),float(r['scalar_gap'])) for r in index)
    labelled=set()
    def sty(k):
        if k.startswith('T'):
            return dict(marker='o',ms=4.8,mfc=sea,mec='white',mew=.44)
        return dict(marker='s',ms=4.05,mfc='white',mec=rust,mew=.93)
    for ax in (a,b):
        grid(ax)
        for k,pos in data.items():
            ax.plot(*pos,linestyle='none',**sty(k))
        ax.set_xlabel(r'Central charge $c$')
    a.set(ylabel=r'Scalar gap $\Delta_{\rm gap}$',xlim=(1.10,1.21),
          ylim=(.025,.209),yticks=[.05,.10,.15,.20])
    a.set_xticks([1.10,1.12,1.14,1.16,1.18,1.20,1.21])
    a.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    a.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    b.set(xlim=(1.1974,1.2059),ylim=(.067,.092),xticks=[1.198,1.200,1.202,1.204],
          yticks=[.070,.075,.080,.085,.090])
    b.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
    b.yaxis.set_major_formatter(FormatStrFormatter('%.3f'))
    pale='#E4EEF3'
    x0,x1=b.get_xlim();y0,y1=b.get_ylim()
    a.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,fc=pale,ec='#859FB3',lw=.58,zorder=-2))
    b.set_facecolor('#F3F7FA')
    def lab(ax,i,dx,dy,j=None,link=False):
        k='T'+str(i)
        labelled.add(k)
        if j: labelled.add('T'+str(j))
        txt=r'$\mathcal{T}_{%i}$'%i
        if j: txt+=r', $\mathcal{T}_{%i}$'%j
        col=sty(k)['mfc']
        kw=dict(arrowprops=dict(arrowstyle='-',lw=.45,color=col,shrinkA=.35,shrinkB=3.0)) if link else {}
        ax.annotate(txt,xy=data[k],xytext=(dx,dy),textcoords='offset points',ha='center',va='center',
                    color=col,fontsize=8.3,**kw)
    lab(a,1,0,9)
    lab(a,2,-3,-9)
    lab(a,3,-4,-10)
    lab(a,4,-11,-7,None,True)
    lab(a,5,-3,10)
    lab(a,6,12,1,None,True)
    lab(a,7,8,-7)
    lab(a,8,12,5,None,True)
    lab(a,13,-13,1)
    lab(b,9,0,9)
    lab(b,10,-13,-10,11,True)
    lab(b,12,-2,9)
    lab(b,14,-28,3,15,True)
    lab(b,16,6,-10,None,True)
    lab(b,17,5,10,None,True)
    assert labelled=={r['theory'] for r in index}
    for k,t in [('T1','New irrational candidates'),('PF5','Known rational theories')]:
        a.plot([],[],linestyle='none',label=t,**sty(k))
    a.legend(loc='center left',bbox_to_anchor=(1.101,.175),bbox_transform=a.transData,
             labelspacing=.21,handlelength=1,handletextpad=.34,
             borderpad=.16,borderaxespad=.16,fontsize=8.05)
    save(fig,'gaps')

def discovery():
    fig,a=plt.subplots(figsize=(3.39,1.35))
    fig.subplots_adjust(left=.133,right=.979,top=.964,bottom=.263)
    grid(a)
    a.set(xlim=(1.11,1.205),xticks=[1.12,1.14,1.16,1.18,1.20],xlabel=r'Central charge $c$')
    a.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    x=np.array([float(r['c']) for r in read('line-fits')])
    k=np.floor(x*10000).astype(int)
    bins,n=np.unique(k,return_counts=True)
    mid=(bins+.5)/10000
    a.vlines(mid,0,n,color='#697E8B',lw=.53)
    a.set(ylim=(0,64),yticks=[0,20,40,60],ylabel='Number of fits')
    peaks=[(1.117525,r'$\mathcal{T}_1$',0,3),(8/7,r'$8/7$',-3,3),
           (1.148103,r'$\mathcal{T}_2$',0,3),(81/70,r'$81/70$',-6,7),
           (1.162078,r'$\mathcal{T}_3$',0,3),(1.171355,r'$\mathcal{T}_4,\mathcal{T}_5$',7,5)]
    for i,(c,t,dx,dy) in enumerate(peaks):
        bkey=int(c*10000)
        x0=(bkey+.5)/10000
        y=int(n[bins==bkey][0])
        color=rust if i in (1,3) else sea
        a.vlines(x0,0,y,color=color,lw=1.04)
        a.annotate(t,(x0,y),xytext=(dx,dy),textcoords='offset points',ha='center',color=color,fontsize=8)
    save(fig,'discovery')

def spacings():
    fig,axes=plt.subplots(1,2,sharey=True,figsize=(3.39,1.39))
    fig.subplots_adjust(left=.138,right=.985,bottom=.261,top=.97,wspace=.115)
    for i,(a,col) in enumerate(zip(axes,[sea,rust])):
        grid(a)
        r=[x for x in read('spacing-bins') if x['theory']=='T'+str(i+1)]
        x=np.arange(len(r)+1)/4
        p=np.array([float(k['fraction']) for k in r])
        q=np.array([float(k['GOE']) for k in r])
        a.bar(x[:-1]+.125,p,width=.225,color=col,align='center',lw=0)
        a.stairs(q,x,color=ink,lw=1.0,baseline=None)
        a.set(xlim=(0,3.27),ylim=(0,.298),xticks=[0,1,2,3.125],yticks=[0,.1,.2])
        a.set_xticklabels(['0','1','2',r'$3{+}$'])
        a.text(.95,.94,r'$\mathcal{T}_'+str(i+1)+'$',transform=a.transAxes,
               va='top',ha='right',color=col,size=10)
        a.text(.95,.75,str(sum(int(k['count'])for k in r))+' gaps',transform=a.transAxes,
               va='top',ha='right',color=col,size=7)
    axes[0].set_ylabel('Fraction')
    fig.text(.56,.02,r'Unfolded spacing $s$',ha='center',fontsize=9)
    save(fig,'spacings')

def branes():
    """Compare the rescaled counts and enlarge the common low-g range."""
    from matplotlib.patches import Rectangle
    fig=plt.figure(figsize=(7.04,2.38))
    a=fig.add_axes((.069,.186,.413,.772))
    b=fig.add_axes((.559,.186,.419,.772))
    for ax in (a,b):
        grid(ax)
        ax.set(xlabel=r'$x=G\sqrt{c-1}$',ylabel=r'$N(G)$')
        ax.tick_params(labelsize=8.5)
    a.set(xlim=(0,.518),ylim=(-.24,32),xticks=np.arange(6)/10,yticks=np.arange(0,31,5))
    b.set(xlim=(.06,.355),ylim=(-.1,15.4),xticks=np.arange(2,8)*.05,yticks=np.arange(0,15,2))
    b.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    a.add_patch(Rectangle((.06,0),.295,15.4,fc='#EDF4F7',ec='#879EAA',lw=.55,zorder=-2))
    b.set_facecolor('#F3F7FA')
    colors=[sea,rust,'#4957AD','#A97708','#963A84']
    markers=['o','s','^','D','v']
    groups=read('counts')
    br=read('branes')
    steps={}
    for i,r in enumerate(groups):
        k=float(r['c'])-1
        L=float(r['G'])
        gs=sorted(float(j['g'])for j in br if j['theory']==r['theory'] and int(j['checked_range']))
        assert len(gs)==int(r['through_G'])
        x=np.r_[0,gs,L]*np.sqrt(k)
        y=np.r_[0,np.arange(1,len(gs)+1),len(gs)]
        steps[r['theory']]=x
        for ax in (a,b):
            ax.step(x,y,where='post',color=colors[i],lw=1.15)
            ax.plot(x[-1],len(gs),markers[i],ms=4.8,mew=.55,mec='white',color=colors[i],zorder=5)
    x=np.linspace(0,.51,600)
    for ax in (a,b):
        ax.plot(x,12*np.pi**2*x*x,'--',lw=1,dashes=(3,2),color=ink,zorder=3)
    keys=[Line2D([],[],color=col,marker=m,ms=4.6,mew=.5,mec='white',lw=1.15,
                 label=r'$\mathcal{T}_{%d}$'%(i+1)) for i,(col,m) in enumerate(zip(colors,markers))]
    keys.append(Line2D([],[],color=ink,dashes=(3,2),lw=1,label=r'$12\pi^2 x^2$'))
    a.legend(handles=keys,loc='upper left',ncol=2,handlelength=1.8,columnspacing=1.1,
             handletextpad=.45,fontsize=9,borderaxespad=.45,labelspacing=.42,
             facecolor='white',edgecolor='none',frameon=True,framealpha=1)
    def tag(i,x0,pos):
        # Anchor the label to the measured count on this plateau.
        xs=steps[f'T{i}']
        assert xs[0]<x0<xs[-1]
        pt=(x0, np.searchsorted(xs[1:-1],x0))
        col=colors[i-1]
        b.annotate(r'$\mathcal{T}_{%d}$'%i,xy=pt,xytext=pos,fontsize=10,color=col,
                   ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.7,
                   color=col,shrinkA=1,shrinkB=1))
    tag(1,.232,(.195,12.1))
    tag(2,.294,(.26,13.05))
    tag(3,.254,(.29,5.45))
    tag(4,.095,(.083,4.0))
    tag(5,.23,(.259,3.05))
    save(fig,'counts')

def twists():
    rows = [r for r in read('first-twists') if r['theory']=='T1' and 2<=int(r['spin'])<=20]
    spin = np.array([int(r['spin']) for r in rows])
    lo = np.array([float(r['lower']) for r in rows])
    hi = np.array([float(r['upper']) for r in rows])
    fit = np.array([float(r['mixed_fit']) for r in rows])
    theta = float(rows[0]['theta'])
    assert np.array_equal(spin,np.arange(2,21))
    assert all(r['input_ranks']=='291' for r in rows)
    assert (lo<=hi).all() and (lo>theta).all() and np.isfinite(fit).all()

    # Color the fitted minimum, even when the two charge intervals overlap.
    by_charge = {(int(r['spin']), int(r['Z2'])): float(r['first_fit'])
                 for r in read('T1-twist-ranks') if r['first_fit']}
    even = np.array([by_charge[j, 1] for j in spin])
    odd = np.array([by_charge[j, -1] for j in spin])
    assert np.array_equal(fit, np.minimum(even, odd)) and (even != odd).all()

    fig,a = plt.subplots(figsize=(3.39,2.06))
    fig.subplots_adjust(left=.148,right=.983,bottom=.18,top=.967)
    grid(a)
    a.set(xlim=(1.3,20.7), ylim=(0,.109), xticks=np.arange(2,21,2),
          yticks=np.arange(6)*.02, xlabel=r'Spin $J$', ylabel=r'Lowest twist $\tau_J$')
    a.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    a.axhline(theta,color=ink,lw=.7,dashes=(3,2))
    a.vlines(spin,lo,hi,lw=1,color=sea)
    for y in (lo,hi):
        a.plot(spin,y,'_',color=sea,ms=4.5,mew=.85)
    for mask, color, marker, size, label in [
            (even < odd, ink, 'o', 4.3, r'$\mathbb{Z}_2$ even'),
            (odd < even, rust, '^', 5.2, r'$\mathbb{Z}_2$ odd')]:
        a.plot(spin[mask],fit[mask],marker,ms=size,mec='white',mew=.38,
               color=color,label=label,zorder=4)
    a.legend(loc='upper center',bbox_to_anchor=(.625,.90),ncol=2,
             handlelength=.7,handletextpad=.3,columnspacing=1,borderaxespad=.2)
    a.text(.965,.955,r'$\mathcal{T}_1$',transform=a.transAxes,ha='right',va='top',color=sea,size=10)
    save(fig,'twists')

if __name__=='__main__':
    gaps()
    discovery()
    spacings()
    branes()
    twists()
