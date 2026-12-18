"""FRL Figures 1 and 2, adapted from reproduction/code/plot_figures.py.

Input arrays, paired projections and blue scale trace to the IREF archive.
The original figure grids are unmodified. Run with the supplied requirements.
"""
from pathlib import Path
import hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import replicate as m
from window import uniform_gap, contour_debt, P

ROOT = Path(__file__).resolve().parent
SOURCE = {
    1: 'e66f197d5392bafe4dfd617ba6a5bd47814f150c0958160406712c999c8580c4',
    2: '2d5df10f90167fd455f175e2e19170c99eb8d49059fcb426e4ffe008900a7a43',
}

def dataset(number):
    path = ROOT/f'figure{number:02d}.npz'
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE[number]:
        raise ValueError(f'Expected the pinned grid for Figure {number}')
    with np.load(path, allow_pickle=False) as data:
        return {key:data[key] for key in data.files}

plt.rcParams.update({
    'font.family': 'STIXGeneral',
    'mathtext.fontset': 'stix',
    'font.size': 9.2,
    'axes.labelsize': 9.3,
    'axes.titlesize': 9.7,
    'xtick.labelsize': 8.6,
    'ytick.labelsize': 8.6,
    'legend.fontsize': 8.4,
    'axes.linewidth': .6,
    'xtick.major.width': .6,
    'ytick.major.width': .6,
    'xtick.major.size': 3,
    'ytick.major.size': 3,
    'axes.unicode_minus': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'savefig.dpi': 600,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.axisbelow': True,
    'legend.frameon': False,
    'lines.linewidth': 1.45,
    'figure.facecolor': 'white',
    'axes.labelcolor': 'black',
    'text.color': 'black',
    'xtick.color': 'black',
    'ytick.color': 'black',
    'axes.edgecolor': '#6b7780',
})

NAVY = '#194C70'
BLUE = '#277DA4'
TEAL = '#2A7F78'
RUST = '#AC5B32'
GREY = '#657784'
PALE = '#EAF0F3'

L, HC, D, V, UB, U, MD = map(float,(m.L,m.HC,m.D,m.V,m.UB,250,m.MD))
A = HC/L
CMAP = LinearSegmentedColormap.from_list('paper_blue', ['#edf3f5', '#cbdfe8', '#8eb9ca', '#4c8daa', '#194c70'])


def axes_pair(height=3.0, right_colorbar=False):
    fig, axes = plt.subplots(1, 2, figsize=(6.38, height))
    fig.subplots_adjust(left=.085, right=.96 if not right_colorbar else .91,
                        bottom=.21, top=.86, wspace=.40)
    return fig, axes


def title(ax, letter, text):
    ax.set_title(f'({letter})  {text}', loc='left', pad=9)


def grid(ax, which='y'):
    ax.grid(axis=which, color='#DCE3E7', linewidth=.45)


def save(fig, stem):
    for ax in fig.axes:
        for label in ax.get_xticklabels()+ax.get_yticklabels():
            label.set_fontfamily('STIXGeneral')
    fig.savefig(ROOT / f'{stem}.pdf', bbox_inches='tight', pad_inches=.035,
                metadata={'Title': stem, 'Author': '', 'CreationDate': None, 'ModDate': None})
    plt.close(fig)



DASH = (0,(4.2,2.45))
DOTTED = (0,(1.15,1.85))

def mechanism():
    fig,(ax,bx) = axes_pair(3.03)
    fig.subplots_adjust(left=.083,right=.978,wspace=.37,bottom=.285,top=.875)
    data=dataset(1)
    u,h_add,h_repay=[data[k] for k in ('u','h_add','h_repay')]
    assert len(u)==500 and u[0]==0 and abs(u[-1]-UB)<1e-12
    np.testing.assert_allclose(h_add,L*(V+u)/D,atol=1e-14,rtol=0)
    np.testing.assert_allclose(h_repay,L*V/(D-u),atol=1e-14,rtol=0)
    cutoff_add=HC*D/L-V
    cutoff_repay=D-L*V/HC
    assert 0 < D-MD < cutoff_repay < cutoff_add < U < UB
    # The two panels describe the SAME points, first by debt, then by outlay.
    ax.fill_between([MD,2140],HC,1,color='#D3E9E4',zorder=0)
    ax.fill_between([1810,MD],HC,1,color='#F4E9DE',zorder=0)
    ax.axvline(MD,color=GREY,ls=(0,(4,3)),lw=.8)
    for axis in [ax,bx]:
        axis.axhline(HC,color=GREY,ls=(0,(4,3)),lw=.8)
        axis.set_ylim(.85,1.005)
        axis.set_yticks([.85,.90,.95,1])
        axis.set_ylabel('Health factor $H$',labelpad=3)
    ax.plot(D-u,h_repay,color=RUST,zorder=4)
    ax.plot(np.full_like(u,D),h_add,color=NAVY,ls=DASH,zorder=4)
    ax.scatter([D],[L*V/D],s=21,c='black',zorder=7)
    for x,y,col,shape in [(D-U,L*V/(D-U),RUST,'o'),(D,L*(V+U)/D,NAVY,'s')]:
        ax.scatter([x],[y],s=23,facecolors=col,marker=shape,edgecolors='white',linewidths=.55,zorder=6)
    ax.annotate('Initial account',(D,L*V/D),xytext=(1937,L*V/D),ha='right',va='center',
                arrowprops=dict(arrowstyle='-',lw=.6,color=GREY,shrinkB=4),fontsize=8.1)
    ax.text(2071,.99,'50% cap',ha='center',va='center',fontsize=8.3)
    ax.text(1911,.99,'Debt below floor',ha='center',va='center',fontsize=8.3)
    ax.text(1831,.906,'100% cap',fontsize=8.4)
    ax.set(xlim=(1810,2140),xlabel='Outstanding debt (USD)')
    ax.set_xticks([1850,1900,1950,2000,2050,2100])
    title(ax,'a','Account paths and cap eligibility')

    bx.axvspan(cutoff_add,UB,color='#D3E9E4',zorder=0)
    bx.vlines(D-MD,.85,.958,color=GREY,ls=DOTTED,lw=.9)
    bx.axvline(cutoff_add,color=TEAL,ls=DOTTED,lw=.95)
    bx.plot(u,h_repay,color=RUST)
    bx.plot(u,h_add,color=NAVY,ls=DASH)
    for x,col,shape in [(cutoff_repay,RUST,'o'),(cutoff_add,NAVY,'s')]:
        bx.scatter([x],[HC],s=22,facecolors='white',edgecolors=col,linewidths=1.05,marker=shape,zorder=5)
    bx.text(9,.988,r'Repayment meets the debt test if $U\leq 100$',fontsize=7.75)
    bx.text(9,.969,r'Deposit qualifies for $u_0<U\leq\overline{U}$',fontsize=7.75)
    bx.set(xlim=(0,265),xlabel='Intervention principal $U$ (USD)')
    bx.set_xticks([0,50,100,150,200,250])
    grid(bx)
    title(bx,'b','Reachability within the budget')
    keys=[Line2D([],[],color=RUST,lw=1.55,marker='o',ms=4.3),
          Line2D([],[],color=NAVY,lw=1.55,ls=DASH,marker='s',ms=4.3)]
    fig.legend(keys,['Repayment','Collateral deposit'],loc='lower center',
               bbox_to_anchor=(.52,-.006),ncol=2,handlelength=2.9,fontsize=8.8,
               handletextpad=.7,columnspacing=2.4)
    save(fig,'Figure_1')
    print('Figure 1 thresholds:',cutoff_repay,cutoff_add,UB)


def parameter_region():
    fig,(ax,bx)=axes_pair(3.28)
    fig.subplots_adjust(wspace=.44,bottom=.298,top=.87,right=.97)
    data=dataset(2)
    e,d,E,DD,inside,margin=[data[k] for k in ['e','d','E','DD','inside','margin']]
    assert inside.shape==(430,600) and int(inside.sum())==82448 and P==m.Q(3,10)
    scalar=uniform_gap(m.V/m.D,m.D)
    assert round(float(scalar),2)==5.89
    masked=np.ma.masked_where(~inside,margin)
    levels=np.linspace(0,9,37)
    assert levels[0] <= masked.min() < 8 < masked.max() <= levels[-1]
    assert int((masked > 8).sum()) == 14
    print('Figure 2 grid extrema and scale:',float(masked.min()),float(masked.max()),levels[0],levels[-1])
    im=ax.contourf(E,DD,masked,levels=levels,cmap=CMAP,antialiased=False)
    im.set_edgecolor('face')
    im.set_linewidth(.12)
    contours=ax.contour(E,DD,masked,levels=[2,4,6],
                        colors=[NAVY,NAVY,'#244b62'],linewidths=.65)
    assert all(len(segments)>0 for segments in contours.allsegs)
    # Break the contour at each number and orient it along the local tangent.
    # The short 8-dollar segment is omitted. Shading retains the entire range.
    label_points=[]
    for level,xc in [(2,-13.73),(4,-5.55),(6,2.93)]:
        z=m.Q(1)+m.Q(str(xc))/100
        label_points.append((xc,float(contour_debt(z,level))))
    labels=ax.clabel(contours,levels=[2,4,6],fmt='%d',fontsize=8.4,
                      inline=True,inline_spacing=3.0,manual=label_points,
                      colors=['#132f40','#132f40','#112d3b'],rightside_up=True)
    for label in labels:
        label.set_fontweight('bold')
    assert [label.get_text() for label in labels] == ['2','4','6']
    assert all(label.get_bbox_patch() is None for label in labels)
    print('Contour labels:', [(text.get_text(),round(text.get_rotation(),2)) for text in labels])
    zz=1+e/100
    ax.plot(e,MD*np.maximum(1,1/zz),color=NAVY,lw=.9)
    ax.plot(e,MD*A/zz,color=NAVY,lw=.9)
    ax.plot([e[0],e[0]],[MD/zz[0],MD*A/zz[0]],color=NAVY,lw=.75,ls='--')
    equity=100*(V/D-1)
    marker=dict(edgecolors=RUST,facecolors='white',linewidths=1.1,zorder=7,s=22,marker='D')
    leader=dict(arrowstyle='-',color='#303E45',lw=.65,shrinkA=2,shrinkB=3)
    ax.scatter([equity],[D],**marker)
    ax.annotate(f'\x24{float(scalar):.2f}',(equity,D),xytext=(8.0,2280),
                va='center',fontsize=8.6,arrowprops=leader,zorder=8)
    ax.set(xlim=(-15.55,15),ylim=(1980,2720),xlabel='Initial net equity / debt (%)',ylabel='Initial debt $D$ (USD)')
    ax.set_xticks([-15,-10,-5,0,5,10,15]);ax.set_yticks([2000,2200,2400,2600])
    title(ax,'a','Debt and lower bounds on savings')
    cax=fig.add_axes([.092,.095,.345,.035])
    cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=np.arange(10))
    cb.set_label('Lower bound on expected savings (USD)',fontsize=8.1,labelpad=1)
    cb.ax.tick_params(labelsize=7.7,length=2);cb.outline.set_linewidth(.5)
    cb.solids.set_edgecolor('face');cb.solids.set_linewidth(.1)

    low=100*(A-zz);high=100*(1-L*zz)
    bx.fill_between(e,low,high,color='#C8DEDF')
    bx.plot(e,low,color=TEAL,lw=1.3,ls=DOTTED)
    bx.plot(e,high,color=NAVY,lw=1.2,ls=DASH)
    bx.scatter([equity],[100*UB/D],**marker)
    bx.annotate(f'{100*UB/D:.2f}%',(equity,100*UB/D),xytext=(8.2,18.3),
                va='center',fontsize=8.5,arrowprops=leader)
    bx.set(xlim=(-15.55,15),ylim=(-.5,31),xlabel='Initial net equity / debt (%)',
           ylabel=r'Affordable principal / debt (%)')
    bx.set_xticks([-15,-10,-5,0,5,10,15]);bx.set_yticks([0,5,10,15,20,25,30])
    grid(bx)
    bx.legend([Line2D([],[],color=NAVY,ls=DASH),Line2D([],[],color=TEAL,ls=DOTTED)],
              ['Cure by repayment','Deposit threshold'],loc='upper right',fontsize=7.9,
              handlelength=2.05,borderaxespad=.25,frameon=True,facecolor='white',
              framealpha=1,edgecolor='none')
    title(bx,'b','Cash budget restrictions')
    save(fig,'Figure_2')
    print('Figure 2 at P = 0.30:',float(scalar),100*UB/D)

if __name__=='__main__':
    mechanism()
    parameter_region()
