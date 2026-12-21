"""Plot the event-day diagnostic from relative increments and post-anchor errors.

Additional sensitivity figure. This command is separate from Figures 1–10.
"""
import argparse
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
NAVY,TEAL,AMBER,PLUM = '#142F4C','#007A79','#B55318','#883D74'
TEXT,SLATE,GRID = '#152C41','#435B71','#D8E2EB'


def prepare(root):
    around=pd.read_csv(root/'adjacent.csv').pivot(index='end_GPST',columns='product',
                                                        values='relative_E14_ns')
    paths=pd.read_csv(root/'replay/paths.csv.gz')
    if (not around[['GFZ','ESA']].isna().all().all() or len(paths)!=5760 or
            list(around.index[around.GRG.isna()])!=['09:12:00','09:12:30','09:13:00'] or
            len(around)!=15 or around.CODE.isna().any()):
        raise ValueError('Unexpected coverage')
    return around,paths


def style(ax):
    ax.grid(axis='y',color=GRID,lw=.65,zorder=0)
    for s in ('top','right'):
        ax.spines[s].set_visible(False)
    for s in ('bottom','left'):
        ax.spines[s].set_color('#93A6B8')
        ax.spines[s].set_linewidth(.75)
    ax.tick_params(axis='both',labelsize=8,pad=4,color='#93A6B8',length=2.8)
    ax.set_axisbelow(True)


def panel_title(fig,x,y,letter,label):
    fig.text(x,y,letter,weight='bold',size=10.8,color=TEAL)
    fig.text(x+.031,y,label,weight='bold',size=10.7,color=TEXT)


def draw(root,folder):
    a,paths=prepare(root)
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,
                         'axes.labelcolor':TEXT,'text.color':TEXT,
                         'xtick.color':SLATE,'ytick.color':SLATE,'axes.unicode_minus':True})
    fig=plt.figure(figsize=(9.4,7.25),facecolor='white')
    left=.094
    fig.text(.032,.958,'Galileo E14 on 10 February 2026',size=16.4,weight='bold')
    fig.text(.032,.925,'Clock products in GPS time  /  Nominal T0 replay, 12:00–16:00  /  28 satellites',
             color=SLATE,size=9.5)
    panel_title(fig,left,.864,'a','Relative E14 increments before the replay')
    ax=fig.add_axes([left,.605,.867,.222])
    style(ax)
    time=np.arange(len(a))
    ax.axhline(0,color='#9EB1C2',lw=.7)
    ax.axvspan(4.55,7.45,color='#FDE9D8',zorder=.2)
    ax.plot(time,a.CODE,'o-',color=NAVY,lw=1.6,ms=4,zorder=3,label='CODE')
    # NaNs deliberately split this path. The GRG curve never bridges the gap.
    ax.plot(time,a.GRG,'s--',color=AMBER,lw=1.1,ms=7,markerfacecolor='none',
            markeredgewidth=1.4,zorder=4,label='GRG')
    ax.set(xticks=np.arange(1,15,2),xticklabels=[t[:5] for t in a.index[1::2]],
           yticks=[-15,-10,-5,0,5,10,15],ylim=(-18,19),xlim=(-.4,14.4))
    ax.set_ylabel('Relative increment (ns / 30 s)',size=8.6)
    ax.text(5.95,-6,'3 unavailable\nGRG increments',ha='center',va='center',
            fontsize=8.2,color='#7D3C14')
    ax.text(8.65,5,'GFZ and ESA omit E14 that day.',color=SLATE,fontsize=8.6)
    ax.legend(loc='lower left',bbox_to_anchor=(-.006,1.061),borderaxespad=0,
              frameon=False,ncol=2,handlelength=2.6,columnspacing=1.7,
              bbox_transform=ax.transAxes,handletextpad=.55,fontsize=8.6,
              title=None).set_bbox_to_anchor((.696,1.055),transform=ax.transAxes)
    fig.text(left,.546,'Each point uses the ending epoch and subtracts the median increment of 27 peers. GRG lacks 09:12:00 and 09:12:30.',
             fontsize=8.45,color=SLATE)
    panel_title(fig,left,.478,'b','Original clock products')
    panel_title(fig,.566,.478,'c','Fixed broadcast prior removed')
    for pos,prior in zip([left,.566],['raw','frozen']):
        ax=fig.add_axes([pos,.19,.395,.253])
        style(ax)
        ax.set_yscale('log')
        ax.set_xlim(-1,121)
        ax.set_ylim(.014,400)
        ax.set_xticks([0,20,40,60,80,100,120])
        ax.set_xlabel('Time since 14:00 anchor (min)',size=8.5)
        if prior=='raw':
            ax.set_ylabel('Centred phase RMSE (ns)',size=8.6)
        ax.yaxis.set_major_locator(FixedLocator([.02,.1,1,10,100]))
        ax.yaxis.set_major_formatter(FixedFormatter(['0.02','0.1','1','10','100']))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.axhline(.05*1e9/299792458,color=PLUM,ls=(0,(1.0,1.45)),lw=1.1,zorder=1)
        for setting,col in [('ea_adts',NAVY),('H1',TEAL)]:
            for centre in ('CODE','GRG'):
                x=paths[(paths.method==setting)&(paths['product']==centre)&(paths.variant==prior)]
                pivot=x.pivot(index='s_after_anchor',columns='repetition',values='phase_rmse_ns')
                if pivot.shape!=(240,3) or pivot.isna().any().any():
                    raise ValueError('Incomplete error series')
                t=pivot.index.to_numpy()/60
                if centre=='CODE':
                    ax.fill_between(t,pivot.min(axis=1),pivot.max(axis=1),color=col,alpha=.11,lw=0)
                    ax.plot(t,pivot.median(axis=1),color=col,lw=1.45)
                else:
                    ax.plot(t,pivot.median(axis=1),color=AMBER,marker='s',ms=3.7,
                            markevery=(3,14),mec=AMBER,mfc='none',ls='--',lw=.78,mew=1.)
    key1=Line2D([],[],color=NAVY,lw=1.8,label='CODE, Full OMCO')
    key2=Line2D([],[],color=TEAL,lw=1.8,label='CODE, H = 1')
    key3=Line2D([],[],color=AMBER,ls='--',marker='s',ms=4,mfc='none',lw=1,label='GRG, same settings')
    key4=Line2D([],[],color=PLUM,ls=(0,(1.,1.45)),lw=1.1,label='5 cm threshold')
    fig.legend(handles=[key1,key2,key3,key4],bbox_to_anchor=(.518,.101),loc='center',
               frameon=False,ncol=4,fontsize=8.6,handlelength=2.4,columnspacing=1.6)
    fig.text(.032,.054,'Lines show medians of three repetitions. Bands span the CODE repetitions. Both GRG curves nearly coincide with their CODE counterparts.',
             size=8.2,color=SLATE)
    fig.text(.032,.026,'The hold criterion uses 15 consecutive samples per run. These are errors from simulated links, not measurements of satellite clock health.',
             size=8.2,color=SLATE)
    fig.canvas.draw()
    box=fig.bbox
    for text in fig.findobj(mpl.text.Text):
        if not text.get_visible() or not text.get_text():
            continue
        b=text.get_window_extent(fig.canvas.get_renderer())
        if b.x0<-1 or b.x1>box.x1+1 or b.y0<-1 or b.y1>box.y1+1:
            raise ValueError(('Clipped label',text.get_text()))
    folder.mkdir(parents=True,exist_ok=True)
    fig.savefig(folder/'E14_comparison.pdf',metadata={'CreationDate':None,'ModDate':None,
                                                      'Title':'Galileo E14 event-day comparison'})
    fig.savefig(folder/'E14_comparison.png',dpi=300)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,default=HERE/'results')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    draw(a.results,a.out)
