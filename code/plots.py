"""Publication figures from the archived policy accounts and exact bounds."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from pathlib import Path
import argparse
import csv
import math
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter, MultipleLocator

INK = '#202020'
TEAL = '#087671'
DARK = '#193c56'
RUST = '#a34523'
GOLD = '#e0b85d'
GRAY = '#778a94'
LIGHT = '#e9eff1'
GRID = '#dbe3e6'
META = dict(Creator=None, Producer=None, CreationDate=None, ModDate=None)
mpl.rcParams.update({
    'font.family': 'STIXGeneral', 'font.size': 9.5, 'mathtext.fontset': 'stix',
    'axes.labelsize': 9.5, 'axes.titlesize': 10,
    'axes.titleweight': 'normal', 'axes.titlelocation': 'left',
    'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK, 'ytick.color': INK,
    'axes.edgecolor': GRAY, 'axes.linewidth': .6,
    'xtick.labelsize': 9.2, 'ytick.labelsize': 9.2,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.unicode_minus': True, 'savefig.facecolor': 'white',
    'legend.frameon': False, 'legend.fontsize': 9,
})


def read(path):
    with open(path, encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def num(row, key):
    return float(row[key])


def total(rows, key):
    return sum(num(r, key) for r in rows)


def clean(ax, direction='x'):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(axis='x' if direction=='x' else 'y',length=3, width=.6)
    ax.set_axisbelow(True)
    ax.grid(axis=direction, color=GRID, lw=.5)


def title(ax, letter, text):
    ax.set_title(r'$\mathbf{(' + letter + r')}$  ' + text.replace('$', r'\$'), pad=9)


def save(fig, out, stem):
    for item in fig.findobj(mpl.text.Text):
        if item.get_fontsize() < 9:
            item.set_fontsize(9)
    fig.savefig(out / f'{stem}.pdf', metadata=META)
    fig.savefig(out / f'{stem}.png', dpi=350, metadata={'Software': None})
    plt.close(fig)


def base_caps(policies):
    return [r for r in read(policies / 'country_caps.csv')
            if r['rule'] == 'local' and r['assignment'] == 'flexible'
            and num(r, 'low') == .18 and num(r, 'high') == .27
            and num(r, 'share') == 1]


def figure1(data, out, policies):
    inc = read(data / 'incidence.csv')
    sites = read(data / 'sites.csv')
    five = read(data / 'five_sites.csv')
    ordered = sorted(inc, key=lambda r: (-num(r, 'base_paid_loss'), r['country']))
    fig = plt.figure(figsize=(6.0, 6.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.10], height_ratios=[.85, 1.85],
                          left=.16, right=.975, bottom=.11, top=.92,
                          wspace=.92, hspace=.50)
    ax = fig.add_subplot(gs[:, 0])
    y = np.arange(len(ordered))
    loss = np.array([num(r, 'base_paid_loss') for r in ordered])
    recover = np.array([num(r, 'restored') for r in ordered])
    changed = np.array([num(r, 'remained') for r in ordered])
    unchanged = loss - np.array([num(r, 'switched') for r in ordered])
    assert np.array_equal(loss, unchanged + changed + recover)
    ax.barh(y, unchanged, color=DARK, height=.64)
    ax.barh(y, changed, left=unchanged, color=GOLD, height=.64)
    ax.barh(y, recover, left=unchanged+changed, color=TEAL, height=.64)
    for yi, n in zip(y, loss):
        ax.text(n + 39, yi, f'{int(n):,}', va='center', fontsize=8.2)
    ax.set_yticks(y, [r['country'] for r in ordered], fontsize=8.2)
    ax.invert_yaxis(); ax.set_xlim(0, 1980)
    ax.set_xticks([0, 500, 1000, 1500]); ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: f'{v:,.0f}'))
    ax.set_xlabel('Land units')
    ax.tick_params(axis='y', length=0)
    clean(ax); ax.spines['left'].set_visible(False)
    title(ax, 'a', 'Initially paid losses')

    ax = fig.add_subplot(gs[0, 1])
    paid = int(total(inc, 'base_paid_loss'))
    counts = [paid-int(total(inc, 'switched')), int(total(inc, 'remained')), int(total(inc, 'restored'))]
    assert paid == sum(counts)
    colors = [DARK, GOLD, TEAL]
    left = 0
    for n, c in zip(counts, colors):
        ax.barh(.78, n / paid * 100, left=left, height=.25, color=c)
        left += n / paid * 100
    ax.text(0, 1.08, f'{paid:,} units', fontsize=10.4, weight='bold')
    for j, (n, c, label) in enumerate(zip(counts, colors,
                    ['Same land use', 'Changed, still below', 'At or above reference'])):
        yy = .40 - j * .24
        ax.scatter(1, yy, marker='s', s=32, color=c, clip_on=False)
        ax.text(6, yy, label, va='center', fontsize=8.4)
        ax.text(101, yy, f'{n:,}', va='center', ha='right', fontsize=9.0, weight='bold')
    ax.set_xlim(0, 103); ax.set_ylim(-.20, 1.13); ax.axis('off')
    title(ax, 'b', 'Same rates and supplements')

    ax = fig.add_subplot(gs[1, 1])
    policies = [
        ('Original\nposted offer', inc, 'base_loss', 'base_loss_min', 'base_loss_max', GRAY),
        ('Eligibility rule\nunchanged rates', inc, 'local_loss', 'local_loss_min', 'local_loss_max', TEAL),
        ('Regional pair\n21 supplements', [r for r in sites if r['rule']=='local' and r['assignment']=='fixed'], 'loss','low','high', TEAL),
        ('Original, flexible\n19 supplements', [r for r in sites if r['rule']=='original' and r['assignment']=='flexible'], 'loss','low','high', GRAY),
        ('Flexible pair\n19 supplements', [r for r in sites if r['rule']=='local' and r['assignment']=='flexible' and r['K']=='19'], 'loss','low','high', DARK),
        ('Flexible pair\n20 supplements', [r for r in sites if r['rule']=='local' and r['assignment']=='flexible' and r['K']=='20'], 'loss','low','high', RUST),
        ('Five rates\n19 supplements', five, 'loss','low','high', GOLD)]
    for yy, (_, rows, mid, lo, hi, color) in enumerate(policies):
        a, b, m = total(rows, lo), total(rows, hi), total(rows, mid)
        ax.plot([a,b],[yy,yy], color=color, lw=2.2, solid_capstyle='round')
        ax.scatter(m, yy, color=color, s=30, ec='white', lw=.7, zorder=3)
        ax.text(m, yy-.18, f'{int(m):,}', color=INK, ha='center', fontsize=8.9, weight='bold')
    ax.set_yticks(range(len(policies)), [r[0] for r in policies], fontsize=8.2)
    ax.set_ylim(6.55,-.65); ax.set_xlim(27850,29440)
    ax.set_xticks([28000,28500,29000]); ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p: f'{v:,.0f}'))
    ax.set_xlabel('Units below reference\nbiodiversity', labelpad=6)
    ax.tick_params(axis='y', length=0)
    clean(ax); ax.spines['left'].set_visible(False)
    title(ax, 'c', 'Losses across policies')
    save(fig, out, 'Figure1')


def figure2(data, out, policies):
    cap = base_caps(policies)
    cap.sort(key=lambda r: num(r, 'deficit') / num(r, 'cap'), reverse=True)
    finance = [r for r in read(data/'financing.csv') if r['rule']=='local']
    fig = plt.figure(figsize=(6.0, 6.1))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.2], height_ratios=[1, 1],
                          left=.16, right=.97, bottom=.18, top=.92, wspace=.92, hspace=.65)
    ax = fig.add_subplot(gs[:,0])
    vals = [100*num(r,'deficit')/num(r,'cap') for r in cap]
    ax.barh(range(23), vals, color=[RUST if r['infeasible_cap']=='1' else TEAL for r in cap], height=.64)
    ax.axvline(0,color=INK,lw=.7)
    for yy,r,v in zip(range(23),cap,vals):
        if abs(v)<.5:
            ax.text(1.7,yy,f'{v:.3f}%'.replace('-', '−') if v else '0%',va='center',fontsize=9)
        else:
            ax.text(v + (1.7 if v>=0 else -1.7), yy,
                    f'{v:.2f}%' if 0 < v < 1 else f'{v:.1f}%'.replace('-', '−'),
                    va='center', ha='left' if v>=0 else 'right',
                    color=INK, fontsize=8)
    ax.set_yticks(range(23),[r['country'] for r in cap], fontsize=8.2)
    ax.invert_yaxis(); ax.set_xlim(-85,73); ax.set_xticks([-60,-30,0,30,60])
    ax.set_xlabel('Outlay minus national ceiling\n(% of ceiling)')
    ax.tick_params(axis='y',length=0); clean(ax); ax.spines['left'].set_visible(False)
    title(ax,'a','National budget positions')

    ax = fig.add_subplot(gs[0,1])
    pos = sorted([r for r in cap if r['infeasible_cap']=='1'], key=lambda r:num(r,'deficit'),reverse=True)
    v = [num(r,'deficit')/1e6 for r in pos]
    ax.barh(range(5),v,color=RUST,height=.55)
    for yy,n in enumerate(v): ax.text(n+.35,yy,f'{n:.3f}',va='center',fontsize=8.9)
    ax.set_yticks(range(5),[r['country'] for r in pos]); ax.invert_yaxis()
    ax.set_xlim(0,24); ax.set_xticks([0,10,20]); ax.set_xlabel('Extra financing ($ million)')
    ax.tick_params(axis='y',length=0);clean(ax);ax.spines['left'].set_visible(False)
    title(ax,'b','National shortfalls')

    ax = fig.add_subplot(gs[1,1])
    labels=['Regional, K = 21\nD exceeds S','Flexible, K = 19\nD/S = 2.057%','Flexible, K = 20\nD/S = 0.570%']
    for yy,r in enumerate(finance):
        d,s=num(r,'D_inf')/1e6,num(r,'S_sup')/1e6
        ax.plot([d,s],[yy,yy], color=GRAY,lw=1)
        ax.scatter(d,yy,s=39,color=RUST,zorder=3)
        ax.scatter(s,yy,s=35,color=TEAL,marker='D',zorder=3)
        ax.text(d,yy-.17,f'{d:,.1f}',ha='center',color=RUST,fontsize=8.4)
        ax.text(s,yy+.29,f'{s:,.1f}',ha='center',color=TEAL,fontsize=8.4)
    ax.set_xscale('log');ax.minorticks_off();ax.set_xlim(15,10000);ax.set_ylim(2.65,-.6)
    ax.set_xticks([25,100,500,5000],['25','100','500','5,000'])
    ax.set_yticks(range(3),labels,fontsize=8.4)
    ax.set_xlabel('$ million (log scale)');ax.tick_params(axis='y',length=0)
    clean(ax);ax.spines['left'].set_visible(False)
    title(ax,'c','Financing and balances')
    ax.legend(handles=[Line2D([],[],marker='o',ls='',color=RUST,label='Shortfalls (D)'),
                       Line2D([],[],marker='D',ls='',color=TEAL,label='Unused balances (S)')],
              loc='upper left',bbox_to_anchor=(-.18,-.34),borderaxespad=0,fontsize=8.4)
    save(fig,out,'Figure2')


def figure3(data,out,policies):
    rows=sorted([r for r in read(data/'sites.csv') if r['country']=='Italy' and r['rule']=='local' and r['assignment']=='flexible'],key=lambda r:int(r['K']))
    accounts=sorted(read(data/'italy_accounts.csv'),key=lambda r:int(r['K']))
    trans=read(data/'italy_transitions.csv')
    cap=next(num(r,'cap') for r in base_caps(policies) if r['country']=='Italy')/1e6
    fig=plt.figure(figsize=(6.0,5.95))
    ax=fig.add_axes([.12,.62,.34,.30]); x=np.arange(2)
    w=np.array([num(r,'W')/1e6 for r in accounts])
    ax.bar(x,w-cap,color=[DARK,RUST],width=.48,zorder=2)

    for xx,value in zip(x,w):
        ax.text(xx,value-cap+2,f'{value-cap:.3f}',ha='center',va='bottom',fontsize=9.5)
    ax.set_xticks(x,['K = 19\nClimate only','K = 20\nBoth payments'],fontsize=9)
    ax.set_ylim(0,86);ax.set_xlim(-.60,1.60);ax.set_yticks([0,20,40,60,80])
    ax.set_ylabel('Annual shortfall ($ million)')
    clean(ax,'y');title(ax,'a','Exposure above the ceiling')
    fig.text(.29,.50,f'Italian ceiling   ${cap:.3f} million',ha='center',fontsize=9)
    ax=fig.add_axes([.65,.62,.325,.30])
    for yy,r,col in zip([1,0],rows,[DARK,RUST]):
        lo,mid,hi=[num(r,k) for k in ('low','loss','high')]
        ax.plot([lo,hi],[yy,yy],color=col,lw=1.6,marker='|',markersize=6)
        ax.scatter(mid,yy,s=28,ec='white',lw=.6,color=col,zorder=3)
        ax.text(mid,yy+.20,f'{mid:,.0f}',ha='center',fontsize=9.5)
        for val in (lo,hi):ax.text(val,yy-.20,f'{val:,.0f}',ha='center',fontsize=9)
    ax.set_yticks([1,0],['19','20']);ax.set_ylabel('Program-wide K')
    ax.set_xlim(1670,2130);ax.set_ylim(-.5,1.55);ax.set_xticks([1700,1900,2100])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:,.0f}'))
    ax.set_xlabel('Units below reference\nbiodiversity')
    clean(ax);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    title(ax,'b','Local biodiversity losses')
    ax=fig.add_axes([.51,.13,.465,.26])
    keys=[('2','5'),('2','0'),('2','4'),('2','9')]
    records=[next(r for r in trans if (r['start'],r['end'])==k) for k in keys]
    other=[r for r in trans if (r['start'],r['end']) not in keys]
    records.append({k:sum(num(r,k) for r in other) for k in ['units','new_losses','recoveries']})
    labels=['Forestry expansion to agricultural\nexpansion with rainfed intensification',
            'Forestry expansion to\nreference management',
            'Forestry expansion to agricultural\nexpansion with current practices',
            'Forestry expansion to rainfed intensification\nwithin existing agricultural area',
            'Other scenario changes']
    for yy,r in enumerate(records):
        n=num(r,'units');new=num(r,'new_losses');rec=num(r,'recoveries');rest=n-new-rec
        left=0
        for val,col in [(new,RUST),(rec,TEAL),(rest,GRAY)]:
            ax.barh(yy,val,left=left,color=col,height=.60);left+=val
        ax.text(n+3,yy,f'{int(n)}  ({int(new)} new)',va='center',fontsize=9.2)
    ax.set_yticks(range(5),labels,fontsize=9);ax.invert_yaxis();ax.set_xlim(0,310)
    ax.set_xticks([0,50,100,150,200]);ax.set_xlabel('Land units changing scenario')
    clean(ax);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
    fig.text(.12,.445,r'$\mathbf{(c)}$  Canonical choices on the 351 units that switch scenarios',fontsize=10)
    fig.legend(handles=[Patch(color=RUST,label='New local loss'),Patch(color=TEAL,label='Recovery'),Patch(color=GRAY,label='Other change')],
               ncol=3,loc='center',bbox_to_anchor=(.54,.025),fontsize=9,handlelength=1, columnspacing=1.4)
    save(fig,out,'Figure3')


def figure4(data,out,policies):
    totals={v['offer']:v for v in read(data/'portfolio_total.csv')}
    examples=[totals[k] for k in ('Count2','Count3','Budget4','Five')]
    budgets=[25,10,9,8.31,8.308]
    need=[2,3,4,4,5]
    for b,m in zip(budgets,need):
        assert float(totals['Five' if m==5 else 'Budget'+str(m)]['D'])<b*1e6
    fig=plt.figure(figsize=(6,5.25))
    ax=fig.add_axes([.11,.57,.34,.335])
    vals=[int(v['over']) for v in examples]
    assert vals==[4,3,2,1]
    ax.bar(range(2,6),vals,width=.56,color=DARK)
    ax.set_xticks(range(2,6))
    ax.set_yticks(range(5))
    ax.set_ylim(0,4.55)
    ax.set_xlabel('Distinct climate rates')
    ax.set_ylabel('Countries over ceiling')
    clean(ax,'y');title(ax,'a','Fewest countries in deficit')
    ax=fig.add_axes([.65,.57,.315,.335])
    ax.barh(range(5),need,height=.55,color=TEAL)
    ax.set_yticks(range(5),['25','10','9','8.310','8.308'])
    ax.invert_yaxis();ax.set_xticks(range(6));ax.set_xlim(0,5.4)
    ax.set_xlabel('Minimum number of rates');ax.set_ylabel('Limit on D ($ million)')
    clean(ax);title(ax,'b','Rates for each budget')
    ax=fig.add_axes([.21,.12,.74,.28])
    ranges=[(0,.181),(.181,.18475),(.18475,.26),(.26,.270021),(.270021,None)]
    labels=['[0, 0.181)','(0.181, 0.18475)','(0.18475, 0.26)','(0.26, 0.270021)','(0.270021, ∞)']
    for y,((l,h),lab) in enumerate(zip(ranges,labels)):
        ax.plot([l,.334 if h is None else h],[y,y],lw=1.8,color=DARK,solid_capstyle='butt')
        ax.plot(l,y,'o',mfc=DARK if l==0 else 'white',mec=DARK,ms=2.65,clip_on=False)
        if h is not None:ax.plot(h,y,'o',mec=DARK,mfc='white',ms=2.65)
        else:ax.plot(.334,y,'>',color=DARK,ms=4)
        ax.text(.198 if y<2 else .16,y,lab,ha='left' if y<2 else 'right',va='center',fontsize=9)
    ax.set_yticks(range(5),['Italy','Belgium','Greece','Slovenia','Latvia'])
    ax.set_ylim(4.5,-.5);ax.set_xlim(-.002,.345)
    ax.set_xticks([0,.05,.1,.15,.2,.25,.3])
    ax.set_xlabel('Climate rate (annual dollars per climate index unit)')
    clean(ax);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    title(ax,'c','Necessary ranges for staying within each national ceiling')
    save(fig,out,'Figure4')


def figure5(data,out,policies):
    rows=[r for r in read(policies/'frontier.csv') if r['rule']=='local'
          and num(r,'low')==.18 and num(r,'high')==.27 and r['assignment']=='flexible' and r['objective']=='raise']
    shares=sorted({num(r,'share') for r in rows})
    a=[min(num(r,'infimum') for r in rows if num(r,'share')==s and r['K']=='19')/1e6 for s in shares]
    b=[min(num(r,'infimum') for r in rows if num(r,'share')==s)/1e6 for s in shares]
    fig=plt.figure(figsize=(6,4.9))
    ax=fig.add_axes([.17,.62,.78,.28])
    ix=[i for i,s in enumerate(shares) if s>=.99]
    for vals,col,marker,label in [(a,DARK,'o','K = 19'),(b,RUST,'D','Any K')]:
        # Retention is categorical. Concentric symbols denote coincident values.
        ax.scatter(range(len(ix)),[vals[i] for i in ix],s=56 if vals is a else 18,marker=marker,
                   edgecolors=col,facecolors='none' if vals is a else col,zorder=3,label=label)
    ax.set_ylim(-8,115);ax.set_yticks([0,25,50,75,100])
    ax.set_xticks(range(len(ix)),[f'{100*shares[i]:g}' for i in ix])
    ax.set_xlim(-.26,len(ix)-.72)
    ax.set_xlabel('Earlier gains retained (%)');clean(ax,'y')
    ax.set_ylabel('Shortfall ($ million)')
    ax.legend(loc='upper right',bbox_to_anchor=(1,1.37),ncol=2,handletextpad=.3,columnspacing=1.1)
    title(ax,'a','Financing at selected retention levels')
    ax=fig.add_axes([.17,.115,.78,.30]);critical=read(data/'critical.csv')
    countries=['Belgium','Netherlands','Latvia','Italy','Greece']
    for yy,c in enumerate(countries):
        val=100*max(num(r,'max_share') for r in critical if r['country']==c)
        ax.hlines(yy,94,val,color=LIGHT,lw=8)
        ax.scatter(val,yy,s=35,color=RUST,zorder=3)
        ax.annotate(f'{val:.4f}%',(val,yy),xytext=(7,0),textcoords='offset points',va='center',fontsize=9)
    ax.set_yticks(range(5),countries);ax.set_ylim(4.45,-.5);ax.set_xlim(93.7,100.9)
    ax.set_xticks([94,95,96,97,98,99,100]);ax.set_xlabel('Highest share within the national ceiling (%)')
    clean(ax);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    title(ax,'b','National affordability thresholds')
    save(fig,out,'Figure5')


def figure_s1(data,out,policies):
    rows=[r for r in read(data/'prices_pairs.csv') if r['group']=='free']
    lows=sorted({num(r,'low') for r in rows});highs=sorted({num(r,'high') for r in rows})
    cmap=LinearSegmentedColormap.from_list('climate',['#eef5f4','#93c1bd',TEAL,DARK])
    fig,axes=plt.subplots(1,2,figsize=(6.0,4.1))
    fig.subplots_adjust(left=.11,right=.98,top=.85,bottom=.23,wspace=.27)
    for ax,key,letter,name in zip(axes,['deficits','extra'],['a','b'],['Countries above ceilings','Extra financing ($ million)']):
        arr=np.full((len(lows),len(highs)),np.nan)
        for r in rows:
            if r['feasible']=='1':arr[lows.index(num(r,'low')),highs.index(num(r,'high'))]=num(r,key)/(1e6 if key=='extra' else 1)
        vmax=float(np.nanmax(arr))
        ax.set_facecolor('#f0f2f3')
        ax.pcolormesh(np.arange(len(highs)+1)-.5,np.arange(len(lows)+1)-.5,np.ma.masked_invalid(arr),cmap=cmap,vmin=0,vmax=vmax,edgecolors='white',lw=.5)
        ax.invert_yaxis()
        for i in range(len(lows)):
            for j in range(len(highs)):
                val=arr[i,j]
                label='×' if math.isnan(val) else (f'{int(val)}' if key=='deficits' else f'{val:.0f}')
                ax.text(j,i,label,ha='center',va='center',fontsize=7.6,color='white' if val>vmax*.59 else INK)
        ax.set_xticks(range(len(highs)),[f'{x:.3f}' for x in highs],rotation=60,ha='right',fontsize=8)
        ax.set_yticks(range(len(lows)),[f'{x:.3f}' for x in lows],fontsize=8)
        ax.set_xticks(np.arange(-.5,len(highs),1),minor=True);ax.set_yticks(np.arange(-.5,len(lows),1),minor=True)
        ax.grid(which='minor',color='white',lw=1);ax.tick_params(which='both',length=0)
        for sp in ax.spines.values():sp.set_visible(False)
        i,j=lows.index(.18),highs.index(.27)
        ax.add_patch(Rectangle((j-.48,i-.48),.96,.96,fill=False,ec=INK,lw=1.2))
        title(ax,letter,name);ax.set_xlabel('Higher climate rate')
    axes[0].set_ylabel('Lower climate rate')
    fig.text(.54,.035,'×  Infeasible outcome requirements      Outlined cells show the initial pair',ha='center',fontsize=9)
    save(fig,out,'FigureS1')


def make(data,out,policies=None):
    out.mkdir(parents=True,exist_ok=True)
    policies=policies or data.parent/'safeguards'
    for fun in [figure1,figure2,figure3,figure4,figure5,figure_s1]:fun(data,out,policies)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path,help='Directory containing the experiment CSV files')
    parser.add_argument('output',type=Path)
    parser.add_argument('--policies',type=Path,help='Directory containing the national policy and frontier CSV files')
    args=parser.parse_args();make(args.data,args.output,args.policies)
