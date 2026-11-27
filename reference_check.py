"""Independent Python cross-check and dashboard preview; not MATLAB execution."""
import argparse
from pathlib import Path
import numpy as np

A = np.exp(2j*np.pi/3)
T = np.array([[1,1,1],[1,A**2,A],[1,A,A**2]], complex)
ZS = np.array([.04+.22j,.015+.12j,.015+.12j])
ZL = np.array([.12+.65j,.04+.35j,.04+.35j])
IBASE = 100e6/(np.sqrt(3)*220e3)/1000
TYPES = ('AG','BC','BCG','ABC')
C = {'AG': np.array([[1],[0],[0]]), 'BC': np.array([[0],[1],[-1]]),
     'BCG': np.array([[0,0],[1,0],[0,1]]), 'ABC': np.eye(3)}


def seq_solution(kind, x, rf, zs=ZS, zl=ZL, e=1):
    z0,z1,z2 = zs+x*zl
    if kind == 'AG':
        q=e/(z0+z1+z2+3*rf); return np.array([q,q,q])
    if kind == 'BC':
        q=e/(z1+z2+rf); return np.array([0,q,-q])
    if kind == 'BCG':
        g=z0+3*rf; q=e/(z1+z2*g/(z2+g))
        return np.array([-q*z2/(z2+g),q,-q*g/(z2+g)])
    if kind == 'ABC':
        return np.array([0,e/(z1+rf),0])
    raise ValueError(kind)


def phase_solution(kind,x,rf,zs=ZS,zl=ZL,e=1):
    c=C[kind]; z=T@np.diag(zs+x*zl)@np.linalg.inv(T)
    r=rf*(np.ones((2,2)) if kind=='BCG' else np.eye(c.shape[1]))
    vo=T@np.array([0,e,0]); ib=np.linalg.solve(c.T@z@c+r,c.T@vo)
    i=c@ib; v=vo-z@i
    return np.linalg.solve(T,i), np.max(np.abs(c.T@v-r@ib))


def zapp(x,rf):
    i=seq_solution('AG',x,rf)
    vr=T@(np.array([0,1,0])-ZS*i)
    ia=T@i; k0=(ZL[0]-ZL[1])/(3*ZL[1])
    return vr[0]/(ia[0]+k0*sum(ia))


def check():
    count=0; err=0.; residual=0.
    configs=[(ZS,ZL,1),(np.array([.08+.32j,.02+.16j,.03+.19j]),
                        np.array([.15+.71j,.06+.39j,.04+.33j]),1.04*np.exp(.1j))]
    for zs,zl,e in configs:
        for x in np.linspace(0,1,21):
            for rf in np.linspace(0,.3,16):
                for kind in TYPES:
                    a,b=phase_solution(kind,x,rf,zs,zl,e)
                    err=max(err,float(np.max(np.abs(a-seq_solution(kind,x,rf,zs,zl,e)))))
                    residual=max(residual,float(b)); count+=1
    assert err<1e-9 and residual<1e-9
    for x in np.linspace(0,1,101):
        assert abs(zapp(x,0)-x*ZL[1])<1e-10
        center=.4*ZL[1]
        assert (abs(zapp(x,0)-center)<=abs(center)+1e-10)==(x<=.8+1e-10)
    print(f'PASS: {count} fault cases; max sequence difference {err:.2e} pu; max boundary residual {residual:.2e} pu; 101 bolted relay points.')


def preview(path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Circle
    x,rf=.65,.02
    seq=np.array([seq_solution(k,x,rf)*IBASE for k in TYPES]); phase=seq@T.T
    positions=np.linspace(0,1,101); resistances=np.linspace(0,.15,61)
    z=np.array([[zapp(p,r) for p in positions] for r in resistances]); center=.4*ZL[1]
    pickup=np.abs(z-center)<=abs(center)+1e-10
    fig,axs=plt.subplots(2,3,figsize=(16,9),facecolor='#0a1322')
    fig.subplots_adjust(left=.065,right=.96,bottom=.13,top=.77,wspace=.32,hspace=.42)
    fg='#d6e3f2'; muted='#95acc6'; colors=['#56b8f4','#ffb357','#58e0bc']; bg='#111f32'
    for ax in axs.flat:
        ax.set_facecolor(bg); ax.tick_params(colors=muted,labelsize=9)
        for spine in ax.spines.values(): spine.set_color('#2b435b')
        ax.grid(alpha=.16,color=muted); ax.set_axisbelow(True)
        ax.xaxis.label.set_color(muted); ax.yaxis.label.set_color(muted)
    def title(ax,t): ax.set_title(t,loc='left',color=fg,fontsize=12,fontweight='bold',pad=12)
    def legend(ax,**kw):
        lg=ax.legend(facecolor=bg,edgecolor='#2b435b',labelcolor=fg,fontsize=8,**kw)
        return lg
    fig.text(.065,.94,'GRIDGUARD',fontsize=30,color='white',fontweight='bold')
    fig.text(.065,.895,'TRANSMISSION LINE FAULT & DISTANCE PROTECTION LAB',fontsize=12,color='#58e0bc',fontweight='bold')
    fig.text(.065,.845,'220 kV  /  100 MVA  /  50 Hz     •     Example: 65% line distance, Rf = 0.02 pu     •     Zone 1: 80%',fontsize=12,color=fg)
    fig.text(.96,.94,'REFERENCE MODEL',ha='right',color='#ffb357',fontsize=11,fontweight='bold')
    fig.text(.96,.905,'Independent Python calculation',ha='right',color=muted,fontsize=10)
    xp=np.arange(4)
    for j,c in enumerate(colors):
        axs[0,0].bar(xp+(j-1)*.23,np.abs(phase[:,j]),.22,color=c,label='ABC'[j]);
        axs[0,1].bar(xp+(j-1)*.23,np.abs(seq[:,j]),.22,color=c,label=['I₀','I₁','I₂'][j])
    for ax in axs[0,:2]:
        ax.set_xticks(xp,TYPES); ax.set_ylabel('RMS current (kA)'); ax.set_ylim(0,ax.get_ylim()[1]*1.18); legend(ax,ncol=3,loc='upper right')
    title(axs[0,0],'01  /  Phase fault currents'); title(axs[0,1],'02  /  Sequence signature')
    t=np.linspace(0,.06,601); w=np.sqrt(2)*np.real(phase[0,:,None]*np.exp(2j*np.pi*50*t))
    for j,c in enumerate(colors): axs[0,2].plot(t*1000,w[j],color=c,label='ABC'[j],lw=1.7)
    axs[0,2].set(xlabel='Time (ms)',ylabel='Instantaneous kA'); title(axs[0,2],'03  /  AG current waveform'); legend(axs[0,2],ncol=3)
    for k,c in zip(TYPES,colors+['#bd9aff']):
        axs[1,0].plot(positions*100,[max(abs(T@seq_solution(k,p,rf)))*IBASE for p in positions],label=k,color=c,lw=2)
    axs[1,0].set(xlabel='Fault location (%)',ylabel='Maximum phase RMS kA'); title(axs[1,0],'04  /  Location sensitivity'); legend(axs[1,0],ncol=2)
    ax=axs[1,1]; ax.add_patch(Circle((center.real,center.imag),abs(center),edgecolor='#c8dbf0',facecolor='#1c403e',alpha=.8,ls='--',lw=1.4,label='80% mho zone'))
    for r,c in zip([0,.02,.1],colors):
        v=np.array([zapp(p,r) for p in positions]); ax.plot(v.real,v.imag,color=c,lw=2,label=f'Rf={r:g} pu')
    v=zapp(x,rf); ax.scatter(v.real,v.imag,c='white',s=38,zorder=5,edgecolors=bg)
    ax.set(xlabel='R (pu)',ylabel='X (pu)',aspect='equal'); ax.set_adjustable('datalim'); title(ax,'05  /  AG relay R-X locus'); legend(ax,loc='upper left')
    ax=axs[1,2]; ax.grid(False); ax.imshow(pickup,origin='lower',aspect='auto',extent=[0,100,0,.15],cmap=ListedColormap(['#29384d','#1c9b83']),interpolation='nearest',vmin=0,vmax=1)
    ax.axvline(80,color='white',ls='--',lw=1.5,label='Nominal 80% reach'); ax.scatter(65,.02,edgecolor='#0a1322',color='white',s=38)
    ax.set(xlabel='Fault location (%)',ylabel='Fault resistance (pu)'); title(ax,'06  /  Ideal mho pickup map'); legend(ax,loc='upper right')
    fig.text(.065,.035,'AG: phase A-ground   •   BC: phase B-C   •   BCG: phases B/C-ground   •   ABC: balanced three-phase',color=muted,fontsize=10)
    fig.text(.96,.035,'Green = inside mho circle   |   Illustrative steady-state model, not field protection settings',ha='right',color=muted,fontsize=9)
    fig.savefig(path,dpi=150,facecolor=fig.get_facecolor()); plt.close(fig)

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('--preview',type=Path)
    args=parser.parse_args(); check()
    if args.preview: preview(args.preview)
