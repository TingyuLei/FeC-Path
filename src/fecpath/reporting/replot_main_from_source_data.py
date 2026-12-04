#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

SURFACES=['Fe100','Fe110','Fe111','Fe211','Fe310']
SURFACE_LABEL={'Fe100':'Fe(100)','Fe110':'Fe(110)','Fe111':'Fe(111)','Fe211':'Fe(211)','Fe310':'Fe(310)'}
FIGURES=[
'MainFig1_GSNMD_FeCPath_framework','MainFig2_facet_carburization_accessibility',
'MainFig3_local_coordination_landscape','MainFig4_migration_network_and_phase_organization',
'MainFig5_shell_geometry_and_Fe_identity','MainFig6_structural_progression_and_CN7']


def _src(root: Path, name: str) -> Path:
    candidates=[root/'main'/'source_tables'/name, root/'source_data'/'main'/name, root/'source_tables'/name]
    for p in candidates:
        if p.is_file(): return p
    raise FileNotFoundError(name)


def _save(fig,out,dpi=600):
    out.parent.mkdir(parents=True,exist_ok=True); fig.savefig(out,dpi=dpi,bbox_inches='tight'); plt.close(fig)


def fig1(root,out):
    protocol=pd.read_csv(_src(root,'MainFig1_GSNMD_protocol.csv')); layers=pd.read_csv(_src(root,'MainFig1_analysis_layers.csv'))
    fig,ax=plt.subplots(figsize=(11.8,5.4),constrained_layout=True); ax.axis('off')
    x0,y0,width=.05,.72,.42
    for _,r in protocol.iterrows():
        xs=x0+width*r.start_ps/6; ws=width*(r.end_ps-r.start_ps)/6
        ax.add_patch(FancyBboxPatch((xs,y0),ws,.13,boxstyle='round,pad=0.008',fill=False,linewidth=1.6)); ax.text(xs+ws/2,y0+.065,str(r.scheduler).replace(' ','\n',1),ha='center',va='center',fontsize=10)
    ax.text(x0+width/6,y0-.055,'Nominal/effective relaxation for captured subsurface C',ha='center',va='top',fontsize=9)
    ax.text(x0+width*4/6,y0-.055,'Active accelerated exploration',ha='center',va='top',fontsize=9); ax.text(x0,.91,'GS-NMD 6-ps production cycle',fontsize=12,fontweight='bold')
    bx,by,bw,bh=.57,.80,.35,.095
    for i,label in enumerate(layers['layer']):
        yy=by-i*.115; ax.add_patch(FancyBboxPatch((bx,yy),bw,bh,boxstyle='round,pad=0.008',fill=False,linewidth=1.3)); ax.text(bx+bw/2,yy+bh/2,label,ha='center',va='center',fontsize=9.5)
        if i<len(layers)-1: ax.add_patch(FancyArrowPatch((bx+bw/2,yy),(bx+bw/2,yy-.025),arrowstyle='-|>',mutation_scale=12,linewidth=1))
    ax.text(bx,.94,'FeC-Path: independent observables',fontsize=12,fontweight='bold'); ax.text(.05,.10,'Key rule: scheduler context, carbon motion, six-Fe geometry, shell CN, Fe identity and quality layers are not interchangeable.',fontsize=10.5)
    _save(fig,out)


def fig2(root,out):
    curves=pd.read_csv(_src(root,'MainFig2_penetration_curves.csv')); rmst=pd.read_csv(_src(root,'MainFig2_RMST.csv'))
    fig,axes=plt.subplots(1,2,figsize=(11.4,4.5),constrained_layout=True)
    for surf in SURFACES:
        g=curves[curves.surface==surf].sort_values('time_ps')
        if len(g): axes[0].plot(g.time_ps,g.replicate_mean,label=SURFACE_LABEL[surf])
    axes[0].set(xlabel='GS-NMD protocol time (ps)',ylabel='Current subsurface carbon fraction',title='Facet-dependent carbon penetration'); axes[0].legend(frameon=False,fontsize=8)
    order={s:i for i,s in enumerate(SURFACES)}; rmst['_o']=rmst.surface.map(order); rmst=rmst.sort_values('_o'); axes[1].bar([SURFACE_LABEL.get(s,s) for s in rmst.surface],rmst.replicate_mean); axes[1].tick_params(axis='x',rotation=20); axes[1].set(ylabel='RMST (ps, GS-NMD protocol time)',title='Relative subsurface accessibility')
    _save(fig,out)


def fig3(root,out):
    states=pd.read_csv(_src(root,'MainFig3_state_space.csv')); reasons=pd.read_csv(_src(root,'MainFig3_non_otp_subtypes.csv'))
    fig,axes=plt.subplots(1,2,figsize=(11.2,4.5),constrained_layout=True)
    states['publication_label']=states['publication_label'].replace({'Non-O/TP':'Non-O/TP type','Unresolved':'Other'})
    order=['O-type','TP-type','Non-O/TP type','Other']; ss=states.set_index('publication_label').reindex(order).reset_index(); axes[0].bar(ss.publication_label,100*ss.fraction); axes[0].set(ylabel='Subsurface frame-carbon (%)',title='Local Fe-C coordination landscape'); axes[0].tick_params(axis='x',rotation=18)
    rr=reasons.sort_values('fraction',ascending=False); axes[1].bar(rr.publication_subtype,100*rr.fraction); axes[1].set(ylabel='Fraction within Non-O/TP type (%)',title='Resolved Non-O/TP type environments'); axes[1].tick_params(axis='x',rotation=18); _save(fig,out)


def fig4(root,out):
    ev=pd.read_csv(_src(root,'MainFig4_event_network.csv')); r=pd.read_csv(_src(root,'MainFig4_phase_onset_ratios.csv'))
    fig,axes=plt.subplots(1,2,figsize=(12,5),constrained_layout=True); ep=ev.sort_values('event_exists_count').tail(8); axes[0].barh(ep.publication_pair,ep.event_exists_count); axes[0].set(xlabel='Event-exists adjacent stable pairs',title='Migration-active stable-state network'); axes[1].bar(r.label,r.relaxation_to_rmsd_rate_ratio); axes[1].axhline(1,linestyle='--',linewidth=1); axes[1].set(ylabel='Relaxation / RMSD onset-rate ratio',title='Drive-relax temporal organization'); axes[1].tick_params(axis='x',rotation=22); _save(fig,out)


def fig5(root,out):
    gw=pd.read_csv(_src(root,'MainFig5_gateway_distribution.csv')); cn6=pd.read_csv(_src(root,'MainFig5_CN6_identity_direction.csv')); cn7=pd.read_csv(_src(root,'MainFig5_CN7_identity.csv')); pr=pd.read_csv(_src(root,'MainFig5_CN7_phase_ratio.csv'))
    fig,axes=plt.subplots(2,2,figsize=(11.8,8.4),constrained_layout=True); gww=gw.sort_values('event_count',ascending=False); axes[0,0].bar(gww.geometric_gateway_family,100*gww.fraction); axes[0,0].set(ylabel='O<->TP events (%)',title='Gateway geometry')
    identities=sorted(cn6.identity_family.unique()); x=np.arange(len(identities));
    for i,state in enumerate(['O_TO_TP','TP_TO_O']):
        g=cn6[cn6.state_pair==state].set_index('identity_family').reindex(identities,fill_value=0); total=g.event_count.sum(); axes[0,1].bar(x+(i-.5)*.35,100*g.event_count/total,width=.35,label=state.replace('_TO_',' -> '))
    axes[0,1].set_xticks(x,identities,rotation=25); axes[0,1].set(ylabel='CN6-first events within direction (%)',title='CN6 identity is direction-dependent'); axes[0,1].legend(frameon=False,fontsize=8)
    c7=cn7.sort_values('event_count',ascending=False); axes[1,0].bar(c7.identity_family,100*c7.fraction); axes[1,0].set(ylabel='O<->TP CN7-first events (%)',title='CN7 Fe-neighbor identity'); axes[1,0].tick_params(axis='x',rotation=25)
    axes[1,1].bar(pr.label,pr.relaxation_to_rmsd_rate_ratio); axes[1,1].axhline(1,linestyle='--',linewidth=1); axes[1,1].set(ylabel='Relaxation / RMSD onset-rate ratio',title='CN7 identity-specific phase response'); axes[1,1].tick_params(axis='x',rotation=18); _save(fig,out)


def fig6(root,out):
    prog=pd.read_csv(_src(root,'MainFig6_shape_progression.csv')); tp7=pd.read_csv(_src(root,'MainFig6_TP_CN7_physicality.csv')); life=pd.read_csv(_src(root,'MainFig6_TP_CN7_persistence.csv'))
    fig,axes=plt.subplots(1,3,figsize=(14.5,4.5),constrained_layout=True); axes[0].errorbar(prog.lambda_otp,prog.offpath_rms,fmt='o')
    for _,r in prog.iterrows(): axes[0].annotate(r.label,(r.lambda_otp,r.offpath_rms),xytext=(4,4),textcoords='offset points',fontsize=8)
    axes[0].set(xlabel='Project-specific lambda_OTP',ylabel='Off-path RMS',title='O-to-TP structural organization')
    if len(tp7):
        r=tp7.iloc[0]; axes[1].bar(['<=2.8 A','<=3.0 A','<=3.2 A'],[100*r.candidate_outer_le_2p8A_fraction,100*r.candidate_outer_le_3p0A_fraction,100*r.candidate_outer_le_3p2A_fraction]); axes[1].set(ylabel='TP-CN7 frames (%)',title='CN7 shell physicality'); axes[1].set_ylim(0,105)
    if len(life):
        r=life.iloc[0]; axes[2].bar(['Median','P90','P99'],[r.median_duration_ps,r.p90_duration_ps,r.p99_duration_ps]); axes[2].set(ylabel='GS-NMD protocol-time persistence (ps)',title='TP-CN7 is compact but transient')
    _save(fig,out)

PLOTTERS={FIGURES[0]:fig1,FIGURES[1]:fig2,FIGURES[2]:fig3,FIGURES[3]:fig4,FIGURES[4]:fig5,FIGURES[5]:fig6}


def main():
    ap=argparse.ArgumentParser(description='Replot FeC-Path main paper figures from exported source-data CSV files.'); ap.add_argument('--source-root',default='.'); ap.add_argument('--figure',default='ALL',choices=['ALL']+FIGURES); ap.add_argument('--outdir',default='replotted_main_png'); args=ap.parse_args(); root=Path(args.source_root).resolve(); outdir=Path(args.outdir).resolve(); outdir.mkdir(parents=True,exist_ok=True); figs=FIGURES if args.figure=='ALL' else [args.figure]
    for f in figs:
        out=outdir/f'{f}.png'; PLOTTERS[f](root,out); print(f'[replot-main] wrote {out}')

if __name__=='__main__': main()
