from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

from ..provenance import sha256_file, write_json
from ..science import VERSION

SURFACES = ["Fe100", "Fe110", "Fe111", "Fe211", "Fe310"]
SURFACE_LABEL = {"Fe100":"Fe(100)","Fe110":"Fe(110)","Fe111":"Fe(111)","Fe211":"Fe(211)","Fe310":"Fe(310)"}


def _read(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, low_memory=False)


def _save(fig, root: Path, stem: str, dpi: int) -> Path:
    path = root / f"{stem}.png"
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return path


def _manifest(root: Path, figure_id: str, png: Path, source_tables: list[str], caption: str, notes: str) -> dict[str, Any]:
    payload = {
        "figure_id": figure_id,
        "category": "main",
        "software_version": VERSION,
        "format": "png",
        "png_file": png.name,
        "png_sha256": sha256_file(png),
        "png_size_bytes": int(png.stat().st_size),
        "source_tables": source_tables,
        "caption": caption,
        "plot_notes": notes,
    }
    write_json(root / "figure_manifests" / f"{figure_id}.json", payload)
    return payload


def _ratio_table(cycle: pd.DataFrame) -> pd.DataFrame:
    ratio = cycle[cycle["phase"] == "RELAXATION_TO_RMSD_RATE_RATIO"].copy()
    return ratio[["category", "onsets_per_1000_subsurface_C_ps"]].rename(columns={"onsets_per_1000_subsurface_C_ps":"relaxation_to_rmsd_rate_ratio"})


def generate_main_figures(engine_root: Path, outdir: Path, dpi: int = 600) -> dict[str, Any]:
    engine = Path(engine_root).resolve()
    root = Path(outdir).resolve()
    root.mkdir(parents=True, exist_ok=True)
    source = root / "source_tables"
    source.mkdir(exist_ok=True)
    manifests = root / "figure_manifests"
    manifests.mkdir(exist_ok=True)
    specs: list[dict[str, Any]] = []

    mechanism = engine / "mechanism"
    shape = engine / "shape_macroepisodes"
    cycle_root = engine / "gsnmd_within_cycle_audit"

    # Main Fig 1: sampling + analysis architecture.
    protocol = pd.DataFrame([
        {"start_ps":0.0,"end_ps":1.0,"scheduler":"NMD compression","subsurface_role":"Nominal/effective relaxation"},
        {"start_ps":1.0,"end_ps":2.0,"scheduler":"NMD release","subsurface_role":"Nominal/effective relaxation"},
        {"start_ps":2.0,"end_ps":6.0,"scheduler":"RMSD-MTD active","subsurface_role":"Accelerated configurational exploration"},
    ])
    protocol.to_csv(source / "MainFig1_GSNMD_protocol.csv", index=False)
    layers = pd.DataFrame({"layer":[
        "Carbon motion","Local Fe-C geometry","Rank-gap shell geometry","Fe-neighbor identity","Residence/event organization","Quality + physical validation"
    ]})
    layers.to_csv(source / "MainFig1_analysis_layers.csv", index=False)
    fig, ax = plt.subplots(figsize=(11.8, 5.4), constrained_layout=True)
    ax.axis("off")
    # timeline
    x0, y0, width = 0.05, 0.72, 0.42
    for start, end, label in [(0,1,"NMD\ncompression"),(1,2,"NMD\nrelease"),(2,6,"RMSD-MTD\nactive")]:
        xs = x0 + width * start/6
        ws = width * (end-start)/6
        box = FancyBboxPatch((xs,y0),ws,0.13,boxstyle="round,pad=0.008",fill=False,linewidth=1.6)
        ax.add_patch(box); ax.text(xs+ws/2,y0+0.065,label,ha="center",va="center",fontsize=10)
    ax.text(x0+width/6, y0-0.055, "Nominal/effective relaxation for captured subsurface C", ha="center", va="top", fontsize=9)
    ax.text(x0+width*4/6, y0-0.055, "Active accelerated exploration", ha="center", va="top", fontsize=9)
    ax.text(x0,0.91,"GS-NMD 6-ps production cycle",fontsize=12,fontweight="bold")
    # analysis layers
    bx, by, bw, bh = 0.57, 0.80, 0.35, 0.095
    for i, label in enumerate(layers["layer"]):
        yy = by - i*0.115
        patch = FancyBboxPatch((bx,yy),bw,bh,boxstyle="round,pad=0.008",fill=False,linewidth=1.3)
        ax.add_patch(patch); ax.text(bx+bw/2,yy+bh/2,label,ha="center",va="center",fontsize=9.5)
        if i < len(layers)-1:
            ax.add_patch(FancyArrowPatch((bx+bw/2,yy),(bx+bw/2,yy-0.025),arrowstyle="-|>",mutation_scale=12,linewidth=1.0))
    ax.text(bx,0.94,"FeC-Path: independent observables",fontsize=12,fontweight="bold")
    ax.text(0.05,0.10,"Key rule: scheduler context, carbon motion, six-Fe geometry, shell CN, Fe identity and quality layers are not interchangeable.",fontsize=10.5)
    png = _save(fig, root, "MainFig1_GSNMD_FeCPath_framework", dpi)
    specs.append(_manifest(root,"MainFig1_GSNMD_FeCPath_framework",png,["source_tables/MainFig1_GSNMD_protocol.csv","source_tables/MainFig1_analysis_layers.csv"],"GS-NMD sampling context and the decoupled FeC-Path analysis hierarchy.","Conceptual schematic; protocol time is biased GS-NMD time."))

    # Main Fig 2: facet-dependent accessibility.
    curves = _read(engine / "07_carburization_kinetics" / "penetration_time_series_by_surface.csv")
    curves = curves[curves["metric"] == "current_penetration_fraction"].copy()
    if "threshold_layers" in curves.columns and np.any(np.isclose(curves["threshold_layers"], 0.5)):
        curves = curves[np.isclose(curves["threshold_layers"], 0.5)].copy()
    rmst = _read(engine / "07_carburization_kinetics" / "kinetics_summary_by_surface.csv")
    rmst = rmst[rmst["metric"] == "primary_rmst_ps"].copy()
    curves.to_csv(source / "MainFig2_penetration_curves.csv", index=False); rmst.to_csv(source / "MainFig2_RMST.csv", index=False)
    fig, axes = plt.subplots(1,2,figsize=(11.4,4.5),constrained_layout=True)
    for surf in SURFACES:
        g=curves[curves["surface"]==surf].sort_values("time_ps")
        if len(g): axes[0].plot(g["time_ps"],g["replicate_mean"],label=SURFACE_LABEL[surf])
    axes[0].set(xlabel="GS-NMD protocol time (ps)",ylabel="Current subsurface carbon fraction",title="Facet-dependent carbon penetration"); axes[0].legend(frameon=False,fontsize=8)
    order={s:i for i,s in enumerate(SURFACES)}; rmst["_order"]=rmst["surface"].map(order); rmst=rmst.sort_values("_order")
    axes[1].bar([SURFACE_LABEL.get(s,s) for s in rmst["surface"]],rmst["replicate_mean"]); axes[1].tick_params(axis="x",rotation=20)
    axes[1].set(ylabel="RMST (ps, GS-NMD protocol time)",title="Relative subsurface accessibility")
    png=_save(fig,root,"MainFig2_facet_carburization_accessibility",dpi)
    specs.append(_manifest(root,"MainFig2_facet_carburization_accessibility",png,["source_tables/MainFig2_penetration_curves.csv","source_tables/MainFig2_RMST.csv"],"Facet-dependent carburization accessibility under the common GS-NMD protocol.","Absolute protocol time is not interpreted as an unbiased physical clock."))

    # Main Fig 3: local Fe-C coordination landscape.
    frame = _read(mechanism / "FRAME_CLASS_BY_CN_GLOBAL.csv")
    states = frame.groupby("state",as_index=False)["subsurface_frame_carbon_count"].sum()
    states["fraction"] = states["subsurface_frame_carbon_count"] / states["subsurface_frame_carbon_count"].sum()
    states["publication_label"] = states["state"].map({"O":"O-type","TP":"TP-type","OTHER":"Non-O/TP type","UNRESOLVED":"Other"})
    reasons = _read(mechanism / "OTHER_REASON_SUMMARY.csv")
    def reason_group(x: str) -> str:
        x=str(x)
        if x == "TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL": return "Distorted TP-like"
        if x == "Q4_INTERMEDIATE_BAND": return "O-TP intermediate"
        return "Other non-ideal"
    reasons["publication_subtype"] = reasons["other_reason"].map(reason_group)
    reason_pub = reasons.groupby("publication_subtype",as_index=False)["count"].sum(); reason_pub["fraction"] = reason_pub["count"]/reason_pub["count"].sum()
    states.to_csv(source/"MainFig3_state_space.csv",index=False); reason_pub.to_csv(source/"MainFig3_non_otp_subtypes.csv",index=False)
    fig, axes = plt.subplots(1,2,figsize=(11.2,4.5),constrained_layout=True)
    state_order=["O-type","TP-type","Non-O/TP type","Other"]
    ss=states.set_index("publication_label").reindex(state_order).reset_index()
    axes[0].bar(ss["publication_label"],100*ss["fraction"]); axes[0].set(ylabel="Subsurface frame-carbon (%)",title="Local Fe-C coordination landscape"); axes[0].tick_params(axis="x",rotation=18)
    rr=reason_pub.sort_values("fraction",ascending=False)
    axes[1].bar(rr["publication_subtype"],100*rr["fraction"]); axes[1].set(ylabel="Fraction within Non-O/TP type (%)",title="Resolved Non-O/TP type environments"); axes[1].tick_params(axis="x",rotation=18)
    png=_save(fig,root,"MainFig3_local_coordination_landscape",dpi)
    specs.append(_manifest(root,"MainFig3_local_coordination_landscape",png,["source_tables/MainFig3_state_space.csv","source_tables/MainFig3_non_otp_subtypes.csv"],"Local Fe-C coordination landscape and descriptive composition of the resolved non-O/TP class.","Internal frozen label OTHER is mapped only for publication; the science core is unchanged."))

    # Main Fig 4: migration network and drive-relax organization.
    trans = _read(mechanism / "STABLE_STATE_TRANSITION_SUMMARY.csv")
    ev = trans.groupby("state_pair",as_index=False)["event_exists_count"].sum(); ev=ev[ev["event_exists_count"]>0].copy()
    ev["publication_pair"] = ev["state_pair"].str.replace("OTHER","non-O/TP",regex=False).str.replace("_TO_"," -> ",regex=False)
    cycle = _read(cycle_root / "WITHIN_CYCLE_PHASE_RATE_SUMMARY.csv")
    ratio=_ratio_table(cycle)
    wanted=["SUBSURFACE_SIGNIFICANT_MOTION","NON_OTP_DISTORTED_TP_LIKE","NON_OTP_O_TP_INTERMEDIATE","OTP_CLEAR_GATEWAY"]
    r=ratio[ratio["category"].isin(wanted)].copy()
    label_map={"SUBSURFACE_SIGNIFICANT_MOTION":"Significant C motion","NON_OTP_DISTORTED_TP_LIKE":"Distorted TP-like onset","NON_OTP_O_TP_INTERMEDIATE":"O-TP intermediate onset","OTP_CLEAR_GATEWAY":"Clear O<->TP gateway onset"}
    r["label"]=r["category"].map(label_map)
    ev.to_csv(source/"MainFig4_event_network.csv",index=False); r.to_csv(source/"MainFig4_phase_onset_ratios.csv",index=False)
    fig, axes=plt.subplots(1,2,figsize=(12,5.0),constrained_layout=True)
    ep=ev.sort_values("event_exists_count").tail(8)
    axes[0].barh(ep["publication_pair"],ep["event_exists_count"]); axes[0].set(xlabel="Event-exists adjacent stable pairs",title="Migration-active stable-state network")
    axes[1].bar(r["label"],r["relaxation_to_rmsd_rate_ratio"]); axes[1].axhline(1.0,linestyle="--",linewidth=1); axes[1].set(ylabel="Relaxation / RMSD onset-rate ratio",title="Drive-relax temporal organization"); axes[1].tick_params(axis="x",rotation=22)
    png=_save(fig,root,"MainFig4_migration_network_and_phase_organization",dpi)
    specs.append(_manifest(root,"MainFig4_migration_network_and_phase_organization",png,["source_tables/MainFig4_event_network.csv","source_tables/MainFig4_phase_onset_ratios.csv"],"Migration network and GS-NMD within-cycle onset-rate enrichment after subsurface-carbon exposure normalization.","Ratios above one indicate nominal-relaxation enrichment; ratios below one indicate RMSD-MTD enrichment, not causal proof."))

    # Main Fig 5: shell geometry != Fe identity.
    mech = _read(mechanism / "STABLE_PAIR_MECHANISM_CROSS_TABLE.csv")
    otp=mech[mech["state_pair"].isin(["O_TO_TP","TP_TO_O"])].copy()
    gw=otp.groupby("geometric_gateway_family",as_index=False)["event_count"].sum(); gw["fraction"]=gw["event_count"]/gw["event_count"].sum()
    cn6=otp[otp["geometric_gateway_family"]=="CN6_FIRST"].groupby(["state_pair","identity_family"],as_index=False)["event_count"].sum()
    cn7=otp[otp["geometric_gateway_family"]=="CN7_FIRST"].groupby("identity_family",as_index=False)["event_count"].sum(); cn7["fraction"]=cn7["event_count"]/cn7["event_count"].sum()
    phase_ratio=_ratio_table(cycle)
    pr=phase_ratio[phase_ratio["category"].isin(["OTP_CN7_PREEXISTING","OTP_CN7_TRUE_ADDITION"])].copy(); pr["label"]=pr["category"].map({"OTP_CN7_PREEXISTING":"Pre-existing neighbor","OTP_CN7_TRUE_ADDITION":"True Fe addition"})
    gw.to_csv(source/"MainFig5_gateway_distribution.csv",index=False); cn6.to_csv(source/"MainFig5_CN6_identity_direction.csv",index=False); cn7.to_csv(source/"MainFig5_CN7_identity.csv",index=False); pr.to_csv(source/"MainFig5_CN7_phase_ratio.csv",index=False)
    fig, axes=plt.subplots(2,2,figsize=(11.8,8.4),constrained_layout=True)
    gww=gw.sort_values("event_count",ascending=False); axes[0,0].bar(gww["geometric_gateway_family"],100*gww["fraction"]); axes[0,0].set(ylabel="O<->TP events (%)",title="Gateway geometry")
    identities=sorted(cn6["identity_family"].unique()); x=np.arange(len(identities))
    for i,state in enumerate(["O_TO_TP","TP_TO_O"]):
        g=cn6[cn6["state_pair"]==state].set_index("identity_family").reindex(identities,fill_value=0); total=g["event_count"].sum(); offset=(i-0.5)*0.35
        axes[0,1].bar(x+offset,100*g["event_count"]/total,width=0.35,label=state.replace("_TO_"," -> "))
    axes[0,1].set_xticks(x,identities,rotation=25); axes[0,1].set(ylabel="CN6-first events within direction (%)",title="CN6 identity is direction-dependent"); axes[0,1].legend(frameon=False,fontsize=8)
    c7=cn7.sort_values("event_count",ascending=False); axes[1,0].bar(c7["identity_family"],100*c7["fraction"]); axes[1,0].set(ylabel="O<->TP CN7-first events (%)",title="CN7 Fe-neighbor identity"); axes[1,0].tick_params(axis="x",rotation=25)
    axes[1,1].bar(pr["label"],pr["relaxation_to_rmsd_rate_ratio"]); axes[1,1].axhline(1.0,linestyle="--",linewidth=1); axes[1,1].set(ylabel="Relaxation / RMSD onset-rate ratio",title="CN7 identity-specific phase response"); axes[1,1].tick_params(axis="x",rotation=18)
    png=_save(fig,root,"MainFig5_shell_geometry_and_Fe_identity",dpi)
    specs.append(_manifest(root,"MainFig5_shell_geometry_and_Fe_identity",png,["source_tables/MainFig5_gateway_distribution.csv","source_tables/MainFig5_CN6_identity_direction.csv","source_tables/MainFig5_CN7_identity.csv","source_tables/MainFig5_CN7_phase_ratio.csv"],"O<->TP gateway geometry, CN6 direction-dependent identity, CN7 identity, and identity-specific GS-NMD phase enrichment.","Shell CN and Fe identity are independent observables."))

    # Main Fig 6: structural progression and CN7 physicality/persistence.
    smap=_read(shape/"SHAPE_MAP_GLOBAL_AND_SURFACE.csv")
    global_map=smap[smap["scope"]=="GLOBAL"].copy()
    rows=[]
    selectors=[("O-type","FRAME_STATE","O"),("O-TP intermediate","OTHER_REASON","Q4_INTERMEDIATE_BAND"),("Distorted TP-like","OTHER_REASON","TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL"),("TP-type","FRAME_STATE","TP")]
    for label,gt,gn in selectors:
        q=global_map[(global_map["group_type"]==gt)&(global_map["group_name"]==gn)]
        if len(q):
            row=q.iloc[0]; rows.append({"label":label,"lambda_otp":float(row["case_median_of_lambda_medians"]),"offpath_rms":float(row["case_median_of_offpath_medians"])})
    prog=pd.DataFrame(rows)
    shell=_read(mechanism/"SHELL_PHYSICALITY_GLOBAL.csv"); tp7=shell[(shell["frame_state"]=="TP")&(shell["shell_candidate_cn"]=="CN7")].copy()
    life=_read(mechanism/"FRAME_STATE_CN_RUN_LIFETIME_GLOBAL.csv"); tp7life=life[(life["state"]=="TP")&(life["cn"]=="CN7")].copy()
    order=_read(shape/"OT_SEQUENCE_FOCUS_GLOBAL.csv"); src=order[(order["policy"]=="SOURCE_HYSTERESIS")&order["sequence_label"].isin(["O_TO_OTHERSTAR_TO_TP","TP_TO_OTHERSTAR_TO_O"])].copy()
    prog.to_csv(source/"MainFig6_shape_progression.csv",index=False); tp7.to_csv(source/"MainFig6_TP_CN7_physicality.csv",index=False); tp7life.to_csv(source/"MainFig6_TP_CN7_persistence.csv",index=False); src.to_csv(source/"MainFig6_ordering.csv",index=False)
    fig, axes=plt.subplots(1,3,figsize=(14.5,4.5),constrained_layout=True)
    axes[0].errorbar(prog["lambda_otp"],prog["offpath_rms"],fmt="o");
    for _,row in prog.iterrows(): axes[0].annotate(row["label"],(row["lambda_otp"],row["offpath_rms"]),xytext=(4,4),textcoords="offset points",fontsize=8)
    axes[0].set(xlabel="Project-specific lambda_OTP",ylabel="Off-path RMS",title="O-to-TP structural organization")
    if len(tp7):
        row=tp7.iloc[0]; vals=[100*row["candidate_outer_le_2p8A_fraction"],100*row["candidate_outer_le_3p0A_fraction"],100*row["candidate_outer_le_3p2A_fraction"]]
        axes[1].bar(["<=2.8 A","<=3.0 A","<=3.2 A"],vals); axes[1].set(ylabel="TP-CN7 frames (%)",title="CN7 shell physicality"); axes[1].set_ylim(0,105)
    if len(tp7life):
        row=tp7life.iloc[0]; axes[2].bar(["Median","P90","P99"],[row["median_duration_ps"],row["p90_duration_ps"],row["p99_duration_ps"]]); axes[2].set(ylabel="GS-NMD protocol-time persistence (ps)",title="TP-CN7 is compact but transient")
    png=_save(fig,root,"MainFig6_structural_progression_and_CN7",dpi)
    specs.append(_manifest(root,"MainFig6_structural_progression_and_CN7",png,["source_tables/MainFig6_shape_progression.csv","source_tables/MainFig6_TP_CN7_physicality.csv","source_tables/MainFig6_TP_CN7_persistence.csv","source_tables/MainFig6_ordering.csv"],"Statistical O-to-TP structural organization and TP-CN7 physicality/persistence.","lambda_OTP is project-specific and not a SHAPE/CShM or Bailar-twist coordinate; protocol-time persistence is not an unbiased lifetime."))

    captions = "\n\n".join([f"## {s['figure_id']}\n\n{s['caption']}" for s in specs]) + "\n"
    (root/"CAPTIONS.md").write_text(captions,encoding="utf-8")
    write_json(root/"FIGURE_SPECS.json",{"figures":specs,"format_policy":"png-only","external_main_figure":"DFT/electronic figure is not generated from trajectory-only inputs and must be assembled from independent DFT source data."})
    pd.DataFrame([{ "figure_id":s["figure_id"],"png_file":s["png_file"],"source_tables":";".join(s["source_tables"]),"caption":s["caption"]} for s in specs]).to_csv(root/"FIGURE_INDEX.csv",index=False)
    files=[]
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.name != "MAIN_FIGURE_MANIFEST.json": files.append({"file":str(p.relative_to(root)),"sha256":sha256_file(p),"size_bytes":int(p.stat().st_size)})
    write_json(root/"MAIN_FIGURE_MANIFEST.json",{"schema_version":1,"figure_count":len(specs),"figures":specs,"files":files})
    return {"figure_file_count":len(specs),"figure_dir":str(root),"figures":specs}
