"""Rebuild the V1 figures, CSV tables and findings without running inference."""
import argparse
import csv
import hashlib
import json
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED, PAPER = "#18181b", "#374151", "#ffffff"
TEAL, ORANGE, RULE = "#24598e", "#ab4b17", "#d4d4d8"
BINS = ("0-50ms", "50-200ms", "200-500ms", "500-infms")
MODELS = {
    "B3": "Local ridge",
    "P_LTI": "Fixed Jacobian kernel",
    "P_band": "Window-masked Jacobian",
    "P_JVP": "One-endpoint tangent",
    "P_trap": "Two-endpoint oracle",
}

def specimens(root=ROOT / "data"):
    """Accept only pinned aggregate inputs, with key cross-source checks."""
    names = ("v1_summary.json", "v1_registered_lags.json")
    pins = dict(line.split()[::-1] for line in (root / "SHA256SUMS").read_text().splitlines())
    if set(pins) != set(names):
        raise ValueError("Unexpected names in the evidence manifest.")
    records = []
    for name in names:
        raw = (root / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != pins[name]:
            raise ValueError(f"Checksum mismatch: {name}")
        records.append(json.loads(raw))
    s, lags = records
    if s["source"]["registered_summary_sha256"] != lags["source_sha256"]:
        raise ValueError("Lag projection comes from another registered source.")
    lookup = {(r["side"], r["bin"]): r for r in lags["rows"]}
    if set(lookup) != {(side, b) for side in ("pre", "post") for b in BINS} or len(lags["rows"]) != 8:
        raise ValueError("Incomplete or duplicated lag bins.")
    for d in s["spillover"]:
        raw = lookup[d["side"], "200-500ms"]
        if not isclose(raw["S_cf_mean_mm"], d["registered"]["estimate"], abs_tol=1e-10) or raw["clusters"] != d["registered"]["clusters"]:
            raise ValueError("Registered lag and endpoint disagree.")
        m = d["matched"]
        if not isclose(m["real"] - m["placebo"], m["adjusted"]["estimate"], abs_tol=1e-10):
            raise ValueError("Matched arms and paired estimate disagree.")
    return s, lookup

def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

def write_tables(s, lag, out):
    seq = [lag[side, b] for side in ("pre", "post") for b in BINS]
    write_csv(out / "registered_lags.csv", list(seq[0]), seq)
    pairs = []
    for d in s["spillover"]:
        m = d["matched"]
        pairs.append(dict(side=d["side"], real_mm=m["real"], placebo_mm=m["placebo"],
                          adjusted_mm=m["adjusted"]["estimate"],
                          low=m["adjusted"]["ci95"][0], high=m["adjusted"]["ci95"][1],
                          clusters=m["adjusted"]["clusters"]))
    write_csv(out / "matched_spillover.csv", list(pairs[0]), pairs)
    fits = []
    for k in MODELS:
        r = s["retrospective"][k]
        fits.append(dict(model=k, label=MODELS[k], r2=r["r2"]["estimate"],
                         r2_lo=r["r2"]["ci95"][0], r2_hi=r["r2"]["ci95"][1],
                         auroc=r["auroc"]["estimate"], clusters=r["r2"]["clusters"]))
    write_csv(out / "retrospective_fit.csv", list(fits[0]), fits)
    infer = [dict(baseline=b, delta=m["estimate"], lower=m["ci95"][0],
                  upper=m["ci95"][1], clusters=m["clusters"])
             for b,m in s["inference"]["paired_auroc"].items()]
    write_csv(out / "inference_contrasts.csv", list(infer[0]), infer)
    result = dict(sequence_clusters=s["support"]["sequences"],
                  matched_segments=s["mask_counts"]["matched_event_segments"],
                  matched_frames_per_arm=s["mask_counts"]["matched_frames_per_arm"],
                  fixed_kernel_r2=s["retrospective"]["P_LTI"]["r2"]["estimate"],
                  tangent_r2=s["retrospective"]["P_JVP"]["r2"]["estimate"],
                  two_endpoint_r2=s["retrospective"]["P_trap"]["r2"]["estimate"],
                  tangent_reaches_target=s["retrospective"]["P_JVP"]["r2"]["estimate"] >= .70,
                  both_auroc_intervals_include_zero=all(m["lower"]<=0<=m["upper"] for m in infer))
    (out / "findings.json").write_text(json.dumps(result, indent=2) + "\n")

def figure_builder(out, s, lag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":INK,
        "axes.labelcolor":INK,"axes.edgecolor":RULE,"axes.facecolor":PAPER,
        "figure.facecolor":PAPER,"xtick.color":MUTED,"ytick.color":MUTED,
        "axes.spines.top":False,"axes.spines.right":False,"axes.titleweight":"bold"})
    def save(fig,name):
        fig.savefig(out / name, dpi=150, metadata={"Software":"VP3D Temporal Spillover V1"})
        plt.close(fig)
    def whisk(ax,x,y,lo,hi,color=TEAL):
        ax.errorbar(x,y,xerr=[[x-lo],[hi-x]],fmt="o",color=color,capsize=4,lw=1.8,zorder=3)

    fig,(ax,bx)=plt.subplots(2,1,figsize=(6.4,5.65),gridspec_kw={"height_ratios":[1.26,1]})
    fig.subplots_adjust(left=.17,right=.965,top=.91,bottom=.105,hspace=.56)
    ax.set_title("A  Unadjusted output shift",loc="left",pad=11)
    for side,col,offset,name in [("pre",TEAL,-.09,"Before event"),("post",ORANGE,.09,"After event")]:
        for i,b in enumerate(BINS):
            row=lag[side,b]; ax.scatter(i+offset,row["S_cf_mean_mm"],s=51,facecolor=col if row["interpretable"] else PAPER,
                edgecolor=col,lw=1.7,label=name if i==1 else None,zorder=3)
    ax.set_xticks(range(4),["0–50","50–200","200–500",">500"])
    ax.set(xlabel="Distance from nearest event (ms)",ylabel="3D output change (mm)",ylim=(0,21))
    ax.grid(axis="y",color=RULE,alpha=.7); ax.legend(loc="upper right",frameon=False,fontsize=9)
    bx.set_title("B  Event minus placebo",loc="left",pad=11)
    for i,d in enumerate(s["spillover"]):
        a=d["matched"]["adjusted"]; v=a["estimate"]
        whisk(bx,v,1-i,*a["ci95"],[TEAL,ORANGE][i])
        bx.text(v,1-i+.19,f"{v:.2f} mm",ha="center",weight="bold",fontsize=9)
    bx.set(xlim=(0,8),ylim=(-.42,1.48),xlabel="Paired output difference (mm)")
    bx.set_yticks([1,0],["Before","After"]); bx.grid(axis="x",color=RULE,alpha=.7)
    save(fig,"spillover.png")

    fig,(ax,bx)=plt.subplots(2,1,figsize=(6.4,5.4),gridspec_kw={"height_ratios":[1.44,1]})
    fig.subplots_adjust(left=.29,right=.96,top=.90,bottom=.12,hspace=.58)
    ax.set_title("A  Fit given the true residual",fontsize=10,loc="left",pad=11)
    for y,(k,label) in enumerate(reversed(list(MODELS.items()))):
        a=s["retrospective"][k]["r2"]; whisk(ax,a["estimate"],y,*a["ci95"],ORANGE if k=="P_trap" else TEAL)
    ax.set_yticks(range(5),list(reversed(MODELS.values())),fontsize=8)
    ax.set(xlim=(0,1),ylim=(-.55,5.15),xlabel="Uncentered R²")
    ax.axvline(.7,ls=":",lw=1,color=MUTED); ax.grid(axis="x",color=RULE,alpha=.7)
    ax.text(.72,4.66,"0.70 tangent target",fontsize=8,color=MUTED,ha="left")
    bx.set_title("B  Inference-time ranking",fontsize=10,loc="left",pad=11)
    for y,k in [(1,"U_lag0"),(0,"MC")]:
        a=s["inference"]["paired_auroc"][k]; whisk(bx,a["estimate"],y,*a["ci95"])
    bx.set_yticks([1,0],["Same-frame\nJacobian","Monte Carlo"],fontsize=8)
    bx.set(xlim=(-.055,.115),ylim=(-.55,1.55),xlabel="Paired Δ AUROC")
    bx.axvline(0,color=MUTED,lw=1,linestyle=":"); bx.grid(axis="x",color=RULE,alpha=.7)
    save(fig,"diagnostics.png")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("build"))
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    s,lag=specimens()
    write_tables(s,lag,args.out)
    figure_builder(args.out,s,lag)
    print(f"V1 aggregate analysis reproduced in {args.out}; no inference.")

if __name__=="__main__":
    main()
