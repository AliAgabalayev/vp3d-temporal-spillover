"""Derive release aggregates from existing private saved summaries; no inference."""
import argparse
import hashlib
import json
from math import isclose
from statistics import fmean
from pathlib import Path

def load(path):
    raw = path.read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()

def extract(root, phase1):
    hist, hist_hash = load(root / "test/summary.json")
    audit, audit_hash = load(root / "p0/summary.json")
    local_audit, local_audit_hash = load(root / "test/audit.json")
    checks = audit["checks"]["test"]
    metrics = checks["registered"]["oracle"]
    score = audit["track_B"]["test"]["targets"]["T1"]["all"]
    def metric(x):
        return dict(estimate=x["estimate"], ci95=x["webb_ci95"],
                    clusters=x["sequences"])
    def historical(x):
        return dict(estimate=x["est"], bounds=[x["lb95"], x["ub95"]],
                    clusters=x["n_clusters"], p_holm=x["p_holm"])
    spills = []
    for side in ("pre", "post"):
        match = checks["spillover"]["cells_by_distance"][f"matched:{side}_200_500_ms"]
        spills.append(dict(side=side, registered=historical(hist["family_S"]["S-"+side]),
                           historical_placebo=next(
                               r["placebo_mean_mm"] for r in hist["track_S_descriptive"]
                               if r["side"]==side and r["bin"]=="200-500ms"),
                           matched=dict(real=match["raw"]["estimate"], placebo=match["placebo"]["estimate"],
                                        adjusted=metric(match["paired_adjusted"]))))
    seq=local_audit["per_sequence"]
    gains=[q["P_trap"]-q["P_JVP"] for q in seq]
    assert len(seq)==hist["clusters"] and sum(q["cells"] for q in seq)==hist["cells"]
    for key in ("P_JVP","P_trap"):
        assert isclose(fmean(q[key] for q in seq),metrics[key]["r2"]["estimate"],abs_tol=1e-12)
        pooled=fmean(q[key]*q["energy"] for q in seq)/fmean(q["energy"] for q in seq)
        assert isclose(pooled,hist["track_a_predictors"][key]["r2_pooled"],abs_tol=1e-7)
    loo=metrics["differences"]["Ap3_R2_trap_JVP"]["leave_one_subject_out"].values()
    rates={}
    for hz in (30,50):
        pilot, digest=load(phase1/f"impulse_vp3d_{hz}hz/summary.json")
        rates[str(hz)]=dict(sha256=digest, windows=pilot["N_windows"], clusters=pilot["N_sequences"],
                            tracks=pilot["N_actor_tracks"],
                            fraction_outside_6_frames=pilot["heatmap_profile"]["tail_area_frac_outside_6fr"],
                            fraction_outside_200_ms=pilot["heatmap_profile"]["tail_area_frac_outside_200ms"])
    return {
      "source": {
        "registered_freeze": hist["freeze_commit"],
        "audit_protocol_commit": audit["historical_protocol_commit"],
        "audit_manifest_sha256": audit["p01_manifest_sha256"],
        "registered_summary_sha256": hist_hash,
        "audit_summary_sha256": audit_hash,
        "local_sequence_audit_sha256": local_audit_hash,
      },
      "support": dict(sequences=hist["clusters"], tracklets=hist["tracks"], cells=hist["cells"],
                      first_actor_anchors=len(checks["subject_anchor_counts"]),
                      segments=checks["controls"]["total_segments"]),
      "rate_pilot_exploratory": rates,
      "trapezoid_sensitivity": dict(all_gains_positive=all(g>0 for g in gains),
                                   minimum_gain=min(gains),first_actor_loo_range=[min(loo),max(loo)]),
      "mask_counts": {k:checks["spillover"]["mask_checks"][k] for k in
                      ("count_truncated","event_frames","placebo_frames_per_draw",
                       "matched_event_segments","matched_frames_per_arm")},
      "retrospective": {name:{which:metric(metrics[name][which]) for which in ("r2","auroc")}
                        for name in ("P_LTI","B3","P_band","P_JVP","P_trap")},
      "retrospective_contrasts": {name:metric(metrics["differences"][name]) for name in
                                 ("A5_R2_JVP_band","A6_R2_LTI_JVP","Ap3_R2_trap_JVP","Ap4_R2_trap_band")},
      "spillover": spills,
      "inference": {
          "registered_holm": {k:v["p_holm"] for k,v in hist["family_B"].items()},
          "t1_auroc": metric(score["methods"]["U_JVP_conf"]["location"]["within_joint_auroc"]),
          "paired_auroc": {b:metric(score["deltas_vs_each_baseline"]["U_JVP_conf"][b]["location"]["within_joint_auroc"])
                           for b in ("U_lag0","MC")},
      },
      "controls": {
         "positive_scaled_perturbation": hist["controls"]["positive"]["scale"],
         "positive_pooled_r2": hist["controls"]["positive"]["r2_pooled"],
         "fd64_max_relative_error": hist["controls"]["finite_difference"]["float64_rel_err_max"],
         "unconditional_time_null_auroc": metrics["unconditional_time_null_auroc"]["estimate"],
      },
    }

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("summary_root",type=Path,help="path to local results/error_footprint")
    p.add_argument("--phase1",type=Path,help="optional path to equivalent local results/phase1")
    ns=p.parse_args()
    print(json.dumps(extract(ns.summary_root, ns.phase1 or ns.summary_root.parent/"phase1"),indent=2,sort_keys=True,allow_nan=False))
