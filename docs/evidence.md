# V1 evidence and reproduction boundary

The main README is the report. These notes record where quantities came from and which steps do not qualify as independent replication.

## Included files

| File | Derivation |
|---|---|
| `data/v1_summary.json` | The unchanged V1 manuscript aggregate projection. Source commit identifiers and hashes are inside the JSON. |
| `data/v1_registered_lags.json` | Eight side × lag-bin aggregates from `test/summary.json`; explicit whitelist of fields, no sequence rows or identifiers. Source hash must equal the registered summary pin. |
| `tools/project_original.py` | Original V1 projection script. Uses local saved summaries and validates sequence totals and unweighted/pooled scores; no raw pose arrays. |
| `src/artifact.py` | Builds the figures and tables from the pinned aggregate inputs. |
| `figures/dev-impulse-30hz.png` | Original aggregate from `results/phase1/impulse_vp3d_30hz/joint_lag_heatmap.png`. Imported unchanged; its checksum is recorded in `figures/SHA256SUMS`. This was a synthetic-perturbation probe on development windows, not held-out validation. |
| `src/demo.py` | Analytic five-frame toy model for the intervention and the two endpoint approximations. It does not access research data. |

## Verify against the already-computed local sources

Requires an authorized checkout that already contains the historical outputs. These commands read existing results but don't run models, overwrite source files, or emit any per-sequence records. `ROOT` must be the historical `results/error_footprint` directory; the rate-pilot files are in sibling `results/phase1`.

```sh
ROOT=/path/to/results/error_footprint
mkdir -p build
python3 tools/project_original.py "$ROOT" > build/reprojected_summary.json
cmp build/reprojected_summary.json data/v1_summary.json
python3 tools/project_lags.py "$ROOT/test/summary.json" > build/reprojected_lags.json
cmp build/reprojected_lags.json data/v1_registered_lags.json
```

Sources include `test/summary.json`, `test/audit.json`, `p0/summary.json`, and the two development-only rate-pilot summaries. The ingest of historical summary files and release projection is not a fresh forward pass. A full independent rerun would also require licensed 3DPW, the RTMPose and VideoPose3D checkpoint artifacts, the pinned frozen experiment config and source, and gap-free window construction with camera validity, self-visibility, and split provenance checked. That workflow is intentionally **not** represented as one command in this repository.

## Read the plots correctly

- **Raw event removal:** the 200–500 ms windows are the original registered endpoints (Holm-adjusted p ≈ 0.0002 each against 0.5 mm). Other lag bins are descriptive. Output changes refer to clean cells, not to error relative to 3D ground truth.
- **Matched event minus placebo:** the historical mask lacked enough eligible placebo frames in 8 of 49 segments. P0.1 kept 40 event-bearing segments, 1,250 frames per arm, and subsequently applied lag-specific common sequence support. Its marginal Webb bootstrap-t intervals are over sequences, not independent people; this later replay is not a new confirmatory test.
- **Retrospective shape of the effect:** all approaches receive the annotation-dependent realized residual. Two-endpoint trapezoid uses both input endpoints and is not generally exact. It was a secondary development-motivated comparison fixed before the original held-out lifter readout; contrast intervals were a later analysis. Four first-actor anchors are not four verified unique participants. Recipient-pose specificity was not tested on the saved test Jacobians.
- **Inference-time comparison:** the temporal score does not get the true residual. T1 is the magnitude of annotation-aligned displacement, T2 total 3D error. The reported paired AUROC intervals are post-hoc, distinct from the registered omnibus comparisons. No inference-time superiority was established.
- **Negative check:** the finite-step check at 1% scale failed its stated 0.001 relative-error and 0.999 pooled-R² tolerances. The observed maximum relative error was 0.0705 and pooled R² was 0.9977. This is distinct from smaller-step local numerical checks and does not identify the mechanism.
