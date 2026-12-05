# Temporal Spillover in 3D Pose Lifting

Removing large 2D keypoint residuals at selected frames changed VideoPose3D predictions 200–500 ms away, even where the local detections were clean. This measures a change in *model output*, not worse 3D accuracy or the effect of natural occlusion.

[Experiment](#experiment) · [Results](#results) · [Run it](#run-it) · [Provenance and limits](docs/evidence.md)

## Experiment

1. Identify unusually large 2D detector residuals against an annotation-aligned reference, using thresholds fit on separate sequences.
2. Replace the input at event frames with the reference, keeping the other frames and the model fixed. Measure the resulting 3D output displacement at nearby clean cells.
3. Compare with removing residuals at non-event frames, and test separately whether local Jacobians can explain the displacement or improve inference-time ranking.

The checkpoint uses a centered 243-frame window. A change **before** an event is possible because the offline window sees future inputs; it does not imply reverse causality.

## Results

| Held-out readout at 200–500 ms | Before event | After event |
|---|---:|---:|
| Original registered output shift, unadjusted | **8.85 mm** (15 sequence clusters) | **6.66 mm** (13 clusters) |
| Later equal-count, event-minus-placebo replay | **4.21 mm** [1.17, 7.25] (11 clusters) | **2.91 mm** [0.60, 5.21] (10 clusters) |

![Left: unadjusted output shifts at four distance bins. Right: count-matched event-minus-placebo results of 4.21 mm before and 2.91 mm after, with sequence-level intervals.](figures/spillover.png)

Hollow dots in panel A mark bins with too few sequence clusters. Panel B shows marginal 95% sequence-cluster intervals. The two table rows have different support. Don't read the difference between them as a paired reduction. The second row is a post-hoc analysis of the same experiment, not confirmation on new data. It matches event counts, not amplitudes, durations, or residual patterns.

![Left: five retrospective fits, with the two-endpoint oracle highest and the one-endpoint tangent below the registered target. Right: both inference-time AUROC contrasts have intervals that cross zero.](figures/diagnostics.png)

- **Retrospective fit:** a fixed kernel scored **0.173**, a single tangent **0.566**, and the two-endpoint oracle **0.901** in uncentered R². This is not ordinary variance explained. The tangent missed its 0.70 target. The oracle uses the annotated residual, so it is not an inference-time method.
- **Inference-time ranking:** the registered tests did not establish superiority to the prescribed baselines. In the later paired review, the AUROC differences versus a same-frame Jacobian and Monte Carlo both had intervals spanning zero. This is not proof the scores are equivalent.

Test scope: 23 sequence clusters, 35 valid actor tracks, 49 segments and 153,840 joint-frame cells. These are not independent people. The model was trained at 50 Hz and evaluated on native 30 Hz input. The study does not establish behavior on other checkpoints, natural occlusions or new populations.

## Exploratory 30 Hz impulse test

This original development-run figure is separate from the held-out results. We injected a single artificial 2D impulse at time zero (5% of crop height) and measured how far the 3D response spread by joint and time lag.

![Original development-run output: two heatmaps show changes in 3D predictions on either side of an artificial 2D impulse at 0 ms.](figures/dev-impulse-30hz.png)

## Run it

Python 3.10+; no GPU, dataset, weights, account or TeX needed. Install the plotting dependency once; the replay itself is offline.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
make replay
make test
```

- `build/` gets two held-out figures, four CSV tables and a JSON readout. The command verifies two aggregate input checksums and cross-checks the registered and matched endpoints.
- `python -m src.demo` is a small, **synthetic** five-frame example: it computes finite displacement, one tangent and the two-endpoint approximation to show how a centered window couples frames. It is not an experiment, a trained model or evidence for the result above.
- `make verify` additionally compares the PNG bytes with the two checked-in replay figures. If your plotting stack differs, use `make test` and compare the CSVs/results rather than PNG compression.

### What can actually be reproduced?

| Layer | Status in this repo |
|---|---|
| Rebuild the figures and tables from pinned V1 aggregate inputs | Included, offline |
| Re-project V1 aggregates from the original saved summaries | Included code; requires authorized local summaries |
| Rerun RTMPose / VideoPose3D or independently reproduce the experiment | Not bundled; requires separately obtained data, weights, frozen protocol and source environment |

See [evidence and provenance](docs/evidence.md) for exact paths, the saved-input check, and interpretation. This repo contains no 3DPW assets, poses, weights, or row-level subject records. The TeX manuscript is kept separately.

**References:** [VideoPose3D](https://openaccess.thecvf.com/content_CVPR_2019/html/Pavllo_3D_Human_Pose_Estimation_in_Video_With_Temporal_Convolutions_and_CVPR_2019_paper.html) · [3DPW](https://virtualhumans.mpi-inf.mpg.de/3DPW/) · [RTMPose](https://arxiv.org/abs/2303.07399).

## License

The original code and its documentation are available under the [MIT License](LICENSE). The bundled figures and aggregate measurements are provided as research evidence and are not licensed as software. No third-party checkpoints or dataset assets are included. The [3DPW dataset terms](https://virtualhumans.mpi-inf.mpg.de/3DPW/license.html) govern access to the underlying data.

**3DPW citation:** Timo von Marcard, Roberto Henschel, Michael J. Black, Bodo Rosenhahn, and Gerard Pons-Moll. [Recovering Accurate 3D Human Pose in the Wild Using IMUs and a Moving Camera](https://openaccess.thecvf.com/content_ECCV_2018/html/Timo_von_Marcard_Recovering_Accurate_3D_ECCV_2018_paper.html). ECCV 2018.
