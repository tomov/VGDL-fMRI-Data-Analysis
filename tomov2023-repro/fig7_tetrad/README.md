# Figure 7 (effective connectivity, IMaGES): headless reproduction

Tomov et al. 2023, *Neuron* 111:1331, Fig. 7. The figure was originally made interactively in the
**Tetrad 6.9.0 GUI**. This directory reproduces it from a script, and the result is **identical** to the graphs
stored in the saved GUI sessions.

## Quick start

    ./run_fig7.sh ~/py_vgdl/tetrad out --compare        # 7A + 7B; add --all for GLM 121/122
    ./extract_reference.sh ~/py_vgdl/tetrad/theory_change_flag_109_122_120_121.tet   # optional

Requirements: Java 8+ (`javac` and `java`), the Tetrad 6.9.0 jar (see "Tetrad jar" below), and Graphviz `dot`
for the images (`/usr/bin/dot` on FASSE). Each panel runs in about 3 s with less than 1 GB RAM.

Outputs per panel (`fig7A`, `fig7B`, plus `glm121_plus4s` and `glm122_plus6s` with `--all`):
- `.txt`: the graph in Tetrad text format.
- `.edges.tsv`: the edge list.
- `.dot`, `.png`, `.svg`: the rendered graph.
- `.params.json`: the exact settings, the dataset count and the runtime.
- `.compare.txt`: present only with `--compare`.

## Inputs
- 7A uses `GLM_109/`, the beta series at theory-update onset.
- 7B uses `GLM_120/`, the same events shifted by +2 s.
- GLM 121 (+4 s) and GLM 122 (+6 s) were also run in the GUI but do not appear in the paper.

Each input directory holds 32 per-subject TSVs. Each file has a header of 12 ROIs (`IFGtriang IFGoperc MFG SFG SMA SOG
IOG MOG FFG LING CAL CUN`) and one row per theory update, 1770 rows in total. The files were produced by
`~/mat_vgdl/get_betas_for_tetrad.m`. The runner loads the files in lexicographic filename order, which is the order
used in the GUI. The data are used raw: no standardization and no centering beyond what the SEM BIC covariance does.

## Exact settings (from the deserialized session)
- Algorithm: `edu.cmu.tetrad.algcomparison.algorithm.multi.ImagesSemBic`, "IMaGES for continuous variables (using
  the SEM BIC score)". Internally this is `Fges(new SemBicScoreImages(datasets))`.
- Parameters:
  - `penaltyDiscount = 1.0`
  - `semBicStructurePrior = 0.0`
  - `semBicRule = 1`
  - `numberResampling = 0` (no bootstrap)
  - no background knowledge (empty knowledge)
- Other stored values: `faithfulnessAssumed = true`, `symmetricFirstStep = false`, `maxDegree = 100`,
  `parallelism = 1`, `randomSelectionSize = 32`. In 6.9.0, `ImagesSemBic.search()` reads only `penaltyDiscount`,
  `verbose` and the resampling parameters. It does not forward the other FGES settings, so FGES defaults apply
  either way.
- Output: a CPDAG. `-->` is a directed edge and `---` is an undirected (unoriented) edge.

## Validation: GUI session graph vs headless graph

The reference graphs were extracted from `~/py_vgdl/tetrad/*.tet` by `src/ExtractSession.java`. Each `.tet` file is
a plain Java-serialized `TetradMetadata` followed by a `SessionWrapper`, so no `DecompressibleInputStream` is needed.

| Panel | GUI search box (data box) | Headless vs session | Edges (directed / undirected) |
|---|---|---|---|
| **7A** | `YES!` (GLM109) | **IDENTICAL** | 30 (25 / 5) |
| **7B** | `YES!` (GLM120) | **IDENTICAL** | 26 (21 / 5) |
| GLM121 (+4 s) | `YES` | IDENTICAL | 23 (18 / 5) |
| GLM122 (+6 s) | `YES!!` | IDENTICAL | 27 (25 / 2) |
| (not in paper) | `Search2` (GLM109 + temporal-tier knowledge) | IDENTICAL with `--tiers "CAL CUN\|FFG IOG LING MOG SOG\|IFGoperc IFGtriang MFG SFG SMA"` | 26 |
| (not in paper) | `Search3` (GLM109_PreCG, 13 ROIs) | IDENTICAL | 26 |

The comparison covers the node set, adjacencies and endpoint marks.

Other checks:
- **Session data matches the files on disk.** The 32×5 datasets embedded in the session match the files in
  `GLM_{109,120,121,122,109_PreCG}/` exactly (max abs diff 0), with the same filenames and the same order.
- **Session graphs are stable across sessions.** Each graph is identical in all three sessions
  (`_109_122`, `_109_122_120`, `_109_122_120_121`). The earlier session `GLM_109/theory_change_flag.tet` also gives
  the same 7A graph and the same knowledge-constrained graph.
- **The run is deterministic.** Repeated runs are byte-identical, and shuffling the order of the 32 datasets (3 seeds)
  gives the same graphs.
- **Mapping to the paper.** The two `YES!` boxes give 7A and 7B. The 7A graph runs top-down (prefrontal to
  occipitotemporal to CAL/CUN), as the Results describe. The 7B graph has bottom-up edges (CUN to IFGtriang/SOG/IOG,
  FFG to IFGoperc, IOG to IFGoperc). `Search2` forces a bottom-up temporal ordering through knowledge, so it cannot
  be Fig 7A.

## Uncertain / not verified
- **Layout in the published figure.** The published panels may have been laid out or redrawn by hand. Our images use
  Graphviz with cosmetic rank rows (PFC, then occipitotemporal, then early visual). We did not compare against a
  bitmap of the published figure because none is on disk (`svg/figure7/` is empty). Check edge by edge against the
  paper PDF.
- **Other Tetrad versions.** Results depend on Tetrad 6.9.0, whose release notes say the SEM BIC score and FGES were
  revised in that release. Tetrad 7.x (Maven Central) is untested and likely to differ.

## Tetrad jar: license and availability
- **License.** The jar is `tetrad-gui-6.9.0-launch.jar`, 54,732,713 bytes, sha256
  `e6d3538333d858fb6d9d2bab2a55de39f325ae5ec749d34f02f03e71b7ee25d8`.
  - Tetrad is **GPL v2**: the license text is at `resources/license` inside the jar.
  - The fat jar also bundles third-party libraries, for example under Apache-2.0 (`META-INF/LICENSE.txt`).
- **Download availability.** There is no longer an official binary download for 6.9.0:
  - The jar was published to CMU/CCD's own Nexus, according to the pom embedded in the jar:
    `https://cloud.ccd.pitt.edu/nexus/content/repositories/releases/edu/cmu/tetrad-gui/6.9.0/`. That host does not
    respond as of 2026-12.
  - Maven Central (`io.github.cmu-phil:tetrad-gui`) starts at 7.1.0.
  - The GitHub release https://github.com/cmu-phil/tetrad/releases/tag/v6.9.0 (2021-05-03) has **no binary assets**.
    It has source only: https://github.com/cmu-phil/tetrad/archive/refs/tags/v6.9.0.tar.gz
- **Recommendation: bundle the jar** under `lib/tetrad-gui-6.9.0-launch.jar`.
  - GPL v2 allows redistributing it verbatim if you include the license text and point to the corresponding source
    (the v6.9.0 tag above).
  - `run_fig7.sh` checks the sha256.
  - The only alternative is building from the v6.9.0 source tag, which is untested here. Its Maven build points at
    the defunct CCD repository.
  - Our own sources in `src/` link against Tetrad, so release them under a GPL-compatible license.

## Files
- `run_fig7.sh`: compiles `src/`, runs 7A/7B (and optionally 121/122), renders PNG/SVG, and optionally compares the
  results with `reference/`.
- `extract_reference.sh`: deserializes `.tet` sessions into `reference/<session>/`.
- `src/RunImages.java`: the headless IMaGES runner.
- `src/ExtractSession.java`: the session extractor.
- `src/CompareGraphs.java`: the edge-set comparison.
- `reference/<session>/`: per search box, `.txt`, `.json` (parameters, knowledge, data box, edges), `.dot` and
  `.png`. `session_dump.txt` gives the full box/parent structure and dataset fingerprints. Use the files whose names
  contain `YESX__from_GLM109` (7A) and `YESX__from_GLM120` (7B). File names encode the box name with `!` replaced
  by `X`, plus the parent boxes.
- `out/`: example outputs from `./run_fig7.sh ~/py_vgdl/tetrad out --all --compare` (graphs and images only, no data).
