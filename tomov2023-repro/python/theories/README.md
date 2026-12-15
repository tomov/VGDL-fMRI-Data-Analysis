> **Release note.** Copied from the 2026-12-14 audit prototype. In the release, Mongo access uses the
> `TOMOV2023_MONGO_*` variables (`repro_mongo.py`) instead of `MONGO_HOST`, and `validate_theory_str.py` reads the
> pickles from `$TOMOV2023_THEORIES_DIR`. The approach/avoid valence table is `hrr/sprite_valence.py`
> (singular; tracked in py_vgdl since d4920f03), so the 'not found' remark below is outdated. Kernels from
> these strings: `hrr/hrr_kernel_from_theory_strings.py`.

# EMPA theories: compact theory strings instead of 200 GB pickles

Prototype for the Tomov et al. 2023 (Neuron) reproducibility release (OpenNeuro ds004323).
Full audit, numbers, and validation results: `~/repro_release/audit/theories.md`.

**Validation:** the v2 export of `cannon_repro_regressors` reproduces the full-mode HRR gameDesc of every frame (1,597,728/1,597,728, all 32 subjects) exactly; per-subject `*_validation.json` ship with the data.

## Background

`fmri_agentReplay.py` (py_vgdl, branch `refactor_fMRI_cannon`) replays every human play
through EMPA and, per frame, logs `regressors['theory']` = deep copy of the MAP Theory
object, and `regressors['theory_str']` = `Theory.display(as_string=True)`.
The Theory list is cloudpickled to `VGDL/theories*/theory_<play_key>_<ts>.pickle`
(~31 MB/play, 206 GB total for `theories_cannon_repro_regressors`) and the
string list stays inside the MongoDB regressor doc (3.7 GB raw, **26 MB after per-play
deduplication, ~3.5 MB compressed**).

Downstream, `HRR.py:gen_subject_HRRs` only uses each Theory to produce VGDL text
(`writeTheoryToTxt`) -> `getGameDescriptionFromLines` -> `SubjectHRR.embedGame`.
Change-flag regressors (`theory_change_flag`, etc.) are stored as booleans in Mongo and never
read from the pickles.

## Files

| file | what |
|---|---|
| `export_theory_strings.py` | Mongo (read-only) -> `theory_strings_<coll>_subj-XX.jsonl.gz`, one record per play: deduplicated `theory_dict` + `frames` = `[[theory_idx, frame, playback_ts], ...]` + bit-string change flags. Python 2 (pymongo). |
| `theory_from_string.py` | Pure-Python (2.7/3.x, no VGDL/pygame) converter: `parse_theory_str`, `theory_to_vgdl_lines` (mirrors `writeTheoryToTxt`), `game_desc` (= HRR `getGameDescriptionFromLines` output, the exact input of `embedGame`), `change_flags`, `canonical`, release reader `iter_release` / `frames_with_strings`. |
| `validate_theory_str.py` | Compares, frame by frame, pickle-derived vs string-derived quantities for one subject/run (needs the pickles, Mongo, and the `refactor_fMRI_cannon` code). |
| `probe_mongo.py`, `survey_theory_str.py`, `list_collections.py`, `inspect_pickle.py` | read-only survey helpers used for the audit. |

## Usage

```python
import theory_from_string as tfs
for rec in tfs.iter_release('theory_strings_cannon_repro_regressors_subj-01.jsonl.gz'):
    for theory_str, frame, playback_ts in tfs.frames_with_strings(rec):
        ts = playback_ts - rec['run_start_ts']                      # as HRR.gen_subject_HRRs
        gd = tfs.game_desc(theory_str, rec['game_name'], approach_avoid=False,
                           sprite_params=SPRITE_PARAMS)               # see limitations
        # feed gd to HRR.SubjectHRR.embedGame(gd, normalize, concat, novelty)
```

## Limitations (see audit for measured rates)

* `theory_str` has no induced sprite parameters (speed, cooldown, orientation, fleeing,
  spawner stype ...). These enter only the *full-mode* sprite HRR (main-paper
  `HRR_cannon_repro_subject_kernel_*`). Supply them via a small `sprite_params` table
  (`'COLOR|vgdl.ontology.Type' -> 'Type color=.. speed=..'`) extracted once from the pickles.
* Precondition operator/number is not in the string (`'new precondition for X'`); the sign of
  `limit` for `killIfHasLess`/`killIfOtherHasMore` is inferred assuming `num=0`.
* HRR vectors/kernels are random draws (unseeded `np.random`, 100 samples), so they are
  reproducible only in distribution; the deterministic, checkable object is the gameDesc.
* `sprite_valences.py` (needed for the approach/avoid HRRs of the R1 revision) is not in any
  git branch of py_vgdl and was not found; must be recovered separately.
