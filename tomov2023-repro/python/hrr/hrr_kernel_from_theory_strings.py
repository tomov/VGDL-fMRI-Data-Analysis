"""HRR GP kernels from the released EMPA theory strings (no MongoDB, no theory pickles).

Release-time equivalent of `HRR.py --type=kernel` (gen_and_save_subject_kernels_batched -> gen_subject_HRRs).
The only difference is where the per-frame gameDesc comes from:
  original: theory pickle -> vgdl writeTheoryToTxt -> HRR.getGameDescriptionFromLines
  here:     theory_strings_<coll>_subj-XX.jsonl.gz -> theories/theory_from_string.game_desc
Everything after the gameDesc (SubjectHRR.embedGame, convolve_HRRs, gen_subject_kernels, saved fields)
is HRR.py's own code.

* --approach-avoid=1 (R1 approach/avoid kernels, Fig S4H): gameDescs match the pickle route exactly
  (validated frame-by-frame, see theories/README.md).
* --approach-avoid=0 (main-paper "cannon_repro" kernels, Fig S2/S8): needs the v2 release files
  (per-frame 'sprite_dict', extracted from the pickles by theories/extract_sprite_blocks.py), because theory
  strings lack the induced sprite parameters, which change within a game. With v2 files the gameDescs match the
  pickle route exactly (validated frame-by-frame). --sprite-params (static table) is a legacy approximation.
HRR token vectors are unseeded random draws (as in the original), so kernels match only in distribution;
--seed makes a run repeatable.

Python 2.7 (imports HRR.py). Example (subject 1, run 1 only, 2 samples):
  python hrr_kernel_from_theory_strings.py --theory-strings theory_strings_cannon_repro_regressors_subj-01.jsonl.gz \
      --subj-id 1 --runs 1 --nsamples 2 --batch-size 2 --out-dir /tmp/hrr
"""
from __future__ import print_function

import argparse
import json
import os
import time

import numpy as np
import scipy.io

import HRR
import theory_from_string as tfs
from sprite_valence import sprite_valences


def subject_HRRs(recs, nsamples, K, N, E, normalize, concat, novelty, approach_avoid, sprite_params):
    """mirror of HRR.gen_subject_HRRs over release records (already in start_time order)"""
    samples = [HRR.SubjectHRR(K, N, E) for _ in range(nsamples)]
    out = dict((k, [[] for _ in range(nsamples)]) for k in ['theory', 'sprite', 'interaction', 'termination', 'novelty'])
    ts, run_id, play_key, frame, block_ons_idx, block_offs_idx = [], [], [], [], [], []
    last_block_id = None
    gd_cache = {}
    for rec in recs:
        if last_block_id != rec['block_id']:
            if last_block_id is not None:
                block_offs_idx.append(len(ts))
            block_ons_idx.append(len(ts))
            last_block_id = rec['block_id']
        for theory_str, sprite_block, fr, pts in tfs.frames_with_sprites(rec):
            key = (rec['game_name'], theory_str, sprite_block)
            if key not in gd_cache:
                if sprite_block is not None:
                    kw = {'sprite_block': sprite_block}  # v2 release: exact per-frame sprite parameters
                elif sprite_params:
                    kw = {'sprite_params': sprite_params}  # approximate static table (legacy)
                else:
                    kw = {}
                gd_cache[key] = tfs.game_desc(theory_str, rec['game_name'], approach_avoid, sprite_valences, **kw)
            gd = gd_cache[key]
            for j in range(nsamples):
                h = samples[j].embedGame(gd, normalize, concat, novelty)
                for k, v in zip(['theory', 'sprite', 'interaction', 'termination', 'novelty'], h):
                    out[k][j].append(v)
            frame.append(fr)
            ts.append(pts - rec['run_start_ts'])
            play_key.append(rec['play_key'])
            run_id.append(rec['run_id'])
    block_offs_idx.append(len(ts))
    return out, ts, run_id, play_key, frame, block_ons_idx, block_offs_idx


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--theory-strings', required=True, help='theory_strings_<coll>_subj-XX.jsonl.gz')
    p.add_argument('--subj-id', required=True)
    p.add_argument('--runs', default='', help='comma-separated run ids (default: all runs < 7, as HRR.py)')
    p.add_argument('--K', type=int, default=10)
    p.add_argument('--N', type=int, default=10)
    p.add_argument('--E', type=float, default=0.05)
    p.add_argument('--nsamples', type=int, default=100)
    p.add_argument('--batch-size', type=int, default=10)
    p.add_argument('--normalize', type=int, default=1)
    p.add_argument('--concat', type=int, default=0)
    p.add_argument('--novelty', type=int, default=1)
    p.add_argument('--approach-avoid', type=int, default=1)
    p.add_argument('--sprite-params', default=None, help='JSON sprite-parameter table (needed for --approach-avoid=0)')
    p.add_argument('--seed', type=int, default=None)
    p.add_argument('--out-dir', default=os.environ.get('TOMOV2023_OUT_DIR', '.'))
    a = p.parse_args()
    if a.seed is not None:
        np.random.seed(a.seed)
    if not a.approach_avoid and not a.sprite_params:
        print('NOTE: full mode needs v2 theory-strings files (with sprite_dict); v1 files lack sprite parameters')
    sprite_params = json.load(open(a.sprite_params)) if a.sprite_params else None
    runs = set(int(r) for r in a.runs.split(',') if r)

    recs = [r for r in tfs.iter_release(a.theory_strings)
            if str(r['subj_id']) == str(a.subj_id) and r['run_id'] < 7 and (not runs or r['run_id'] in runs)]
    recs.sort(key=lambda r: (r['run_id'], r['block_id'], r['instance_id'], r['play_id']))
    assert recs, 'no plays selected'
    if not a.approach_avoid and not sprite_params:
        assert all('sprite_dict' in r for r in recs), 'full mode needs v2 files (sprite_dict); see theories/extract_sprite_blocks.py'
    assert a.nsamples % a.batch_size == 0
    print('subject %s: %d plays, %d frames' % (a.subj_id, len(recs), sum(len(r['frames']) for r in recs)))

    sigma_w = 1
    kernels = dict((k, []) for k in ['theory', 'sprite', 'interaction', 'termination', 'novelty'])
    Xx = {}
    t0 = time.time()
    for b in range(a.nsamples // a.batch_size):
        hrrs, ts, run_id, play_key, frame, bon, boff = subject_HRRs(
            recs, a.batch_size, a.K, a.N, a.E, a.normalize, bool(a.concat), bool(a.novelty), bool(a.approach_avoid), sprite_params)
        for k in kernels:
            Ks, r_id, X, _ = HRR.gen_subject_kernels(a.subj_id, hrrs[k], ts, run_id, bon, boff, sigma_w)
            kernels[k].append(Ks)
            Xx[k] = X
        print('batch %d done (%.1f s)' % (b, time.time() - t0))

    d = {'r_id': r_id, 'ts': ts, 'block_ons_idx': bon, 'block_offs_idx': boff, 'K': a.K, 'N': a.N, 'E': a.E,
         'normalize': a.normalize, 'sigma_w': sigma_w, 'nsamples': a.nsamples, 'subj_id': str(a.subj_id),
         'source': 'theory_strings:' + os.path.basename(a.theory_strings)}
    for k in kernels:
        allK = np.concatenate(kernels[k], axis=0)
        d[k + '_kernel'] = np.mean(allK, axis=0)
        d[k + '_kernel_std'] = np.std(allK, axis=0)
        d[k + '_Xx'] = Xx[k]
    prefix = 'HRR_approach_avoid_subject_kernel' if a.approach_avoid else 'HRR_cannon_repro_subject_kernel'
    suffix = '' if not runs else '_runs=' + '-'.join(str(r) for r in sorted(runs))
    fn = os.path.join(a.out_dir, prefix + '_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d_sigma_w=%.3f_norm=%d_concat=%d_novelty=%d%s.mat' % (
        a.subj_id, a.K, a.N, a.E, a.nsamples, sigma_w, a.normalize, a.concat, a.novelty, suffix))
    if not os.path.isdir(a.out_dir):
        os.makedirs(a.out_dir)
    scipy.io.savemat(fn, d)
    print('saved', fn, 'theory_kernel', d['theory_kernel'].shape, 'theory_Xx', d['theory_Xx'].shape)


if __name__ == '__main__':
    main()
