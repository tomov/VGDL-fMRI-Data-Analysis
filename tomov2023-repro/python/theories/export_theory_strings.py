# Export compact per-frame EMPA theory strings from MongoDB (read-only) to gzipped JSONL,
# one file per subject, one JSON record per play (level attempt):
#
# {"play_key": "5e69...", "subj_id": "1", "run_id": 1, "block_id": 0, "instance_id": 0, "play_id": 0,
#  "game_name": "vgfmri3_chase", "level_id": 0, "run_start_ts": 1583940000.1, "reg_doc_id": "61e1...", "reg_ts": 1642173707.5,
#  "theory_dict": ["<theory_str 0>", "<theory_str 1>", ...],          # unique theory_str in order of first appearance
#  "frames": [[theory_idx, frame, playback_ts], ...],                # one per frame == regressors.theory_str / pickled regressors.theory
#  "flags": {"theory_change_flag": "0010..", "sprite_change_flag": "...", "interaction_change_flag": "...", "termination_change_flag": "..."}}
#
# Same document selection as HRR.gen_subject_HRRs: plays with run_id < 7 sorted by start_time,
# latest cannon_repro_regressors doc per play_key (sort ts desc).
#
# usage: MONGO_HOST=<node> python export_theory_strings.py <outdir> <subj_id> [<subj_id> ...]
#        (collection defaults to cannon_repro_regressors; set COLL=empa_regressors to export that one)
import os, sys, json, gzip
from pymongo import MongoClient

coll = os.environ.get('COLL', 'cannon_repro_regressors')
from repro_mongo import get_db
db = get_db()  # REPRO
outdir = sys.argv[1]
FLAGS = ['theory_change_flag', 'sprite_change_flag', 'interaction_change_flag', 'termination_change_flag']

def compact(r):
    ts = r['regressors'].get('theory_str', [])
    idx, d, frames = {}, [], []
    for s, fr, pts in ts:
        if s not in idx:
            idx[s] = len(d)
            d.append(s)
        frames.append([idx[s], fr, pts])
    flags = dict((f, ''.join('1' if x[0] else '0' for x in r['regressors'].get(f, []))) for f in FLAGS)
    return {'reg_doc_id': str(r['_id']), 'reg_ts': r.get('ts'), 'theory_dict': d, 'frames': frames, 'flags': flags}


# one sequential scan of the collection (play_key/subj_id are not indexed); compact each doc immediately;
# keep the latest doc per play_key, as HRR.py does (sort ts desc, take first)
subjects = set(sys.argv[2:])
proj = dict([('ts', 1), ('play_key', 1), ('subj_id', 1), ('regressors.theory_str', 1)] + [('regressors.' + f, 1) for f in FLAGS])
latest = {}
for r in db[coll].find({}, proj, no_cursor_timeout=True).batch_size(20):
    if r.get('subj_id') not in subjects:
        continue
    k = r['play_key']
    if k not in latest or r.get('ts', 0) > latest[k]['reg_ts']:
        latest[k] = compact(r)
print 'scanned', coll, 'kept', len(latest)
sys.stdout.flush()

for subj_id in sys.argv[2:]:
    fn = os.path.join(outdir, 'theory_strings_%s_subj-%02d.jsonl.gz' % (coll, int(subj_id)))
    n_play = n_frames = n_missing = 0
    plays = list(db.plays.find({'subj_id': subj_id, 'run_id': {'$lt': 7}},
                               {'_id': 1, 'run_id': 1, 'block_id': 1, 'instance_id': 1, 'play_id': 1, 'game_name': 1,
                                'level_id': 1, 'run_start_ts': 1}).sort('start_time'))
    with gzip.open(fn + '.tmp', 'wb') as out:
        for p in plays:
            if p['_id'] not in latest:
                n_missing += 1
                continue
            c = latest[p['_id']]
            rec = {'play_key': str(p['_id']), 'subj_id': subj_id, 'run_id': p['run_id'], 'block_id': p.get('block_id'),
                   'instance_id': p.get('instance_id'), 'play_id': p.get('play_id'), 'game_name': p.get('game_name'),
                   'level_id': p.get('level_id'), 'run_start_ts': p.get('run_start_ts')}
            rec.update(c)
            out.write((json.dumps(rec, separators=(',', ':')) + '\n').encode('utf8'))
            n_play += 1
            n_frames += len(c['frames'])
    os.rename(fn + '.tmp', fn)
    print 'subj', subj_id, 'plays', n_play, 'frames', n_frames, 'plays without regressor doc', n_missing, 'bytes', os.path.getsize(fn)
    sys.stdout.flush()
