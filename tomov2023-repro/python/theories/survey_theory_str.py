# Read-only survey: per regressor doc, number of frames, theory_str bytes, unique theory_str count,
# and the pickle basename it points to. Writes one TSV per collection.
# usage: MONGO_HOST=<node> python survey_theory_str.py <outdir>
import os, sys, zlib
from pymongo import MongoClient

from repro_mongo import get_db  # REPRO
outdir = sys.argv[1]
db = get_db()

for coll in ['cannon_repro_regressors', 'regressors', 'empa_regressors']:
    out = open(os.path.join(outdir, 'survey_%s.tsv' % coll), 'w')
    out.write('doc_id\tplay_key\tsubj_id\trun_id\tblock_id\tinstance_id\tplay_id\tgame_name\tts\tn_theory_str\tn_unique\tbytes_raw\tbytes_unique\tbytes_zlib_unique\tn_theory_change\ttheory_basename\n')
    proj = {'play_key': 1, 'subj_id': 1, 'run_id': 1, 'block_id': 1, 'instance_id': 1, 'play_id': 1, 'game_name': 1, 'ts': 1,
            'regressors.theory_str': 1, 'regressors.theory_filename': 1, 'regressors.theory_change_flag': 1}
    for d in db[coll].find({}, proj, no_cursor_timeout=True).batch_size(20):
        r = d.get('regressors', {})
        ts = r.get('theory_str', [])
        strs = [x[0] for x in ts]
        uniq = []
        seen = set()
        for s in strs:
            if s not in seen:
                seen.add(s)
                uniq.append(s)
        braw = sum(len(s.encode('utf8')) for s in strs)
        buniq = sum(len(s.encode('utf8')) for s in uniq)
        bz = len(zlib.compress(u'\x00'.join(uniq).encode('utf8'), 9)) if uniq else 0
        nchg = sum(1 for x in r.get('theory_change_flag', []) if x[0])
        tf = os.path.basename(r.get('theory_filename', '') or '')
        out.write('\t'.join(str(v) for v in [d['_id'], d.get('play_key'), d.get('subj_id'), d.get('run_id'), d.get('block_id'),
                  d.get('instance_id'), d.get('play_id'), d.get('game_name'), d.get('ts'), len(strs), len(uniq), braw, buniq, bz, nchg, tf]) + '\n')
    out.close()
    print 'done', coll
    sys.stdout.flush()
