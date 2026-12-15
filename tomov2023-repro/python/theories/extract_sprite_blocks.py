# Add the exact per-frame SpriteSet (learned sprite parameters) to a theory-strings release file, and
# validate that the full-mode HRR input (gameDesc, approachAvoid=False) rebuilt from the release file
# equals the one HRR.py computes from the theory pickles, for every frame.
#
# Why: theory_str (Theory.display) has no induced sprite parameters (speed, cooldown, fleeing, stype, ...),
# and these change within a game, so no static table can restore them. Here we run the original
# writeTheoryToTxt on each pickled Theory (exactly as HRR.gen_subject_HRRs does) and store the verbatim
# SpriteSet body, deduplicated per play:
#     rec['sprite_dict'] = [sprite_block_0, sprite_block_1, ...]      (one sprite line per text line)
#     rec['frames']      = [[theory_idx, frame, playback_ts, sprite_idx], ...]
# Everything else in the record is copied unchanged from the v1 file (export_theory_strings.py).
#
# Validation (after writing): re-read the written file and, for every frame, compare
#   theory_from_string.game_desc(theory_str, game, approach_avoid=False, sprite_block=...)
# with HRR.getGameDescriptionFromLines(writeTheoryToTxt(pickled Theory), game, False) (exec'd verbatim from
# HRR.py), as order-free canonical forms. Also checks Theory.display()==theory_str and frame/ts equality.
#
# usage (Python 2.7, pedro env; needs MongoDB for plays.game_str/level_str):
#   TOMOV2023_MONGO_HOST=<node> TOMOV2023_THEORIES_DIR=<dir with theory_*.pickle> \
#   python extract_sprite_blocks.py <py_vgdl_cannon_dir> <v1_in.jsonl.gz> <v2_out.jsonl.gz> <subj_id>
import os, sys, ast, json, time, copy, gzip, glob, collections, logging
sys.path.insert(0, sys.argv[1])
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('SDL_VIDEODRIVER', 'dummy')
import cPickle
from vgdl import core
from vgdl.EMPA import Agent
from vgdl.environment import Environment
from vgdl.hyperparameters import hyperparameter_sets
from vgdl.theory_template import writeTheoryToTxt, generateSymbolDict
import theory_from_string as tfs
from repro_mongo import get_db

PYV, IN, OUT, SUBJ = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
PICKLE_DIR = os.environ['TOMOV2023_THEORIES_DIR']
logging.disable(logging.CRITICAL)
if not os.path.isdir('theory_files'):
    os.makedirs('theory_files')  # writeTheoryToTxt writes a scratch .py_auto file here (cwd)

src = open(os.path.join(PYV, 'HRR.py')).read()
fn_node = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'getGameDescriptionFromLines'][0]
ns = {'logging': logging, 'sprite_valences': {}, 'embed': None}
exec(compile(ast.Module(body=[fn_node]), 'HRR.py', 'exec'), ns)
orig_gd = ns['getGameDescriptionFromLines']


def sprite_block_of(gameString):
    lines, on = [], False
    for l in gameString.split('\n'):
        st = l.strip()
        if st == 'SpriteSet':
            on = True
            continue
        if st in ('InteractionSet', 'TerminationSet', 'LevelMapping'):
            if on:
                break
        if on and st:
            lines.append(st)
    return '\n'.join(lines)


db = get_db()
subj = db.subjects.find_one({'subj_id': SUBJ})
plays = dict((p['_id'].__str__(), p) for p in db.plays.find(
    {'subj_id': SUBJ}, {'game_id': 1, 'game_str': 1, 'level_str': 1, 'game_name': 1}))

C = collections.Counter()
examples = collections.defaultdict(list)


def ex(k, v):
    C[k] += 1
    if len(examples[k]) < 3:
        examples[k].append(v)


expected = {}  # (play_key, theory_idx, sprite_idx) -> set(canonical full gameDesc from pickle)
t0 = time.time()
tmp = OUT + '.tmp'
with gzip.open(tmp, 'wb') as out:
    for rec in tfs.iter_release(IN):
        pk = rec['play_key']
        play = plays[pk]
        game_name = subj['games'][play['game_id']]['name']
        assert game_name == rec['game_name']
        bn = 'theory_%s_%s.pickle' % (pk, str(rec['reg_ts']))
        fn = os.path.join(PICKLE_DIR, bn)
        if not os.path.exists(fn):
            cands = glob.glob(os.path.join(PICKLE_DIR, 'theory_%s_*.pickle' % pk))
            assert len(cands) == 1, (pk, cands)
            fn = cands[0]
            C['pickle_by_glob'] += 1
        with open(fn, 'rb') as f:
            th = cPickle.load(f)
        if len(th) != len(rec['frames']):
            ex('len_mismatch', {'pk': pk, 'pickle': len(th), 'rec': len(rec['frames'])})
        task_ID = 'subj={}'.format(SUBJ)
        agent = Agent('full', game_name, hyperparameter_sets=hyperparameter_sets, hyperparameter_index='short-term',
                      metacontroller_index=0, IW_k=1, extra_atom_allowed=True, task_ID=task_ID)
        env = Environment(game_name, agent, task_ID=task_ID, produce_printout=False)
        env.gameString, env.levelString = play['game_str'], play['level_str']
        env.playback_states = env.playback_keystates = None
        env.initializeEnvironment()
        symbolDict = generateSymbolDict(env.environment)

        sidx, sdict, frames = {}, [], []
        for i, (ti, fr, pts) in enumerate(rec['frames']):
            T, pfr, ppts = th[i]
            C['frames'] += 1
            if pfr != fr or abs(ppts - pts) > 1e-6:
                ex('frame_ts_neq', {'pk': pk, 'i': i})
            if T.display(as_string=True) != rec['theory_dict'][ti]:
                ex('display_neq', {'pk': pk, 'i': i})
            Tc = copy.deepcopy(T)  # writeTheoryToTxt mutates the theory
            gameString, _, _ = writeTheoryToTxt(env.environment, Tc, symbolDict, './theory_files/x_%s.py_auto_HRR' % SUBJ)
            sb = sprite_block_of(gameString)
            if sb not in sidx:
                sidx[sb] = len(sdict)
                sdict.append(sb)
            si = sidx[sb]
            frames.append([ti, fr, pts, si])
            o_full = tfs.canonical_game_desc(orig_gd(gameString.replace('\t', '    ').split('\n'), game_name, False))
            expected.setdefault((pk, ti, si), set()).add(o_full)
        rec['frames'] = frames
        rec['sprite_dict'] = sdict
        rec['format'] = 'v2: frames=[theory_idx, frame, playback_ts, sprite_idx]'
        out.write((json.dumps(rec, separators=(',', ':')) + '\n').encode('utf8'))
        C['plays'] += 1
        C['unique_sprite_blocks'] += len(sdict)
        print 'play', pk, game_name, 'frames', len(frames), 'sprite blocks', len(sdict), 'elapsed %.0f' % (time.time() - t0)
        sys.stdout.flush()
os.rename(tmp, OUT)

# validation: rebuild from the written release file only
for k, v in expected.items():
    if len(v) > 1:
        ex('ambiguous_key', {'key': k, 'n': len(v)})
for rec in tfs.iter_release(OUT):
    cache = {}
    for (ti, fr, pts, si) in rec['frames']:
        key = (rec['play_key'], ti, si)
        if key not in cache:
            gd = tfs.game_desc(rec['theory_dict'][ti], rec['game_name'], False, sprite_block=rec['sprite_dict'][si])
            cache[key] = tfs.canonical_game_desc(gd)
        exp = expected[key]
        if len(exp) == 1 and cache[key] in exp:
            C['full_exact_eq'] += 1
        else:
            ex('full_neq', {'pk': rec['play_key'], 'frame': fr, 'theory_str': rec['theory_dict'][ti],
                            'sprites': rec['sprite_dict'][si], 'orig': [repr(o) for o in exp][:2], 'str': repr(cache[key])})

summary = {'subj_id': SUBJ, 'counts': dict(C), 'examples': dict(examples),
           'bytes_v1': os.path.getsize(IN), 'bytes_v2': os.path.getsize(OUT), 'elapsed_s': time.time() - t0}
json.dump(summary, open(OUT.replace('.jsonl.gz', '_validation.json'), 'w'), indent=1, default=str)
print 'DONE', json.dumps(summary['counts'], indent=1), 'bytes v1', summary['bytes_v1'], 'v2', summary['bytes_v2']
