# Validate theory_from_string against the cloudpickled theories for one subject (optionally one run).
#
# For every frame of every play:
#   A) pickle Theory.display(as_string=True) == Mongo theory_str ?  (+ frame / playback_ts equal?)
#   B) HRR input, original path:   pickle Theory -> writeTheoryToTxt (as HRR.gen_subject_HRRs) ->
#                                   HRR.getGameDescriptionFromLines (exec'd from HRR.py source)
#      HRR input, string path:     theory_str -> theory_from_string.game_desc
#      compared as order-free canonical forms, for
#        - approach/avoid mode (Neuron R1 kernels; uses only sprite name+color) and
#        - full mode (main-paper HRR_cannon_repro kernels; needs induced sprite params)
#          * full mode w/o sprite params, and
#          * full mode with a per-(game,color,vgdlType) sprite-param table learned from the pickles
#   C) interaction/termination/theory change flags recomputed from theory_str vs flags stored in Mongo
#
# usage: MONGO_HOST=<node> python validate_theory_str.py <py_vgdl_cannon_dir> <outdir> <subj_id> [run_id]
import os, sys, ast, json, time, copy, collections, logging, traceback
sys.path.insert(0, sys.argv[1])
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('SDL_VIDEODRIVER', 'dummy')
import cPickle
import numpy as np
from pymongo import MongoClient
from vgdl import core
from vgdl.EMPA import Agent
from vgdl.environment import Environment
from vgdl.hyperparameters import hyperparameter_sets
from vgdl.theory_template import writeTheoryToTxt, generateSymbolDict
import theory_from_string as tfs

PYV, OUT, SUBJ = sys.argv[1], sys.argv[2], sys.argv[3]
RUN = int(sys.argv[4]) if len(sys.argv) > 4 else None
PICKLE_DIR = os.path.join(os.environ['TOMOV2023_THEORIES_DIR'], '')  # REPRO: dir with theory_*.pickle (theories_cannon_repro_regressors/)
logging.disable(logging.CRITICAL)

# --- original getGameDescriptionFromLines, exec'd verbatim from HRR.py (git branch refactor_fMRI_cannon)
STUB_VAL = {}  # synthetic valences: the AA mode only depends on color, so any partition tests equivalence
src = open(os.path.join(PYV, 'HRR.py')).read()
fn_node = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'getGameDescriptionFromLines'][0]
ns = {'logging': logging, 'sprite_valences': STUB_VAL, 'embed': None}
exec(compile(ast.Module(body=[fn_node]), 'HRR.py', 'exec'), ns)
orig_gd = ns['getGameDescriptionFromLines']


def stub_valences(game_name):
    if game_name not in STUB_VAL:
        STUB_VAL[game_name] = {'approach_colors': ['RED', 'BROWN', 'GOLD', 'GREEN', 'LIGHTGREEN'],
                               'avoid_colors': ['DARKBLUE', 'PURPLE', 'ORANGE', 'WHITE', 'PINK']}


from repro_mongo import get_db
db = get_db()  # REPRO
subj = db.subjects.find_one({'subj_id': SUBJ})
q = {'subj_id': SUBJ, 'run_id': {'$lt': 7}}
if RUN:
    q['run_id'] = RUN
pks = [p['_id'] for p in db.plays.find(q, {'_id': 1}).sort('start_time')]

# prefetch regressor docs for the subject in one query (play_key is not indexed); latest per play_key
REGS = {}
for r in db.cannon_repro_regressors.find({'subj_id': SUBJ}).batch_size(5):
    if r['play_key'] in pks and (r['play_key'] not in REGS or r['ts'] > REGS[r['play_key']]['ts']):
        REGS[r['play_key']] = r
print 'prefetched', len(REGS), 'regressor docs for', len(pks), 'plays'
sys.stdout.flush()

tag = 'subj%s%s' % (SUBJ, '_run%d' % RUN if RUN else '')
out = open(os.path.join(OUT, 'validate_%s.jsonl' % tag), 'w')
C = collections.Counter()
examples = collections.defaultdict(list)
sprite_table = collections.defaultdict(collections.Counter)  # (game, color, vgdlType) -> Counter(sprite line remainder)


full_by_str = collections.defaultdict(set)
C_frames_by_str = collections.Counter()
name2col_by_game = {}
EXT_TABLE = json.load(open(os.environ['SPRITE_TABLE'])) if os.environ.get('SPRITE_TABLE') else None


def ex(key, val):
    C[key] += 1
    if len(examples[key]) < 3:
        examples[key].append(val)


t0 = time.time()
for pk in pks:
    play = db.plays.find_one({'_id': pk}, {'subj_id': 1, 'run_id': 1, 'block_id': 1, 'game_id': 1, 'game_str': 1, 'level_str': 1,
                                          'run_start_ts': 1, 'game_name': 1})
    if pk not in REGS:
        C['play_no_reg'] += 1
        continue
    reg = REGS[pk]['regressors']
    C['plays'] += 1
    game = subj['games'][play['game_id']]
    game_name = game['name']
    stub_valences(game_name)
    fn = os.path.join(PICKLE_DIR, os.path.basename(reg['theory_filename']))  # REPRO
    with open(fn, 'rb') as f:
        th = cPickle.load(f)
    ts_str = reg.get('theory_str', [])
    rec = {'play_key': str(pk), 'run_id': play['run_id'], 'game': game_name, 'n_pickle': len(th), 'n_str': len(ts_str)}
    if len(th) != len(ts_str):
        ex('len_mismatch', rec)
    # environment as in HRR.gen_subject_HRRs
    task_ID = 'subj={}'.format(SUBJ)
    agent = Agent('full', game_name, hyperparameter_sets=hyperparameter_sets, hyperparameter_index='short-term', metacontroller_index=0,
                  IW_k=1, extra_atom_allowed=True, task_ID=task_ID)
    env = Environment(game_name, agent, task_ID=task_ID, produce_printout=False)
    env.gameString, env.levelString = play['game_str'], play['level_str']
    env.playback_states = env.playback_keystates = None
    env.initializeEnvironment()
    symbolDict = generateSymbolDict(env.environment)
    rle = env.environment
    # real game sprite name -> color (theory args sometimes refer to real sprite names)
    name2col = {}
    for k, v in rle._game.sprite_constr.items():
        try:
            name2col[k] = core.colorDict[str(v[1]['color'])] if hasattr(core, 'colorDict') else None
        except Exception:
            pass
    from vgdl.ontology import colorDict
    for k, v in rle._game.sprite_constr.items():
        try:
            name2col[k] = colorDict[str(v[1]['color'])]
        except Exception:
            pass

    stored = dict((k, reg.get(k, [])) for k in ['theory_change_flag', 'interaction_change_flag', 'termination_change_flag'])
    prev_str = None
    n = min(len(th), len(ts_str))
    for i in range(n):
        T, fr, pts = th[i]
        s, sfr, spts = ts_str[i]
        C['frames'] += 1
        # A) string identity
        disp = T.display(as_string=True)
        if disp == s:
            C['A_display_eq'] += 1
        else:
            ex('A_display_neq', {'pk': str(pk), 'i': i})
        if fr == sfr and abs(pts - spts) < 1e-6:
            C['A_frame_ts_eq'] += 1
        else:
            ex('A_frame_ts_neq', {'pk': str(pk), 'i': i, 'pickle': [fr, pts], 'str': [sfr, spts]})
        # B) HRR inputs
        Tc = copy.deepcopy(T)  # writeTheoryToTxt mutates the theory
        gameString, _, _ = writeTheoryToTxt(rle, Tc, symbolDict, './theory_files/validate_%s.py_auto_HRR' % tag)
        lines = gameString.replace('\t', '    ').split('\n')
        o_full = tfs.canonical_game_desc(orig_gd(lines, game_name, False))
        o_aa = tfs.canonical_game_desc(orig_gd(lines, game_name, True))
        parsed = tfs.parse_theory_str(s)
        s_aa = tfs.canonical_game_desc(tfs.game_desc(parsed, game_name, True, STUB_VAL, sprite_name_to_color=name2col))
        s_full0 = tfs.canonical_game_desc(tfs.game_desc(parsed, game_name, False, sprite_name_to_color=name2col))
        if o_aa == s_aa:
            C['B_aa_eq'] += 1
        else:
            ex('B_aa_neq', {'pk': str(pk), 'i': i, 'orig': repr(o_aa), 'str': repr(s_aa), 'theory_str': s,
                            'orig_lines': [l for l in lines if l.startswith('        ')][:60]})
        if o_full == s_full0:
            C['B_full_noparams_eq'] += 1
        full_by_str[(game_name, s)].add(o_full)
        C_frames_by_str[(game_name, s)] += 1
        name2col_by_game[game_name] = name2col
        # sprite table from the original text
        sec = None
        for l in gameString.split('\n'):
            st = l.strip()
            if st in ('SpriteSet', 'InteractionSet', 'TerminationSet', 'LevelMapping'):
                sec = st
                continue
            if sec == 'SpriteSet' and '>' in st:
                name, rest = st.split('>', 1)
                toks = rest.split()
                col = [t.split('=')[1] for t in toks if t.startswith('color=')]
                col = col[0] if col else None
                if col == 'RESOURCETOADD':
                    continue
                cname = name.strip()
                vt = [c for c in parsed['classes'] if col in c['colors']]
                vt = vt[0]['vgdlType'] if vt else None
                sprite_table[(game_name, tfs.sprite_param_key(col, vt))][tfs.normalize_sprite_rest(rest.strip(), parsed)] += 1
        # C) flags
        if prev_str is not None:
            ic, tc = tfs.change_flags(prev_str, s)
            thc = tfs.canonical(prev_str) != tfs.canonical(s)
            for key, val in [('interaction_change_flag', ic), ('termination_change_flag', tc)]:
                sv = stored[key][i][0] if i < len(stored[key]) else None
                if sv == val:
                    C['C_%s_eq' % key] += 1
                else:
                    ex('C_%s_neq' % key, {'pk': str(pk), 'i': i, 'stored': sv, 'rebuilt': val})
            sv = stored['theory_change_flag'][i][0] if i < len(stored['theory_change_flag']) else None
            C['C_theory_change_stored_%s_rebuilt_%s' % (sv, thc)] += 1
        prev_str = s
    rec['elapsed'] = time.time() - t0
    out.write(json.dumps(rec) + '\n')
    out.flush()
    print 'play', pk, game_name, 'frames', n, 'elapsed %.0f' % (time.time() - t0), dict(C)
    sys.stdout.flush()

# full mode with a sprite-parameter table: majority line per (game, color|type)
ambig = dict((k, v) for k, v in sprite_table.items() if len(v) > 1)
table = collections.defaultdict(dict)
for (g, key), cnt in sprite_table.items():
    table[g][key] = cnt.most_common(1)[0][0]
json.dump(table, open(os.path.join(OUT, 'sprite_params_%s.json' % tag), 'w'), indent=1, sort_keys=True)


def check_full(tab, label):
    for (g, s), ofulls in full_by_str.items():
        sp = tab.get(g, {}) if tab else {}
        sf = tfs.canonical_game_desc(tfs.game_desc(tfs.parse_theory_str(s), g, False, sprite_params=sp,
                                                   sprite_name_to_color=name2col_by_game.get(g)))
        nf = C_frames_by_str[(g, s)]
        if len(ofulls) > 1:
            C['B_full_%s_multi_orig_per_str_frames' % label] += nf
        if sf in ofulls and len(ofulls) == 1:
            C['B_full_%s_eq_frames' % label] += nf
        else:
            C['B_full_%s_neq_frames' % label] += nf
            ex('B_full_%s_neq' % label, {'game': g, 'theory_str': s, 'orig': [repr(o) for o in ofulls][:2], 'str': repr(sf)})


check_full(table, 'selftable')
if EXT_TABLE:
    check_full(EXT_TABLE, 'exttable')
summary = {'counts': dict(C), 'examples': dict(examples), 'n_sprite_keys': len(sprite_table), 'n_ambiguous_sprite_keys': len(ambig),
           'ambiguous_sprite_keys': dict((repr(k), dict(v)) for k, v in list(ambig.items())[:50]),
           'sprite_table': dict((repr(k), dict(v)) for k, v in sprite_table.items())}
json.dump(summary, open(os.path.join(OUT, 'validate_%s_summary.json' % tag), 'w'), indent=1, default=str)
print 'DONE', json.dumps(dict(C), indent=1)
