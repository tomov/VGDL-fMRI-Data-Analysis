#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
theory_from_string.py -- rebuild EMPA theory content from the compact per-frame
`theory_str` stored in MongoDB (heroku_7lzprs54.cannon_repro_regressors,
field regressors.theory_str), instead of the ~200 GB cloudpickled Theory objects
(VGDL/theories_cannon_repro_regressors/theory_<play_key>_<ts>.pickle).

`theory_str` is produced in vgdl/EMPA.py (branch refactor_fMRI_cannon) by
    hypotheses[0].display(as_string=True)
i.e. Theory.displayRules() + displayClasses() + displayTerminationSet().

What it contains:  interaction rules (type, slot1, slot2, args, precondition
text, generic flag), class -> [colors] -> VGDL sprite type, termination rules.
What it does NOT contain: per-sprite induced parameters (speed, orientation,
cooldown, fleeing, stype of spawners, ...) and precondition operator/number.
These only matter for the *non*-approach/avoid sprite HRR (see audit doc).

Pure Python, works under Python 2.7 and 3.x, no VGDL / pygame dependency.

API
---
parse_theory_str(s)                 -> dict(interactions, classes, terminations)
theory_to_vgdl_lines(th, ...)       -> list of VGDL lines (SpriteSet/InteractionSet/
                                       TerminationSet), mirroring writeTheoryToTxt
game_desc(th, game_name, approach_avoid, sprite_valences, ...)
                                    -> the dict HRR.getGameDescriptionFromLines()
                                       returns, i.e. the exact input of
                                       SubjectHRR.embedGame()
change_flags(prev_th, th)           -> interaction_change_flag,
                                       termination_change_flag (as in EMPA.py)
canonical(th)                       -> hashable canonical form (for dedup /
                                       theory-change detection)

CLI
---
python theory_from_string.py <jsonl[.gz]>   # prints one parsed theory per line
"""
from __future__ import print_function

import ast
import gzip
import io
import json
import re
import sys

# ----------------------------------------------------------------------------
# 1. parsing the display() string
# ----------------------------------------------------------------------------

_CLASS_RE = re.compile(r"^\s*(\S+): (\[.*\]): <class '([^']+)'>\s*$")
_CLASS_RE_OTHER = re.compile(r"^\s*(\S+): (\[.*\]): (.+?)\s*$")
_GENERIC_RE = re.compile(r"^(.*) generic: (True|False)\s*$")


def _literal(s):
    s = s.strip()
    if s == 'None':
        return None
    try:
        return ast.literal_eval(s)
    except Exception:
        return s


def _split_top(s):
    """split on spaces that are not inside {} [] () or quotes"""
    out, depth, cur, q = [], 0, [], None
    for ch in s:
        if q:
            cur.append(ch)
            if ch == q:
                q = None
            continue
        if ch in '\'"':
            q = ch
            cur.append(ch)
        elif ch in '{[(':
            depth += 1
            cur.append(ch)
        elif ch in '}])':
            depth -= 1
            cur.append(ch)
        elif ch == ' ' and depth == 0:
            if cur:
                out.append(''.join(cur))
                cur = []
        else:
            cur.append(ch)
    if cur:
        out.append(''.join(cur))
    return out


def _parse_interaction(line):
    # InteractionRule.display():
    #   print interaction, slot1, slot2, args, "generic: X"
    #   print interaction, slot1, slot2, args, [p.text ...], "generic: X"
    m = _GENERIC_RE.match(line)
    generic = None
    if m:
        line, generic = m.group(1), m.group(2) == 'True'
    toks = _split_top(line.strip())
    interaction, slot1, slot2 = toks[0], toks[1], toks[2]
    args = _literal(toks[3]) if len(toks) > 3 else None
    preconditions = []
    if len(toks) > 4:
        pre = _literal(' '.join(toks[4:]))
        preconditions = list(pre) if isinstance(pre, (list, tuple)) else [pre]
    return {'interaction': interaction, 'slot1': slot1, 'slot2': slot2,
            'args': args, 'preconditions': preconditions, 'generic': generic}


def _parse_termination(line):
    line = line.strip()
    if line.startswith('('):
        # TimeoutRule.display() prints a tuple
        t = _literal(line)
        return {'ruleType': t[0], 'limit': t[1], 'win': t[2]}
    toks = _split_top(line)
    rt = toks[0]
    if rt == 'NoveltyRule':
        # s1 s2 win args   (args: None or a Precondition object repr)
        args = ' '.join(toks[4:]) if len(toks) > 4 else 'None'
        return {'ruleType': rt, 's1': toks[1], 's2': toks[2], 'win': _literal(toks[3]),
                'args': None if args == 'None' else args}
    if rt == 'SpriteCounterRule':
        return {'ruleType': rt, 'stype': toks[1], 'limit': _literal(toks[2]), 'win': _literal(toks[3])}
    if rt == 'MultiSpriteCounterRule':
        return {'ruleType': rt, 'stypes': _literal(toks[1]), 'limit': _literal(toks[2]), 'win': _literal(toks[3])}
    return {'ruleType': rt, 'raw': line}


def parse_theory_str(s):
    """Parse Theory.display(as_string=True) output into plain dicts/lists."""
    section = None
    inter, classes, terms = [], [], []
    for raw in s.split('\n'):
        line = raw.rstrip('\r')
        st = line.strip()
        if not st or st == '_______':
            continue
        if st == 'InteractionSet:':
            section = 'I'
            continue
        if st == 'Class assignments:':
            section = 'C'
            continue
        if st == 'TerminationSet:':
            section = 'T'
            continue
        if section == 'I':
            inter.append(_parse_interaction(st))
        elif section == 'C':
            m = _CLASS_RE.match(line) or _CLASS_RE_OTHER.match(line)
            if not m:
                raise ValueError('cannot parse class line: %r' % line)
            vt = m.group(3)
            classes.append({'name': m.group(1), 'colors': _literal(m.group(2)), 'vgdlType': vt})
        elif section == 'T':
            terms.append(_parse_termination(st))
        else:
            raise ValueError('line outside a section: %r' % line)
    return {'interactions': inter, 'classes': classes, 'terminations': terms}


# ----------------------------------------------------------------------------
# 2. VGDL text (mirrors theory_template.writeTheoryToTxt, minus level mapping)
# ----------------------------------------------------------------------------

_KEYWORDS = {'changeResource': ['resource', 'value', 'limit'], 'changeScore': ['value'],
             'transformTo': ['stype'], 'transformToOnLanding': ['stype'], 'triggerOnLanding': ['strigger'],
             'slipForward': ['prob'], 'attractGaze': ['prob'], 'reverseFloeIfActivated': ['strigger'],
             'trigger': ['strigger'], 'detrigger': ['strigger'], 'bounceDirection': ['friction'],
             'wallBounce': ['friction'], 'wallStop': ['friction'], 'killIfSlow': ['limitspeed'],
             'spawnIfHasMore': ['resource', 'stype', 'limit'], 'killIfHasMore': ['resource', 'limit'],
             'killOtherHasMore': ['resource', 'limit'], 'killIfHasLess': ['resource', 'limit'],
             'killOtherHasLess': ['resource', 'limit'], 'wrapAround': ['offset']}

_PRE_RE = re.compile(r"^(not )?(.*?)\s*(<=|>=|<|>)\s*(-?\d+(?:\.\d+)?)\s*$")
_PRE_NEW_RE = re.compile(r"^(not )?new precondition for (.+)$")


def _short_type(vt):
    # "vgdl.ontology.Chaser" -> "Chaser"; "vgdl.core.EOS" -> "EOS" (as writeTheoryToTxt)
    if vt.startswith('vgdl.ontology.'):
        return vt[len('vgdl.ontology.'):]
    if 'core.' in vt:
        return vt[vt.find('core.') + len('core.'):]
    if vt == 'OTHER':
        return 'ResourcePack'
    return vt


def _class_of(th, name, sprite_name_to_color=None):
    """map an args value (class name, color, or real game sprite name) to a class name"""
    cls = dict((c['name'], c) for c in th['classes'])
    if sprite_name_to_color and name in sprite_name_to_color:
        col = sprite_name_to_color[name]
        for c in th['classes']:
            if col in c['colors']:
                return c['name']
    if name in cls:
        return name
    for c in th['classes']:
        if name in c['colors']:
            return c['name']
    return name


def _precondition_args(pre_text, default_num=None):
    """returns (newInteractionName, resource, limit) per writeTheoryToTxt.buildArgsString.
    limit is None if not recoverable from the text."""
    opp = {"<=": ">", ">=": "<", "<": ">=", ">": "<="}
    m = _PRE_RE.match(pre_text)
    if m:
        neg, item, op, num = bool(m.group(1)), m.group(2), m.group(3), float(m.group(4))
        num = int(num) if num == int(num) else num
    else:
        m = _PRE_NEW_RE.match(pre_text)
        if not m:
            return None, None, None
        # 'new precondition for X': operator '>' num 0 or '>=' num limit -- num is NOT in the string
        neg, item, op, num = bool(m.group(1)), m.group(2), '>', default_num
    true_op = opp[op] if neg else op
    if true_op in ('<', '<='):
        name = 'killIfHasLess'
        limit = None if num is None else (num - 2 if true_op == '<' else num - 1)
    else:
        name = 'killIfOtherHasMore'
        limit = None if num is None else (num + 1 if true_op == '>' else num)
    return name, item, limit


def sprite_param_key(color, vgdl_type):
    return '%s|%s' % (color, vgdl_type)


def normalize_sprite_rest(rest, th):
    """'Chaser color=RED stype=avatar' -> 'Chaser color=RED stype=@DARKBLUE' (class -> color)"""
    cls = dict((c['name'], c) for c in th['classes'])

    def rep(m):
        v = m.group(1)
        if v in cls and len(cls[v]['colors']) == 1:
            return 'stype=@' + cls[v]['colors'][0]
        return 'stype=' + v
    return re.sub(r'stype=(\S+)', rep, rest)


def theory_to_vgdl_lines(th, sprite_params=None, sprite_name_to_color=None, resource_limits=None, sprite_block=None):
    """
    Rebuild the SpriteSet/InteractionSet/TerminationSet part of the VGDL text that
    writeTheoryToTxt() would produce. Line ORDER may differ (it depends on Python 2
    dict order); content (as a multiset) is what matters downstream.

    sprite_params: optional {'COLOR|vgdl.ontology.Type': 'Type color=COLOR speed=.. stype=@COLOR2 ..'}
                  table of induced sprite parameters (NOT in theory_str), see
                  sprite_param_key(); 'stype=@COLOR2' is resolved to the class that
                  currently holds COLOR2. By default only 'name > Type color=X' is written.
                  (Approximate: induced parameters change within a game; prefer sprite_block.)
    sprite_block: optional exact SpriteSet body for this frame, as stored in the release
                  ('sprite_dict' + 4th element of 'frames'; one sprite per line, without the
                  leading tabs). It is the verbatim SpriteSet that writeTheoryToTxt() wrote
                  from the pickled Theory (incl. Resource lines), and replaces the
                  sprite lines generated from theory_str. Makes full-mode HRR input exact.
    """
    cls = dict((c['name'], c) for c in th['classes'])
    out = ['BasicGame', '\tSpriteSet']
    # teleportToExit: entry/exit become Portal sprites
    portal = {}
    for r in th['interactions']:
        if r['interaction'] == 'teleportToExit' and r['args'] and 'stype' in r['args']:
            entry, exit_ = r['slot2'], _class_of(th, r['args']['stype'], sprite_name_to_color)
            portal[entry] = exit_
            portal.setdefault(exit_, None)
    resources = set()
    for r in th['interactions']:
        if r['args']:
            for k, v in r['args'].items():
                if k == 'resource':
                    resources.add(v)
    if sprite_block is not None:
        for l in sprite_block.split('\n'):
            if l.strip():
                out.append('\t\t' + l.strip())
    for c in ([] if sprite_block is not None else th['classes']):
        if c['name'] == 'EOS':
            continue
        for col in c['colors']:
            stype = _short_type(c['vgdlType'])
            if c['name'] in portal:
                stype = 'Portal'
            name = 'avatar' if 'avatar' in stype.lower() else c['name']
            key = sprite_param_key(col, c['vgdlType'])
            if sprite_params and key in sprite_params:
                rest = sprite_params[key]
                rest = re.sub(r'stype=@(\S+)', lambda m: 'stype=' + _class_of(th, m.group(1)), rest)
                out.append('\t\t%s > %s' % (name, rest))
            else:
                extra = ''
                if c['name'] in portal and portal[c['name']]:
                    extra = ' stype=%s' % portal[c['name']]
                out.append('\t\t%s > %s color=%s%s' % (name, stype, col, extra))
    for res in ([] if sprite_block is not None else resources):
        lim = (resource_limits or {}).get(res, 1)
        out.append('\t\t%s > Resource color=RESOURCETOADD limit=%s' % (res, lim))

    out.append('\tInteractionSet')
    # same filtering as writeTheoryToTxt: drop non-generic 'nothing', and
    # 'nothing' if the (sorted) class pair already has a rule
    pairs, order = {}, []
    for r in th['interactions']:
        c1, c2 = r['slot1'], r['slot2']
        key = tuple(sorted([c1, c2]))
        if key not in pairs:
            if r['interaction'] == 'nothing' and not r['generic']:
                continue
            pairs[key] = [r]
            order.append(key)
        else:
            if r['interaction'] == 'nothing':
                continue
            pairs[key].append(r)
    sorted_rules, non_avatar_stepback = [], []
    for key in order:
        kl, k, sc, nk, cr = [], [], [], [], []
        for r in pairs[key]:
            if 'kill' in r['interaction']:
                pre = r['preconditions']
                m = _PRE_RE.match(pre[0]) if pre else None
                if m and m.group(3) in ('<', '<='):  # raw operator, as writeTheoryToTxt (ignores negation)
                    kl.append(r)
                else:
                    k.append(r)
            elif 'changeScore' in r['interaction']:
                sc.append(r)
            elif 'changeResource' in r['interaction']:
                cr.append(r)
            elif 'stepBack' in r['interaction'] and 'avatar' not in (r['slot1'], r['slot2']):
                non_avatar_stepback.append(r)
            else:
                nk.append(r)
        sorted_rules += kl + sc + cr + k + nk
    sorted_rules += non_avatar_stepback
    added = []
    for r in sorted_rules:
        sig = (r['interaction'], r['slot1'], r['slot2'], json.dumps(r['args'], sort_keys=True), tuple(r['preconditions']))
        if sig in added:
            continue
        name, argstr = r['interaction'], ''
        if r['preconditions'] or r['args']:
            if r['interaction'] in ('killSprite', 'killIfOtherHasMore') and r['preconditions']:
                newname, item, limit = _precondition_args(r['preconditions'][0], default_num=0)
                if newname:
                    name = newname
                    argstr = ' resource=%s limit=%s' % (item, 'NA' if limit is None else limit)
            elif r['interaction'] in ('teleportToExit', 'killIfFromAbove', 'killIfFromBelow'):
                argstr = ''
            elif r['args']:
                for kk, vv in r['args'].items():
                    if kk in ('stype', 'strigger'):
                        argstr += ' %s=%s' % (kk, _class_of(th, vv, sprite_name_to_color))
                    else:
                        argstr += ' %s=%s' % (kk, vv)
        c1, c2 = r['slot1'], r['slot2']
        n1 = len(cls[c1]['colors']) if c1 in cls else 1
        n2 = len(cls[c2]['colors']) if c2 in cls else 1
        for _ in range(n1 * n2):
            out.append('\t\t%s %s > %s%s' % (c1, c2, name, argstr))
        added.append(sig)

    out.append('\tTerminationSet')
    for t in th['terminations']:
        rt = t['ruleType']
        if rt == 'TimeoutRule':
            out.append('\t\tTimeout limit=%s win=%s' % (t['limit'], t['win']))
        elif rt == 'SpriteCounterRule':
            out.append('\t\tSpriteCounter stype=%s limit=%s win=%s' % (t['stype'], t['limit'], t['win']))
        elif rt == 'NoveltyRule':
            s = '\t\tNoveltyTermination s1=%s s2=%s win=%s' % (t['s1'], t['s2'], t['win'])
            if t.get('args'):
                s += ' args={unrecoverable}'
            out.append(s)
        elif rt == 'MultiSpriteCounterRule':
            s = '\t\tMultiSpriteCounter '
            for i, st in enumerate(t['stypes']):
                s += 'stype%i=%s ' % (i, st)
            out.append(s + 'limit=%s win=%s' % (t['limit'], t['win']))
    return out


# ----------------------------------------------------------------------------
# 3. HRR input (copy of HRR.getGameDescriptionFromLines, py2/3-safe)
# ----------------------------------------------------------------------------

def get_game_description_from_lines(lines, game_name=None, approachAvoid=False, sprite_valences=None):
    spriteIdx = interactionIdx = terminationIdx = None
    for idx, row in enumerate(lines):
        if row.split() == []:
            continue
        if row.split()[0] == 'SpriteSet':
            spriteIdx = idx + 1
        if row.split()[0] == 'InteractionSet':
            interactionIdx = idx + 1
        if row.split()[0] == 'TerminationSet':
            terminationIdx = idx + 1
    nonSpriteSet = ['TerminationSet', 'InteractionSet', 'LevelMapping']
    nonInteractionSet = ['TerminationSet', 'SpriteSet', 'LevelMapping']
    nonTerminationSet = ['InteractionSet', 'SpriteSet', 'LevelMapping']
    spriteSet, interactionSet, terminationSet = [], [], []
    for row in lines[spriteIdx:]:
        if row.split() == []:
            continue
        if row.split()[0] in nonSpriteSet:
            break
        tokens = row.split()
        info = {}
        if len(tokens) < 3:
            continue
        if approachAvoid:
            color = None
            for token in tokens[2:]:
                if '=' in token:
                    f, v = token.split('=')
                    if f == 'color':
                        color = v
            sv = sprite_valences[game_name]
            if color in sv['approach_colors']:
                t = 'approach'
            elif color in sv['avoid_colors']:
                t = 'avoid'
            else:
                t = 'neutral'
            info['name'] = tokens[0]
            info['type'] = t
        else:
            info['name'] = tokens[0]
            info['type'] = tokens[2]
            for token in tokens[2:]:
                if '=' in token:
                    field, value = token.split('=')
                    if field in ['color', 'singleton', 'cons', 'rotateInPlace', 'autotling', 'frameRate', 'portal', 'total']:
                        continue
                    if field == 'speed':
                        value = 'slow' if float(value) < 0.5 else 'fast'
                    if field == 'cooldown':
                        value = 'slow' if float(value) < 4 else 'fast'
                    if field == 'limit':
                        value = 'few' if float(value) < 6 else 'many'
                    if field == 'spawnCooldown':
                        value = 'few' if float(value) < 10 else 'many'
                    if field == 'prob':
                        value = 'slow' if float(value) < 0.03 else 'fast'
                    if field == 'stype':
                        info[field + '_' + tokens[2]] = value
                    else:
                        info[field] = value
        spriteSet.append(info)
    for row in lines[interactionIdx:]:
        if row.split() == []:
            continue
        if row.split()[0][0] == '#':
            continue
        if row.split()[0] in nonInteractionSet:
            break
        if row.split()[3] in ('nothing', 'stepBack'):
            continue
        tokens = row.split()
        agent, patient, interaction = tokens[1], tokens[0], tokens[3]
        params = {}
        for token in tokens[4:]:
            if '#' in token:
                continue
            field, value = token.split('=')
            if field in ('limit', 'value'):
                try:
                    value = 'negative' if float(value) < 0 else 'positive'
                except ValueError:
                    value = 'UNKNOWN'
            if field == 'stype':
                params[field + '_' + interaction] = value
            else:
                params[field] = value
        if agent == 'EOS' or patient == 'EOS':
            continue
        interactionSet.append({'agent_' + interaction: agent, 'patient_' + interaction: patient,
                               'interaction': interaction, 'parameters': params})
    for row in lines[terminationIdx:]:
        if row.split() == []:
            continue
        if row.split()[0][0] == '#':
            continue
        if row.split()[0] in nonTerminationSet:
            break
        tokens = row.split()
        ttype = stype = outcome = s1 = s2 = None
        for i, token in enumerate(tokens):
            if i == 0:
                ttype = token
                continue
            info = token.split('=')
            if info[0] == 'stype':
                stype = info[1]
            elif info[0] == 's1':
                s1 = info[1]
            elif info[0] == 's2':
                s2 = info[1]
            elif info[0] == 'win':
                outcome = info[1]
        if stype is not None:
            t = {'termination_type': ttype, 'stype_' + ttype: stype, 'outcome': outcome}
        elif s1 is not None:
            t = {'termination_type': ttype, 's1_' + ttype: s1, 's2_' + ttype: s2, 'outcome': outcome}
        else:
            t = {'termination_type': ttype, 'outcome': outcome}
        terminationSet.append(t)
    return {'sprites': spriteSet, 'interactions': interactionSet, 'terminations': terminationSet}


def game_desc(th, game_name=None, approach_avoid=True, sprite_valences=None, **kw):
    if isinstance(th, str if sys.version_info[0] >= 3 else basestring):  # noqa: F821
        th = parse_theory_str(th)
    lines = theory_to_vgdl_lines(th, **kw)
    return get_game_description_from_lines(lines, game_name, approach_avoid, sprite_valences)


def canonical_game_desc(gd):
    """order-free canonical form of a gameDesc (embedGame sums over these, so
    order only affects the random token-draw order, not the structure)"""
    def can(x):
        if isinstance(x, dict):
            return tuple(sorted((k, can(v)) for k, v in x.items()))
        if isinstance(x, list):
            return tuple(sorted(can(v) for v in x))
        return x
    return can(gd)


# ----------------------------------------------------------------------------
# 4. theory-change flags (EMPA.py: interaction_change_flag, termination_change_flag)
# ----------------------------------------------------------------------------

def _rule_key(r):
    return (r['interaction'], r['slot1'], r['slot2'], json.dumps(r['args'], sort_keys=True),
            tuple(sorted(r['preconditions'])))


def canonical(th):
    if not isinstance(th, dict):
        th = parse_theory_str(th)
    return (tuple(sorted(set(_rule_key(r) for r in th['interactions']))),
            tuple(sorted((c['name'], tuple(c['colors']), c['vgdlType']) for c in th['classes'])),
            tuple(sorted(json.dumps(t, sort_keys=True) for t in th['terminations'])))


def change_flags(prev, cur):
    """EMPA.py:
         interactionSetEqual = all(any(i1==i2 for i2 in old.interactionSet) for i1 in new.interactionSet)
         interaction_change_flag = not interactionSetEqual
         termination_change_flag = set(new.terminationSet) != set(old.terminationSet)
       (InteractionRule.__eq__ compares (interaction, slot1, slot2, args) + preconditions;
        TerminationRule.__eq__ compares asTuple()).
       NB: NoveltyRule.args are Precondition objects whose repr is only an address,
       so terminations with args are compared by their display text."""
    if not isinstance(prev, dict):
        prev = parse_theory_str(prev)
    if not isinstance(cur, dict):
        cur = parse_theory_str(cur)
    old = set(_rule_key(r) for r in prev['interactions'])
    inter = not all(_rule_key(r) in old for r in cur['interactions'])
    tk = lambda t: json.dumps(t, sort_keys=True)
    term = set(tk(t) for t in cur['terminations']) != set(tk(t) for t in prev['terminations'])
    return inter, term


# ----------------------------------------------------------------------------
# 5. release file reader (gzipped JSONL, one record per play)
# ----------------------------------------------------------------------------

def iter_release(path):
    """Yields records from theories_<...>.jsonl.gz produced by export_theory_strings.py:
       {"play_key", "subj_id", "run_id", ..., "theory_dict": [unique theory_str...],
        "frames": [[theory_idx, frame, playback_ts], ...]}"""
    op = gzip.open if path.endswith('.gz') else io.open
    with op(path, 'rb') as f:
        for line in f:
            yield json.loads(line.decode('utf8'))


def frames_with_strings(rec):
    """expand a release record to [(theory_str, frame, playback_ts), ...] -- same
    shape as the original regressors['theory'] list of (Theory, frame, ts)."""
    d = rec['theory_dict']
    return [(d[f[0]], f[1], f[2]) for f in rec['frames']]


def frames_with_sprites(rec):
    """[(theory_str, sprite_block_or_None, frame, playback_ts), ...].
    sprite_block is present in v2 release files (frames = [theory_idx, frame, ts, sprite_idx])."""
    d = rec['theory_dict']
    sd = rec.get('sprite_dict')
    out = []
    for f in rec['frames']:
        sb = sd[f[3]] if (sd is not None and len(f) > 3) else None
        out.append((d[f[0]], sb, f[1], f[2]))
    return out


if __name__ == '__main__':
    for rec in iter_release(sys.argv[1]):
        for s, sb, fr, ts in frames_with_sprites(rec)[:1]:
            print(rec['play_key'], fr, ts, json.dumps(parse_theory_str(s))[:300])
