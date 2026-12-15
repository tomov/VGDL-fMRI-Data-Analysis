# Inspect one theory pickle: structure of the list of (Theory, frame, playback_ts) tuples.
# usage: python inspect_pickle.py <py_vgdl_cannon_dir> <theory_pickle>
import sys, os, time
sys.path.insert(0, sys.argv[1])
import cloudpickle, cPickle
from vgdl import core
from vgdl.EMPA import Agent
from vgdl.theory_template import Theory

fn = sys.argv[2]
t0 = time.time()
with open(fn, 'rb') as f:
    th = cPickle.load(f)
print 'loaded', fn, os.path.getsize(fn), 'bytes in', time.time() - t0, 's'
print type(th), len(th)
x = th[0]
print 'elem type', type(x), len(x), [type(e) for e in x]
t = x[0]
print 'Theory attrs:'
for k, v in sorted(vars(t).items()):
    print '   %-20s %-25s %s' % (k, type(v).__name__, repr(v)[:200])
print 'game attrs:', sorted(vars(t.game).keys()) if hasattr(t.game, '__dict__') else type(t.game)
# size breakdown of one theory
for k, v in sorted(vars(t).items()):
    try:
        print '   pickled size %-20s %d' % (k, len(cPickle.dumps(v, 2)))
    except Exception as e:
        print '   pickled size %-20s ERR %s' % (k, e)
print 'frames:', [e[1] for e in th[:5]], '...', [e[1] for e in th[-3:]]
print 'ts:', [e[2] for e in th[:3]]
print 'display(as_string) of first theory:'
print t.display(as_string=True)
print 'spriteObjects detail:'
for col, so in t.spriteObjects.items():
    print '   ', col, {k: (repr(v)[:80]) for k, v in vars(so).items()}
# distinct theories
n_change = sum(1 for i in range(1, len(th)) if th[i][0] != th[i - 1][0])
print 'n frames', len(th), 'n theory changes (Theory.__eq__)', n_change
