"""Import every entry-point module (py2.7 or py3.6 list) and byte-compile every source file for that interpreter.
No MongoDB needed: pymongo clients are lazy and no entry point queries at import time."""
from __future__ import print_function
import importlib, os, sys, py_compile, tempfile, traceback

PY = os.environ['TOMOV2023_PY']
PY2 = sys.version_info[0] == 2
MODULES = (['utils', 'vgdl.core', 'vgdl.EMPA', 'vgdl.environment', 'vgdl.theory_template', 'vgdl.dqn_agent',
            'fmri_agentReplay', 'fmri_agentPlay', 'fmri_makeMovie', 'fmri_playsPostproc',
            'HRR', 'sprite_valence', 'fmri_approachAvoid', 'hrr_kernel_from_theory_strings',
            'DQN_layers', 'DQN_layers_PCA', 'PCA_projections', 'VAE_embeddings', 'images_pca',
            'theory_from_string', 'repro_mongo']
           if PY2 else ['images_pca', 'images_vae', 'images_vae_inference', 'theory_from_string'])
PY3_ONLY = ('images_vae.py', 'images_vae_inference.py')
PY2_ONLY_DIRS = ('empa', 'hrr', 'ddqn')

fail = 0
for m in MODULES:
    try:
        importlib.import_module(m)
        print('IMPORT OK   ', m)
    except Exception:
        fail += 1
        print('IMPORT FAIL ', m)
        traceback.print_exc()
ncomp = 0
tmp = tempfile.mkdtemp()
for root, _, files in os.walk(PY):
    rel = os.path.relpath(root, PY)
    for f in files:
        if not f.endswith('.py'):
            continue
        if PY2 and f in PY3_ONLY:
            continue
        if not PY2 and (rel.split(os.sep)[0] in PY2_ONLY_DIRS or f in ('PCA_projections.py', 'VAE_embeddings.py')
                        or rel.startswith('theories') and f not in ('theory_from_string.py', 'repro_mongo.py')):
            continue
        if not PY2 and rel.startswith('smoke'):
            continue
        p = os.path.join(root, f)
        try:
            py_compile.compile(p, cfile=os.path.join(tmp, 'x.pyc'), doraise=True)
            ncomp += 1
        except Exception as e:
            fail += 1
            print('COMPILE FAIL', os.path.relpath(p, PY), e)
print('compiled %d files' % ncomp)
print('RESULT', 'PASS' if fail == 0 else 'FAIL (%d)' % fail)
sys.exit(1 if fail else 0)
