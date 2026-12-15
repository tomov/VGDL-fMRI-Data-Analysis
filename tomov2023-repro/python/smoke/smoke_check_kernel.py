"""check the .mat written by hrr_kernel_from_theory_strings.py (1 run = 283 TRs)"""
from __future__ import print_function
import sys, numpy as np, scipy.io
d = scipy.io.loadmat(sys.argv[1])
K, X = d['theory_kernel'], d['theory_Xx']
print('theory_kernel', K.shape, 'theory_Xx', X.shape, 'r_id', d['r_id'].shape)
assert K.shape == (283, 283) and X.shape[0] == 283
assert np.all(np.isfinite(K)) and np.allclose(K, K.T, atol=1e-8)
ev = np.linalg.eigvalsh((K + K.T) / 2)
assert ev.min() > -1e-6 * max(1.0, ev.max()), 'kernel not PSD'
for k in ['sprite', 'interaction', 'termination', 'novelty']:
    assert d[k + '_kernel'].shape == (283, 283)
print('nonzero TR rows in Xx:', int((np.abs(X).sum(1) > 0).sum()), '; trace', float(np.trace(K)))
print('RESULT PASS')
