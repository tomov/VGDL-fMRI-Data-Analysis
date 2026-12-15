# Read-only probe of regressor collections: which fields exist, is theory_str present, sizes.
# usage: MONGO_HOST=<node> python probe_mongo.py
import os, sys, json
from pymongo import MongoClient
from bson import BSON

from repro_mongo import get_db  # REPRO
db = get_db()

for coll in ['cannon_repro_regressors', 'regressors', 'empa_regressors']:
    c = db[coll]
    print '=' * 30, coll, c.count()
    doc = c.find_one({}, sort=[('ts', 1)])
    print 'top keys:', sorted(doc.keys())
    for k in sorted(doc.keys()):
        if k != 'regressors':
            v = doc[k]
            print '  ', k, repr(v)[:150]
    regs = doc['regressors']
    print 'regressor keys:'
    for k in sorted(regs.keys()):
        v = regs[k]
        n = len(v) if hasattr(v, '__len__') else None
        print '   %-30s len=%s  %s' % (k, n, repr(v[:1] if isinstance(v, list) else v)[:200])
    if 'theory_str' in regs and len(regs['theory_str']) > 0:
        print '----- theory_str[0] -----'
        print regs['theory_str'][0][0]
        print '----- theory_str[-1] -----'
        print regs['theory_str'][-1][0]
    # tags / distinct
    for f in ['tag', 'subj_id', 'agent_name', 'type']:
        try:
            d = c.distinct(f)
            print 'distinct', f, len(d), d[:40]
        except Exception as e:
            print 'distinct', f, 'ERR', e
    # how many docs have theory_str nonempty
    print 'docs with theory_str nonempty:', c.count({'regressors.theory_str.0': {'$exists': True}})
    print 'docs with theory_filename:', c.count({'regressors.theory_filename': {'$exists': True}})
    tf = [d['regressors'].get('theory_filename') for d in c.find({}, {'regressors.theory_filename': 1}).limit(3)]
    print 'sample theory_filename:', tf
    sys.stdout.flush()
