# Read-only: list all collections; for those with theory_filename, count matches against a basename list.
# usage: MONGO_HOST=<node> python list_collections.py <ls_theories.tsv>
import os, sys
from pymongo import MongoClient
from repro_mongo import get_db
db = get_db()  # REPRO
names = set(l.split('\t')[0] for l in open(sys.argv[1]) if l.startswith('theory_'))
for c in sorted(db.collection_names()):
    n = db[c].count()
    nf = db[c].count({'regressors.theory_filename': {'$exists': True}})
    m = 0
    if nf:
        for d in db[c].find({'regressors.theory_filename': {'$exists': True}}, {'regressors.theory_filename': 1}):
            if os.path.basename(d['regressors']['theory_filename'] or '') in names:
                m += 1
    print '%-35s docs=%-7d with_theory_filename=%-6d matching_theories_dir=%d' % (c, n, nf, m)
    sys.stdout.flush()
