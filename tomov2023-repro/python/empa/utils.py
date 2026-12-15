import os
import sys
import socket
from pymongo import MongoClient
from IPython import embed

def get_size(obj, seen=None):
    """Recursively finds size of objects"""
    size = sys.getsizeof(obj)
    if seen is None:
        seen = set()
    obj_id = id(obj)
    if obj_id in seen:
        return 0
    # Important mark as seen *before* entering recursion to gracefully handle
    # self-referential objects
    seen.add(obj_id)
    if isinstance(obj, dict):
        size += sum([get_size(v, seen) for v in obj.values()])
        size += sum([get_size(k, seen) for k in obj.keys()])
    elif hasattr(obj, '__dict__'):
        size += get_size(obj.__dict__, seen)
    elif hasattr(obj, '__iter__') and not isinstance(obj, (str, bytes, bytearray)):
        size += sum([get_size(i, seen) for i in obj])
    return size


# REPRO: connection settings come from environment variables (defaults: localhost:27017, no auth,
# database heroku_7lzprs54), mirroring matlab/analysis/repro_mongo.m. Restore behavior/dump from
# OpenNeuro ds004323 with `mongorestore` first. The original hostname-based logic (including a
# hardcoded host and credentials) was removed for the release.
MONGO_DB = os.environ.get('TOMOV2023_MONGO_DB', 'heroku_7lzprs54')


def get_mongo_client():
    ''' connect to the MongoDB holding the behavioral data '''
    host = os.environ.get('TOMOV2023_MONGO_HOST', 'localhost')
    port = int(os.environ.get('TOMOV2023_MONGO_PORT', '27017'))
    user = os.environ.get('TOMOV2023_MONGO_USER')
    if user:
        client = MongoClient(host, port, username=user,
                             password=os.environ.get('TOMOV2023_MONGO_PASSWORD'),
                             authSource=os.environ.get('TOMOV2023_MONGO_AUTHSOURCE', 'admin'))
    else:
        client = MongoClient(host, port)
    print('get_mongo_client: %s:%d db=%s' % (host, port, MONGO_DB))
    return client


def get_mongo_db():
    return get_mongo_client()[MONGO_DB]
