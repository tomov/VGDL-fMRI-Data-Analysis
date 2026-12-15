"""Mongo connection for the theory scripts (env vars as in empa/utils.py and matlab/analysis/repro_mongo.m)."""
import os
from pymongo import MongoClient


def get_db():
    host = os.environ.get('TOMOV2023_MONGO_HOST', 'localhost')
    port = int(os.environ.get('TOMOV2023_MONGO_PORT', '27017'))
    user = os.environ.get('TOMOV2023_MONGO_USER')
    kw = {}
    if user:
        kw = dict(username=user, password=os.environ.get('TOMOV2023_MONGO_PASSWORD'),
                  authSource=os.environ.get('TOMOV2023_MONGO_AUTHSOURCE', 'admin'))
    return MongoClient(host, port, **kw)[os.environ.get('TOMOV2023_MONGO_DB', 'heroku_7lzprs54')]
