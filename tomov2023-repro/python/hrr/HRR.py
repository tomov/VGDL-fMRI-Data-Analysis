# from https://github.com/yl3508/heroku_vgdl/tree/master/HRR_Analysis

# embed EMPA theory sequences from human replay into holographic reduced representations (HRRs), (fmri_agentReplay.py)
# generate kernels for Gaussian process regression
# optionally also generate representational dissimilarity matrices for RSA
# optionally also generate the unique theory sequences and also the corresponding holographic reduced representations, for fiddling around in Matlab 

import numpy as np
import math
import os 
import csv
import scipy.stats
import scipy.io
import sklearn.metrics.pairwise as k
from IPython import embed
import time
from pprint import pprint
import logging, sys
import cPickle, cloudpickle
import utils

import socket
from pymongo import MongoClient
from collections import defaultdict
from vgdl import core
import argparse
from vgdl.core import VGDLParser, fMRI_screensize
from vgdl.core import keyPresses as keyNames
from IPython import embed
from vgdl.EMPA import Agent
import cPickle, cloudpickle
from vgdl.environment import Environment
from vgdl.hyperparameters import hyperparameter_sets
from vgdl.theory_template import TimeStep, Theory, Game, writeTheoryToTxt, generateSymbolDict
from sprite_valence import sprite_valences
#from fmri_agentReplay import theoriesDir

import pygame

# fasse
theoriesDir = os.path.join(os.environ.get('MY_CANNON_SCRATCH'), 'VGDL', 'theories')
print theoriesDir

# from vgdl_getSubjectsDirsAndRuns.m
#
goodRuns = [np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), 
            np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), 
            np.array([1,1,1,1,1,0]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,0,1]), np.array([1,1,1,1,1,1]), 
            np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,0,0,0]), np.array([1,1,1,1,0,1]), 
            np.array([1,1,1,1,1,1]), np.array([1,1,1,0,1,1]), np.array([1,1,1,0,1,1]), np.array([1,1,1,1,1,1]), 
            np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([0,1,1,1,1,1]), np.array([1,1,1,1,1,1]), 
            np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), 
            np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1]), np.array([1,1,1,1,1,1])]


# ### Helper functions

logging.basicConfig(stream=sys.stderr, level=logging.DEBUG)

#logging.disable(logging.CRITICAL)
logging.disable(logging.ERROR)

client = utils.get_mongo_client()

# REPRO: sprite features. True = approach/avoid/neutral valence only (sprite_valence.py; R1 revision, Fig S4H),
# False = full sprite attributes (main-paper kernels). Set from --approach-avoid (default 1 = committed behaviour).
APPROACH_AVOID = True

if 'omchil' in socket.gethostname() or 'ncfood' in socket.gethostname() or 'ncflogin' in socket.gethostname():
    # local on my Mac, or on a login / VDI node
    matDir = 'mat'
else:
    # cluster
    #matDir = os.path.join(os.environ.get('MY_LAB'), 'VGDL', 'mat')
    matDir = os.path.join(os.environ.get('MY_SCRATCH'), 'VGDL', 'mat')

    print theoriesDir, matDir


## Welford's online algorithm for computing variance
# https://en.wikipedia.org/wiki/Algorithms_for_calculating_variance#Welford's_online_algorithm

# For a new value newValue, compute the new count, new mean, the new M2.
# mean accumulates the mean of the entire dataset
# M2 aggregates the squared distance from the mean
# count aggregates the number of samples seen so far
def Welford_update(existingAggregate, newValue):
    if existingAggregate is None:
        existingAggregate = (0, np.zeros(newValue.shape), np.zeros(newValue.shape))
    (count, mean, M2) = existingAggregate
    count += 1
    delta = newValue - mean
    mean += delta / count
    delta2 = newValue - mean
    M2 += delta * delta2
    return (count, mean, M2)

# Retrieve the mean, standard deviation from an aggregate
def Welford_finalize(existingAggregate):
    (count, mean, M2) = existingAggregate
    if count < 2:
        return float("nan")
    else:
        (mean, std) = (mean, np.sqrt(M2 / count))
        return (mean, std)




def dim(K, N, E):
    '''
    K: the maximum number of terms to be combined
    N: the number of atomic values in the language
    E: the probability of error
    '''
    D = round(3.16*(K-0.25)*(math.log(N)-3*math.log(E)))
    return D


# In[6]:


def vector_init(dim):
    '''
    initialize a vector of specific length with the constraint of a mean of zero and a variance of 1/n
    '''
    a = np.random.normal(loc=0.0, scale=1/math.sqrt(float(dim)), size=(length))
    return a


# In[7]:


def vector_product(v0, v1, axis=0):
    '''
    Return vector perpendicular to vectors.
    '''
    return np.cross(v0, v1, axis=axis) 


# In[8]:


def encode(a, b):
    '''
    Computes the circular convolution of the (real-valued) vectors a and b.
    '''
    v1 = np.fft.fft(a)
    v2 = np.fft.fft(b)
    return np.fft.ifft(np.multiply(v1, v2)).real


# In[9]:


def decode(a, b):
    '''
    Computes the circular correlation (inverse convolution) of the real-valued
    vector a with b.
    '''
    v1 = np.fft.fft(a)
    v2 = np.fft.fft(b)
    return np.fft.ifft(np.multiply(v1.conj(), v2)).real


# In[10]:


def hammingSim(a, b):
    '''
    Computes the normalized Hamming similarity between binary vectors a and b.
    '''
    h = float(numpy.sum((a > 0) * (b > 0))) / float(numpy.sum((a > 0) + (b > 0)))
    return h


# In[11]:


def euclidean_distance(a,b):
    '''
    Return the Euclidean distance between vectors a and b.
    '''
    return numpy.sum((a - b)**2.0)**0.5


# In[12]:


def normalize(a):
    '''
    Normalize a vector to length 1.
    '''
    return a / numpy.sum(a**2.0)**0.5


# In[13]:


def prev_embedding_initializations(dim):  
    '''
    previous method for initializing embedding vectors: it identifies a set of orthonormal vectors through singular value decomposition
    '''
    X = np.random.normal(loc=0.0, scale=1/math.sqrt(dim), size=(dim, dim))
    U, _, Vt = np.linalg.svd(X, full_matrices=False)
    np.allclose(np.dot(Vt, Vt.T), np.eye(Vt.shape[0]))
    W = Vt.reshape((dim, dim))
    reference = W[0]
    return W


# In[14]:


def embedding_initializations(N, dim):  
    '''
    initialize a list of vectors where values are independent drawn from N(0, 1/N)
    '''
    X = np.random.normal(loc=0.0, scale=1/math.sqrt(dim), size=(N, dim))
    return X


# ### Process description files

# In[15]:


def gameDescFromFile(filename):

    f = open(fileName, 'r')
    lines = f.readlines()
    f.close()

    return getGameDescriptionFromLines(lines)


# pass e.g. gameString.replace('\t', '    ').split('\n')
# as returned by writeTheoryToTxt
#
def getGameDescriptionFromLines(lines, game_name=None, approachAvoid=False):

    #pprint(lines)
        
    # index of the first line in the sprite set
    spriteIdx = None
    # index of the first line in the interaction set
    interactionIdx = None
    # index of the first line in the termination
    terminationIdx = None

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
    
    spriteSet = []
    interactionSet = []
    terminationSet = []

    # store information of the sprite set
    for row in lines[spriteIdx:]:
        
        # reaches an empty line
        if row.split() == []:
            continue
            
        # reaches the end of the sprite set
        if row.split()[0] in nonSpriteSet:
            break
            
        # still inside the sprite set
        tokens = row.split()
        sprite_info = {}

        if len(tokens) < 3:
            logging.error('NO SPRITE TYPE' + str(tokens)) # TODO zelda enemy sprite; assert false for theories
            continue

        if approachAvoid:
            # each spright has single attribute: approach/avoid/neutral, as requested by reviewer 1 

            # Determine sprite kind by color
            color = None
            for token in tokens[2:]:
                if "=" in token:
                    field, value = token.split("=")
                    # cooldown, spawnCooldown, speed, total, prob, limit
                    # orientation, color eliminated
                    # momchil TODO: brain might care about color, even in theory region
                    if field == 'color':
                        color = value

            if color is None:
                print 'No sprite color!!!!!!' 
                embed()

            if game_name not in sprite_valences:
                print 'Unrecognized game name', game_name
                embed()

            if color in sprite_valences[game_name]['approach_colors']:
                sprite_type = 'approach'
            elif color in sprite_valences[game_name]['avoid_colors']:
                sprite_type = 'avoid'
            else:
                sprite_type = 'neutral'

            sprite_info["name"] = tokens[0]
            sprite_info["type"] = sprite_type
        
        else:
            # otherwise, just parse sprite attributes
            sprite_info["name"] = tokens[0]
            sprite_info["type"] = tokens[2]
            
            for token in tokens[2:]:
                if "=" in token:
                    field, value = token.split("=")
                    # cooldown, spawnCooldown, speed, total, prob, limit
                    # orientation, color eliminated
                    # momchil TODO: brain might care about color, even in theory region
                    if field in ['color', 'singleton', 'cons', 'rotateInPlace', 'autotling', 'frameRate', 'portal', 'total']:
                        continue
                    if field == "speed":
                        if float(value) < 0.5:
                            value = "slow"
                        else:
                            value = "fast"
                    if field == "cooldown":
                        if float(value) < 4:
                            value = "slow"
                        else:
                            value = "fast"
                    if field == "limit":
                        if float(value) < 6:
                            value = "few"
                        else:
                            value = "many"
                    if field == "spawnCooldown":
                        if float(value) < 10:
                            value = "few"
                        else:
                            value = "many"
                    if field == "prob":
                        if float(value) < 0.03:
                            value = "slow"
                        else:
                            value = "fast"
                    if field == 'stype':
                        sprite_info[field + "_" + tokens[2]] = value
                    else:
                        sprite_info[field] = value

        spriteSet.append(sprite_info)

    # stores information of the interaction set
    for row in lines[interactionIdx:]:
        
        # if empty line
        if row.split() == []:
            continue
        
        # if the present line is commented out
        if row.split()[0][0] == "#":
            continue
        
        # reaches the end of the interaction set
        if row.split()[0] in nonInteractionSet:
            break
        
        # ignores the interaction of "nothing"
        if row.split()[3] == "nothing":
            continue
            
        if row.split()[3] == "stepBack":
            continue
            
        tokens = row.split()
        agent = tokens[1]
        patient = tokens[0]
        interaction = tokens[3]
        parameters = {}
        
        if len(tokens) > 4:
            for token in tokens[4:]:
                if "#" in token:
                    continue
                else:
                    field, value = token.split("=")
                    
                    if field == "limit":
                        if float(value) < 0:
                            value = "negative"
                        else:
                            value = "positive"
                    elif field == "value":
                        if float(value) < 0:
                            value = "negative"
                        else:
                            value = "positive"
                    
                    if field == "stype":
                        parameters[field + "_" + interaction] = value
                    else:
                        parameters[field] = value
        
        if agent == "EOS" or patient == "EOS":
            logging.error("there shouldn't be EOS") # TODO momchil
            continue
            
        # distinguish roles of the same type across interactions
        interaction_info = {"agent_" + str(interaction): agent, "patient_" + str(interaction): patient, "interaction": interaction, "parameters": parameters}
        interactionSet.append(interaction_info)

    # stores information of the termination set
    for row in lines[terminationIdx:]:
        
        # if empty line
        if row.split() == []:
            continue
        
        # if the present line is commented out
        if row.split()[0][0] == "#":
            continue
        
        # reaches the end of the termination set
        if row.split()[0] in nonTerminationSet:
            break
        
        tokens = row.split()
        termination_type = None
        stype_obj = None
        outcome = None
        # novelty terminations
        s1_obj = None
        s2_obj = None
        
        for i, token in enumerate(tokens):
            if i == 0:
                termination_type = token
                continue
            info = token.split("=")
            if info[0] == 'stype':
                stype_obj = info[1]
            elif info[0] == 's1':
                s1_obj = info[1]
            elif info[0] == 's2':
                s2_obj = info[1]
            elif info[0] == 'win':
                outcome = info[1]
            elif termination_type == "Timeout" and info[0] == "limit":
                continue
                
        # distinguish roles of the same type across interactions
        if stype_obj is not None:
            termination_info = {"termination_type": termination_type, "stype" + "_" + termination_type: stype_obj, "outcome": outcome}
        elif s1_obj is not None:
            # novelty termination
            assert s2_obj is not None
            assert termination_type == 'NoveltyTermination'
            termination_info = {"termination_type": termination_type, "s1" + "_" + termination_type: s1_obj, "s2" + "_" + termination_type: s2_obj, "outcome": outcome}
        else:
            termination_info = {"termination_type": termination_type, "outcome": outcome}
        terminationSet.append(termination_info)
            
    gameDesc = {"sprites": spriteSet, "interactions": interactionSet, "terminations": terminationSet}
    return gameDesc



# a sample of HRR embeddings
# as if it's a single "subject"
#
class SubjectHRR(object):

    # K: the maximum number of terms to be combined
    # N: the number of atomic values in the language
    # E: the probability of error
    def __init__(self, K, N, E):
        self.D = int(math.ceil(dim(K, N, E)))
        self.embeddings = {}

    def genEmbedding(self):
        return np.random.normal(loc=0.0, scale=1.0/math.sqrt(self.D), size=(self.D))

    def embedToken(self, token):
        if token not in self.embeddings.keys():
            self.embeddings[token] = self.genEmbedding()
            logging.debug('                                        generating ' + token) #, ': ', self.embeddings[token]
        return self.embeddings[token]

    def embedGame(self, gameDesc, normalize, concat=False, novelty=True):
        
        #pprint(gameDesc)

        game_HRR = np.zeros(self.D)
        spriteSet_HRR = np.zeros(self.D)
        interactionSet_HRR = np.zeros(self.D)
        terminationSet_HRR = np.zeros(self.D)
        noveltySet_HRR = np.zeros(self.D)

        sprite_set = gameDesc['sprites']
        interaction_set = gameDesc['interactions']
        termination_set = gameDesc['terminations']
    
        sprite_embeddings = {}

        logging.debug('...sprites')
        
        # first embed non-stype sprites: base vectors should have an expected length of 1
        for sprite_info in sprite_set:
            sprite_name = sprite_info['name']
            sprite_embedding = np.zeros(self.D)
            s = False
            for field in sprite_info.keys():
                if 'stype' in field:
                    s = True
            logging.debug('    :: ' + sprite_name)
            if s:
                continue
            else:
                for field, val in sprite_info.iteritems():
                    if field == 'name':
                        continue
                    else:
                        logging.debug('          + ' + field + ' * ' + val)
                        feature_embedding = encode(self.embedToken(field), self.embedToken(val))
                        sprite_embedding = np.add(sprite_embedding, feature_embedding)
            sprite_embedding = sprite_embedding / np.sqrt(np.sum(np.square(sprite_embedding))) # unit length TODO legit? see X.E in Plate 1995
            sprite_embeddings[sprite_name] = sprite_embedding
            
        logging.debug('...more sprites')

        # then let's deal with stype sprites whose stype arguments are already embedded: base vectors should have an expected length of 1
        moreRemaining = True
        it = 0
        while moreRemaining:

            it += 1 
            if it == 100:
                # TODO happens rarely, e.g. for subj 3; just ignore for now.. TODO FIXME
                logging.error('RECURSIVE SPRITE STYPES! ignoring...')
                break

            moreRemaining = False
        
            for sprite_info in sprite_set:
                sprite_name = sprite_info['name']
                sprite_embedding = np.zeros(self.D)
                logging.debug('    :: ' + sprite_name)
                if sprite_name in sprite_embeddings.keys():
                    continue
                s = None
                for field in sprite_info.keys():
                    if 'stype' in field:
                        assert s is None # can't have 2 stypes
                        s = field
                stype = sprite_info[s]
                if stype == sprite_name:
                    # self-referential / recursive stype
                    # handle by special casing TODO hack
                    #
                    sprite_info[s] = 'recursive'
                if stype not in sprite_embeddings.keys() and stype != 'recursive':
                    moreRemaining = True
                    continue
                else:
                    for field, val in sprite_info.iteritems():
                        if field == 'name':
                            continue
                        elif 'stype' in field and val != 'recursive':
                            logging.debug('             + ' + field + ' * sprite ' + val)
                            feature_embedding = encode(self.embedToken(field), sprite_embeddings[val])
                            sprite_embedding = np.add(sprite_embedding, feature_embedding)
                        else:
                            logging.debug('             + ' + field + ' * ' + val)
                            feature_embedding = encode(self.embedToken(field), self.embedToken(val))
                            sprite_embedding = np.add(sprite_embedding, feature_embedding)
                sprite_embedding = sprite_embedding / np.sqrt(np.sum(np.square(sprite_embedding))) # unit length TODO legit? see X.E in Plate 1995
                sprite_embeddings[sprite_name] = sprite_embedding
        
        for sprite in sprite_embeddings:
            spriteSet_HRR = np.add(spriteSet_HRR, sprite_embeddings[sprite])

        
        logging.debug('...interactions')

        for interaction_info in interaction_set:
            interaction_embedding = np.zeros(self.D)

            logging.debug(interaction_info)

            for field, val in interaction_info.iteritems():
                if field is not "parameters":
                    #if field not in embeddings or (interaction_info[field] not in embeddings and interaction_info[field] not in sprite_embeddings):
                    #    print("{}, {}".format(field, interaction_info[field]))
                    if 'agent' in field or 'patient' in field:
                        logging.debug('             + ' + field + ' * sprite ' + val)
                        if val not in sprite_embeddings:
                            logging.error('NO SUCH SPRITE ' + val) # TODO helper rand & missile; add assert for theories
                            continue
                        embedding = encode(self.embedToken(field), sprite_embeddings[val])
                        interaction_embedding = np.add(interaction_embedding, embedding)
                    else:
                        logging.debug('             + ' + field + ' * ' + val)
                        embedding = encode(self.embedToken(field), self.embedToken(val))
                        interaction_embedding = np.add(interaction_embedding, embedding)
                else:
                    for subfield in val:
                        if val[subfield] in sprite_embeddings.keys():
                            logging.debug('             + ' + field + ' * sprite ' + val[subfield])
                            if val[subfield] not in sprite_embeddings:
                                print 'NO SUCH SPRITE ', val[subfield] # TODO add assert for theories
                                continue
                            embedding = encode(self.embedToken(subfield), sprite_embeddings[val[subfield]])
                            interaction_embedding = np.add(interaction_embedding, embedding)
                        else:
                            logging.debug('             + ' + field + ' * ' + val[subfield])
                            embedding = encode(self.embedToken(subfield), self.embedToken(val[subfield]))
                            interaction_embedding = np.add(interaction_embedding, embedding)
            interactionSet_HRR = np.add(interactionSet_HRR, interaction_embedding)

        logging.debug('...terminations')
        
        for termination_info in termination_set:
            termination_embedding = np.zeros(self.D)

            logging.debug(termination_info)

            for field, val in termination_info.iteritems():
                if 'stype' in field or 's1' in field or 's2' in field:
                    logging.debug('             + ' + field + ' * sprite ' + val)
                    if val not in sprite_embeddings:
                        logging.error('NO SUCH SPRITE ' + val) # TODO add assert for theories
                        continue
                    embedding = encode(self.embedToken(field), sprite_embeddings[val])
                    termination_embedding = np.add(termination_embedding, embedding)
                else:
                    logging.debug('             + ' + field + ' * ' + val)
                    embedding = encode(self.embedToken(field), self.embedToken(val))
                    termination_embedding = np.add(termination_embedding, embedding)

            if termination_info['termination_type'] == 'NoveltyTermination':
                logging.debug('                                  ...adding to noveltySet_HRR')
                noveltySet_HRR = np.add(noveltySet_HRR, termination_embedding)
            else:
                logging.debug('                                  ...adding to terminationSet_HRR')
                terminationSet_HRR = np.add(terminationSet_HRR, termination_embedding)

        if novelty:
            logging.debug('                                adding novelty terminations to termination HRR')
            terminationSet_HRR = np.add(terminationSet_HRR, noveltySet_HRR)

        if normalize == 2:
            # Z score
            spriteSet_HRR = scipy.stats.zscore(spriteSet_HRR)   
            interactionSet_HRR = scipy.stats.zscore(interactionSet_HRR)   
            terminationSet_HRR = scipy.stats.zscore(terminationSet_HRR)   
            noveltySet_HRR = scipy.stats.zscore(noveltySet_HRR)   
        elif normalize == 1:
            # normalized to unit vector length
            # see X.E in Plate 1995
            spriteSet_HRR = spriteSet_HRR / np.sqrt(np.sum(np.square(spriteSet_HRR)))
            interactionSet_HRR = interactionSet_HRR / np.sqrt(np.sum(np.square(interactionSet_HRR)))
            terminationSet_HRR = terminationSet_HRR / np.sqrt(np.sum(np.square(terminationSet_HRR)))
            noveltySet_HRR = noveltySet_HRR / np.sqrt(np.sum(np.square(noveltySet_HRR)))
        elif normalize == 0:
            pass
        else:
            assert False, 'bad normalize'

        if concat:
            logging.debug('                                concatenating HRRs for game_HRR')
            game_HRR = np.concatenate((spriteSet_HRR, interactionSet_HRR, terminationSet_HRR))
        else:
            logging.debug('                                adding HRRs for game_HRR')
            game_HRR = np.add(game_HRR, spriteSet_HRR)
            game_HRR = np.add(game_HRR, interactionSet_HRR)
            game_HRR = np.add(game_HRR, terminationSet_HRR)

        if normalize == 2:
            game_HRR = scipy.stats.zscore(game_HRR)    
        elif normalize == 1:
            game_HRR = game_HRR / np.sqrt(np.sum(np.square(game_HRR)))
        else:
            assert False, 'bad normalize'

                
        return game_HRR, spriteSet_HRR, interactionSet_HRR, terminationSet_HRR, noveltySet_HRR

    def embedState(self, state, normalize):
        
        #pprint(gameDesc)

        state_HRR = np.zeros(self.D)
        objects_HRR = np.zeros(self.D)
        effects_HRR = np.zeros(self.D)

        logging.debug('...objects')
        
        # embed objects and their positions
        for key, ss in state['objects'].iteritems():
            for pos, attrs in ss.iteritems():
                # pos is str, e.g. '(140, 40)'
                x = np.zeros(self.D)
                y = np.zeros(self.D)
                x[int(attrs['x'] / fMRI_screensize[0] * self.D)] = 1
                y[int(attrs['y'] / fMRI_screensize[1] * self.D)] = 1
                x = scipy.ndimage.gaussian_filter1d(x, self.D / 10)
                y = scipy.ndimage.gaussian_filter1d(y, self.D / 10)

                color_HRR = encode(self.embedToken('color'), self.embedToken(attrs['colorName'])) 
                x_HRR = encode(self.embedToken('x'), x)
                y_HRR = encode(self.embedToken('y'), y)
                object_HRR = encode(self.embedToken('object'), color_HRR + x_HRR + y_HRR)
                objects_HRR = np.add(objects_HRR, object_HRR)

        # Embed effects
        for effect in state['effectListByColor']:
            type_HRR = encode(self.embedToken('type'), self.embedToken(effect[0]))
            agent_HRR = encode(self.embedToken('agent'), self.embedToken(effect[1]))
            patient_HRR = encode(self.embedToken('patient'), self.embedToken(effect[2]))
            effect_HRR = encode(self.embedToken('effect'), type_HRR + agent_HRR + patient_HRR)
            effects_HRR = np.add(effects_HRR, effect_HRR)
            
        # normalize
        if normalize == 2:
            # Z score
            objects_HRR = scipy.stats.zscore(objects_HRR)   
            effects_HRR = scipy.stats.zscore(effects_HRR)   
        elif normalize == 1:
            # normalized to unit vector length
            # see X.E in Plate 1995
            objects_HRR = objects_HRR / np.sqrt(np.sum(np.square(objects_HRR)))
            effects_HRR = effects_HRR / np.sqrt(np.sum(np.square(effects_HRR)))
        elif normalize == 0:
            pass
        else:
            assert False, 'bad normalize'

        state_HRR = np.add(objects_HRR, effects_HRR)

        return state_HRR



    def embedTheory(self, theory):

        theory_HRR = np.zeros(self.D)
        spriteSet_HRR = np.zeros(self.D)
        interactionSet_HRR = np.zeros(self.D)
        terminationSet_HRR = np.zeros(self.D)

        sprite_embeddings = {}

        logging.debug('...terminations')

        for terminationRule in theory.terminationSet:
            if terminationRule.ruleType in ['TimeoutRule']:
                pass
        



def sanity(dist='correlation'):

    nsamples = 100
    K = 10
    N = 10
    E = 0.05

    rm, game_names, rs = gen_ground_truth_RDMs(K, N, E, nsamples, dist, shuffle=False)
    rsem = np.std(rs, axis=0) / math.sqrt(nsamples)

    _, _, null_rs = gen_ground_truth_RDMs(K, N, E, nsamples, dist, shuffle=True)
    
    ng = len(game_names)

    # compute Spearman rank correlations for every other pair of subjects
    # to make sure they are consistent
    #
    rhos = []
    null_rhos = []
    ix = np.triu_indices(ng, 1)
    for i in range(0,nsamples,2):
        rho = scipy.stats.spearmanr(rs[i,ix[0],ix[1]], rs[i+1,ix[0],ix[1]]).correlation
        rhos.append(rho)

        null_rho = scipy.stats.spearmanr(null_rs[i,ix[0],ix[1]], rs[i+1,ix[0],ix[1]]).correlation
        null_rhos.append(null_rho)

    rm = np.mean(rs, axis=0)
    rsem = np.std(rs, axis=0) / math.sqrt(nsamples)

    return rm, rsem, rs, null_rs, rhos, null_rhos, game_names



# generate many RDMs from random "subjects" i.e. embeddings
# also generate null distribution for sanity checking
#
def gen_ground_truth_RDMs(K=10, N=10, E=0.05, nsamples=100, dist='correlation', shuffle=False):

    from pymongo import MongoClient

    db = client[utils.MONGO_DB]

    # coupled with neurosynth_rsa_HRR.m
    game_names = [
        "vgfmri3_chase",
        "vgfmri3_helper",
        "vgfmri3_bait",
        "vgfmri3_lemmings",
        "vgfmri3_plaqueAttack",
        "vgfmri3_zelda"
    ]

    games = []
    for i in range(len(game_names)):
        game = db.games.find_one({'name': game_names[i]})
        games.append(game)
    ng = len(games)

    game_RDMs = np.zeros((nsamples, ng, ng))
    sprite_RDMs = np.zeros((nsamples, ng, ng))
    interaction_RDMs = np.zeros((nsamples, ng, ng))
    termination_RDMs = np.zeros((nsamples, ng, ng))
    novelty_RDMs = np.zeros((nsamples, ng, ng))

    for i in range(nsamples):
        #logging.info('iter ' + str(i)) 
        print i

        subj = SubjectHRR(K, N, E)
        
        game_HRR = np.zeros((len(games), subj.D))
        sprite_HRR = np.zeros((len(games), subj.D))
        interaction_HRR = np.zeros((len(games), subj.D))
        termination_HRR = np.zeros((len(games), subj.D))
        novelty_HRR = np.zeros((len(games), subj.D))
        for j in range(ng):
            game = games[j]

            logging.debug(' ---------------' + game_names[j])

            lines = game['descs'][0].replace('\t', '    ').split('\n')
            desc = getGameDescriptionFromLines(lines)
            
            game_HRR[j,:], sprite_HRR[j,:], interaction_HRR[j,:], termination_HRR[j,:], novelty_HRR[j,:] = subj.embedGame(desc, normalize=False)

        if shuffle:
            np.random.shuffle(game_HRR) # null distr

        if dist == 'correlation':
            game_RDM = 1 - np.corrcoef(game_HRR)
            sprite_RDM = 1 - np.corrcoef(sprite_HRR)
            interaction_RDM = 1 - np.corrcoef(interaction_HRR)
            termination_RDM = 1 - np.corrcoef(termination_HRR)
            novelty_RDM = 1 - np.corrcoef(novelty_HRR)
        elif dist == 'cosine':
            game_RDM = 1 - k.cosine_similarity(game_HRR)
            sprite_RDM = 1 - k.cosine_similarity(sprite_HRR)
            interaction_RDM = 1 - k.cosine_similarity(interaction_HRR)
            termination_RDM = 1 - k.cosine_similarity(termination_HRR)
            novelty_RDM = 1 - k.cosine_similarity(novelty_HRR)
        elif dist == 'euclidean':
            game_RDM = k.euclidean_distances(game_HRR)
            sprite_RDM = k.euclidean_distances(sprite_HRR)
            interaction_RDM = k.euclidean_distances(interaction_HRR)
            termination_RDM = k.euclidean_distances(termination_HRR)
            novelty_RDM = k.euclidean_distances(novelty_HRR)
        else: 
            assert False, 'invalid distance metric'

        game_RDMs[i,:,:] = game_RDM
        sprite_RDMs[i,:,:] = sprite_RDM
        interaction_RDMs[i,:,:] = interaction_RDM
        termination_RDMs[i,:,:] = termination_RDM
        novelty_RDMs[i,:,:] = novelty_RDM

    game_RDM = np.mean(game_RDMs, axis=0)
    sprite_RDM = np.mean(sprite_RDMs, axis=0)
    interaction_RDM = np.mean(interaction_RDMs, axis=0)
    termination_RDM = np.mean(termination_RDMs, axis=0)
    novelty_RDM = np.mean(novelty_RDMs, axis=0)

    return game_RDM, sprite_RDM, interaction_RDM, termination_RDM, novelty_RDM, game_names




# export ground truth HRR RDMs to matlab
#
def gen_and_export_RDMs_to_matlab(K, N, E, nsamples, dist):

    filename = os.path.join(matDir, 'HRR_groundtruth_RDM_K=%d_N=%d_E=%.3f_nsamples=%d_dist=%s.mat' % (K, N, E, nsamples, dist))

    game_RDM, sprite_RDM, interaction_RDM, termination_RDM, novelty_RDM, game_names = gen_ground_truth_RDMs(K, N, E, nsamples, dist)

    g = np.zeros((len(game_names),), dtype=np.object)
    g[:] = game_names

    scipy.io.savemat(filename, {'game_RDM': game_RDM, 'sprite_RDM': sprite_RDM, 'interaction_RDM': interaction_RDM, 'termination_RDM': termination_RDM, 'novelty_RDM': novelty_RDM, 'game_names': game_names})



def get_behavioral_run_id(subj_id, SPM_run_id):
    run_ids = np.where(goodRuns[subj_id - 1])[0] + 1
    return run_ids[SPM_run_id - 1]

# helper to read multi from matlab (must have created it first with ccnl_check_multi)
#
def get_onsets_and_durs_from_beta_series_GLM(glmodel, subj_id, SPM_run_id):

    run_id = get_behavioral_run_id(subj_id, SPM_run_id)
    filename = os.path.join(matDir, 'vgdl_create_multi_glm%d_subj%d_run%d.mat' % (glmodel, subj_id, run_id))
    print 'get_onsets_and_durs_from_beta_series_GLM: ', subj_id, SPM_run_id, '(', run_id, ') -- ', filename
    
    import h5py

    onsets = []
    durations = []
    with h5py.File(filename, 'r') as f: # make sure to save with -v7.3, otherwise doesn't work...
        
        n = len(f['multi']['onsets'][()])
        for i in range(n):
            onsets.append(f[f['multi']['onsets'][i][0]][()][0][0])
            durations.append(f[f['multi']['durations'][i][0]][()][0][0])

    return onsets, durations

# get squence of unique HRRs for subject's inferred theories
# faster, and also used for decoding (we pass those to MATLAB which recombines them, convolves with the HRF, computes the kernels, and fits the GP in the same loop)
# copy of gen_subject_HRRs
#
def gen_subject_unique_HRRs(subj_id, K=10, N=10, E=0.05, nsamples=100, normalize=False):
    subj_id = str(subj_id)

    db = client[utils.MONGO_DB]

    subj = db.subjects.find_one({'subj_id': subj_id})

    # get plays
    query = {'subj_id': subj_id, 'run_id': {'$lt': 7}}
    plays = db.plays.find(query, {'_id': 1}).sort('start_time')
    pks = []
    for play in plays:
        pks.append(play['_id'])
    del plays # close cursor, o/w screws things up

    # "subject" embeddings: have multiple (nsamples), for robustness
    samples = [SubjectHRR(K, N, E) for _ in range(nsamples)]
   
    theory_HRRs = [[] for _ in range(nsamples)] 
    sprite_HRRs = [[] for _ in range(nsamples)] 
    interaction_HRRs = [[] for _ in range(nsamples)]
    termination_HRRs = [[] for _ in range(nsamples)] 
    novelty_HRRs = [[] for _ in range(nsamples)] 
    ts = []
    run_id = []
    play_key = []
    frame = []
    block_ons_idx = []
    block_offs_idx = []
    game_names = []

    then0 = time.time()

    last_block_id = None

    gameStrings = []  # theories as strings
    gameString_to_id = dict()  # reverse mapping for gameStrings 
    theories = []
    theory_id_seq = []

    for pk in pks:

        then = time.time()

        query = {'_id': pk}
        play = db.plays.find_one(query)
        assert play['subj_id'] == subj_id

        game = subj['games'][play['game_id']]
        print 'gen_subject_HRRs: subj %s, run %d, block %d, instance %d, play %d: %s (%s), desc %d, level %d' % (play['subj_id'], play['run_id'], play['block_id'], play['instance_id'], play['play_id'], game['name'], game['fake_name'], play['desc_id'], play['level_id'])

        # get regressors
        q = {'play_key': play['_id']}
        print q
        print db.empa_regressors.count(q)
        assert db.empa_regressors.count(q) <= 1, 'Too many regressors!' 
        if db.empa_regressors.count(q) == 0:
            print 'skipping (e.g. Sokoban)'
            continue
        regs = db.empa_regressors.find(q).sort('ts', -1)
        reg = None
        for reg in regs:
            break # just take the latest one

        if last_block_id != play['block_id']:
            if last_block_id is not None:
                block_offs_idx.append(len(ts))
            block_ons_idx.append(len(ts))
            last_block_id = play['block_id']

        # get states
        zstates = play['zstates']
        states = core.VGDLParser.decompress(zstates)
        states = states['states'] # dummy dict

        # load theories from disk
        with open(reg['regressors']['theory_filename'], 'r') as f:
            reg['regressors']['theory'] = cloudpickle.load(f)

        # create temporary environment just to convert theory to VGDL description
        # roughly main steps from:
        # - fmri_empaRepaly.py
        # - vgdl/environment.py: playCurriculum.py
        # - vgdl/environment.py: playEpisode.py
        # - vgdl/EMPA.py: initializeHypotheses and initializeVrle
        game_name = game['name']
        task_ID = 'subj={}'.format(subj_id)
        agent = Agent('full', game_name, hyperparameter_sets=hyperparameter_sets, hyperparameter_index='short-term', metacontroller_index=0, IW_k=1, extra_atom_allowed=True, task_ID=task_ID)
        environment = Environment(game_name, agent, task_ID=task_ID, produce_printout=False)
        environment.gameString = play['game_str']
        environment.levelString = play['level_str']
        environment.playback_states = None
        environment.playback_keystates = None
        environment.initializeEnvironment()
        symbolDict = generateSymbolDict(environment.environment)

        print 'loading play time: ', (time.time() - then)

        then = time.time()

        for i in range(0, len(reg['regressors']['theory'])):
            theory = reg['regressors']['theory'][i][0]

            # convert theory to VGDL description
            gameString, _, _ = writeTheoryToTxt(environment.environment, theory, symbolDict, "./theory_files/{}_{}.py_auto_HRR".format(agent.gameFilename, task_ID))

            if gameString not in gameString_to_id.keys():
                # previously unseen theory

                gameLines = gameString.replace('\t', '    ').split('\n')
                gameDesc = getGameDescriptionFromLines(gameLines)

                # save it
                gameString_to_id[gameString] = len(gameString_to_id)
                gameStrings.append(gameString)
                theories.append(theory)

                # note each new row = unique theory, not frame
                for j in range(nsamples):
                    theory_HRR, sprite_HRR, interaction_HRR, termination_HRR, novelty_HRR = samples[j].embedGame(gameDesc, normalize)
                    theory_HRRs[j].append(theory_HRR)
                    sprite_HRRs[j].append(sprite_HRR)
                    interaction_HRRs[j].append(interaction_HRR)
                    termination_HRRs[j].append(termination_HRR)
                    novelty_HRRs[j].append(novelty_HRR)

            theory_id = gameString_to_id[gameString]
            assert gameStrings[theory_id] == gameString

            theory_id_seq.append(theory_id)
            frame.append(reg['regressors']['theory'][i][1])
            ts.append(reg['regressors']['theory'][i][2] - play['run_start_ts'])
            play_key.append(str(play['_id']))
            run_id.append(play['run_id'])
            game_names.append(game_name)

        print 'HRR time: ', (time.time() - then)

    block_offs_idx.append(len(ts))

    print 'total time: ', (time.time() - then0)

    return theory_id_seq, gameString_to_id, gameStrings, theories, theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, play_key, frame, block_ons_idx, block_offs_idx, game_names



# get squence of HRRs for subject's inferred theories
#
def gen_subject_HRRs(subj_id, K=10, N=10, E=0.05, nsamples=100, normalize=False, concat=False, novelty=False):
    subj_id = str(subj_id)

    db = client[utils.MONGO_DB]

    subj = db.subjects.find_one({'subj_id': subj_id})

    # get plays
    query = {'subj_id': subj_id, 'run_id': {'$lt': 7}}
    plays = db.plays.find(query, {'_id': 1}).sort('start_time')
    pks = []
    for play in plays:
        pks.append(play['_id'])
    del plays # close cursor, o/w screws things up

    # "subject" embeddings: have multiple (nsamples), for robustness
    samples = [SubjectHRR(K, N, E) for _ in range(nsamples)]
   
    theory_HRRs = [[] for _ in range(nsamples)] 
    sprite_HRRs = [[] for _ in range(nsamples)] 
    interaction_HRRs = [[] for _ in range(nsamples)]
    termination_HRRs = [[] for _ in range(nsamples)] 
    novelty_HRRs = [[] for _ in range(nsamples)] 
    ts = []
    run_id = []
    play_key = []
    frame = []
    block_ons_idx = []
    block_offs_idx = []

    then0 = time.time()

    last_block_id = None

    for pk in pks:

        then = time.time()

        query = {'_id': pk}
        projection = {'subj_id': 1, 'run_id': 1, 'block_id': 1, 'instance_id': 1, 'play_id': 1, 'game_id': 1, '_id': 1, 
                'desc_id': 1, 'level_id': 1, 'game_str': 1, 'level_str': 1, 'run_start_ts': 1}
        play = db.plays.find_one(query, projection)
        assert play['subj_id'] == subj_id

        game = subj['games'][play['game_id']]
        print 'gen_subject_HRRs: subj %s, run %d, block %d, instance %d, play %d: %s (%s), desc %d, level %d' % (play['subj_id'], play['run_id'], play['block_id'], play['instance_id'], play['play_id'], game['name'], game['fake_name'], play['desc_id'], play['level_id'])

        # get regressors
        q = {'play_key': play['_id']}
        proj = {'regressors.theory_filename': 1}

        print q
        #print db.empa_regressors.count(q)
        print db.cannon_repro_regressors.count(q)
        assert db.cannon_repro_regressors.count(q) <= 1, 'Too many regressors!' 
        if db.cannon_repro_regressors.count(q) == 0:
            print 'skipping (e.g. Sokoban)'
            continue
        regs = db.cannon_repro_regressors.find(q).sort('ts', -1)
        reg = None
        for reg in regs:
            break # just take the latest one

        if last_block_id != play['block_id']:
            if last_block_id is not None:
                block_offs_idx.append(len(ts))
            block_ons_idx.append(len(ts))
            last_block_id = play['block_id']

        '''
        # get states
        zstates = play['zstates']
        states = core.VGDLParser.decompress(zstates)
        states = states['states'] # dummy dict
        '''

        # load theories from disk
        theory_filename = reg['regressors']['theory_filename']
        # from Canon to fasse
        # REPRO: the pickles were moved after the EMPA replay; point TOMOV2023_THEORIES_DIR at the directory
        # that holds theory_<play_key>_<ts>.pickle (originally VGDL/theories_cannon_repro_regressors/).
        if os.environ.get('TOMOV2023_THEORIES_DIR'):
            theory_filename = os.path.join(os.environ['TOMOV2023_THEORIES_DIR'], os.path.basename(theory_filename))
        with open(theory_filename, 'r') as f:
            reg['regressors']['theory'] = cloudpickle.load(f)

        # create temporary environment just to convert theory to VGDL description
        # roughly main steps from:
        # - fmri_empaRepaly.py
        # - vgdl/environment.py: playCurriculum.py
        # - vgdl/environment.py: playEpisode.py
        # - vgdl/EMPA.py: initializeHypotheses and initializeVrle
        game_name = game['name']
        task_ID = 'subj={}'.format(subj_id)
        agent = Agent('full', game_name, hyperparameter_sets=hyperparameter_sets, hyperparameter_index='short-term', metacontroller_index=0, IW_k=1, extra_atom_allowed=True, task_ID=task_ID)
        environment = Environment(game_name, agent, task_ID=task_ID, produce_printout=False)
        environment.gameString = play['game_str']
        environment.levelString = play['level_str']
        environment.playback_states = None
        environment.playback_keystates = None
        environment.initializeEnvironment()
        symbolDict = generateSymbolDict(environment.environment)

        print 'loading play time: ', (time.time() - then)

        then = time.time()

        for i in range(0, len(reg['regressors']['theory'])):
            theory = reg['regressors']['theory'][i][0]

            # convert theory to VGDL description
            gameString, _, _ = writeTheoryToTxt(environment.environment, theory, symbolDict, "./theory_files/{}_{}.py_auto_HRR".format(agent.gameFilename, task_ID))
            gameLines = gameString.replace('\t', '    ').split('\n')

            gameDesc = getGameDescriptionFromLines(gameLines, game_name, APPROACH_AVOID)  # REPRO: was hardcoded True

            for j in range(nsamples):
                theory_HRR, sprite_HRR, interaction_HRR, termination_HRR, novelty_HRR = samples[j].embedGame(gameDesc, normalize, concat, novelty)
                theory_HRRs[j].append(theory_HRR)
                sprite_HRRs[j].append(sprite_HRR)
                interaction_HRRs[j].append(interaction_HRR)
                termination_HRRs[j].append(termination_HRR)
                novelty_HRRs[j].append(novelty_HRR)

            frame.append(reg['regressors']['theory'][i][1])
            ts.append(reg['regressors']['theory'][i][2] - play['run_start_ts'])
            play_key.append(str(play['_id']))
            run_id.append(play['run_id'])

        print 'HRR time: ', (time.time() - then)

        #break # TODO !!!!!!!! rm


    block_offs_idx.append(len(ts))

    print 'total time: ', (time.time() - then0)

    return theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, play_key, frame, block_ons_idx, block_offs_idx


# aggregate single sample HRRs in range
#
def aggregate_HRRs(HRRs, st, en, agg):

    if agg == 'avg':
        HRR = np.zeros(HRRs[st].shape)
        for i in range(st,en):
            HRR = np.add(HRR, HRRs[i])
        HRR = HRR / (en - st)

    elif agg == 'last':
        HRR = HRR[en - 1]

    else:
        assert False, 'invalid aggregate'

    return HRR


# convolve single sample HRR timecourses with HRF 
# logic from spm_get_ons.m and spm_Volterra.m, as used in spm_fMRI_design.m
#
def convolve_HRRs(HRRs, ts, run_id, block_ons_idx, block_offs_idx):

    assert len(block_ons_idx) == len(block_offs_idx)

    # convert to proper 2D array, rows = frames, columns = features
    HRRs = np.concatenate([np.reshape(HRR, (1,len(HRR))) for HRR in HRRs], axis=0)

    # REPRO: only SPM.nscan and SPM.xBF are read; SPM73_basis.mat holds exactly those fields, extracted from
    # glmOutput/model1/subj1/SPM.mat (saved -v7.3). Override with TOMOV2023_SPM73_MAT.
    filename = os.environ.get('TOMOV2023_SPM73_MAT', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'SPM73_basis.mat'))

    import h5py

    with h5py.File(filename, 'r') as f:
        assert len(f['SPM']['nscan']) == 6

    nruns = max(run_id)
    assert nruns <= 6

    Xx = []
    r_id = [] 
    Xsf = []

    for s in range(nruns): # from spm_fMRI_design.m

        which = np.array(run_id) == s + 1

        with h5py.File(filename, 'r') as f:
            # from spm_get_ons.m
            #
            k = int(f['SPM']['nscan'][s][0])
            assert k == 283 # # of TRs

            T = int(f['SPM']['xBF']['T'][0][0])
            assert T == 16 # resolution: # of time points per TR

            dt = f['SPM']['xBF']['dt'][0][0]
            assert dt == 0.1250 # resolution: # of seconds per time point (T * dt = 2 s = TR)

            UNITS = u''.join(unichr(c) for c in f['SPM']['xBF']['UNITS'])
            assert UNITS == 'secs'
            TR = 1 # not actual TR, b/c units of dt are in seconds

            bf = f['SPM']['xBF']['bf'][()]
            bf = np.reshape(bf, bf.shape[1]) # make 1-D
            assert bf.shape[0] == 257

        # calculate durations separately for each play, because we assume consecituve frames within play
        # and need to take special care for the last frame
        # update: don't do it; assume theory lingers between plays
        #dur = np.array([])
        #for i in range(len(block_ons_idx)):
        #    st = block_ons_idx[i]
        #    en = block_offs_idx[i] # + 1

        #    if run_id[st] != s + 1: 
        #        continue

        #    print st, en
        #    d = np.array(ts[st+1:en]) - np.array(ts[st:en-1])
        #    d = np.append(d, np.mean(d)) # average duration for last frame (see get_regressors.m)
        #    dur = np.append(dur, d)

        # from spm_get_ons.m
        #
        ons = np.array(ts)[which]
        #dur = ons[1:] - ons[:-1]
        #dur = np.append(dur, np.mean(dur)) # average duration for last frame (see get_regressors.m)
        u = HRRs[which,:]
        ton = np.round(ons*TR/dt).astype(int) + 33 # 32 bin offset
        toff = ton[1:]
        toff = np.append(toff, ton[-1] + T) # 1 s duration for last one, to match other between-block / level durations TODO more rigorous
        sf = np.zeros((k*T + 128, u.shape[1]))

        assert np.all(ton >= 0)
        assert np.all(ton < sf.shape[0])
        assert np.all(toff >= 0)
        assert np.all(toff < sf.shape[0])

        for j in range(len(ton)):
            sf[ton[j],:] += u[j,:]
            sf[toff[j],:] -= u[j,:]

        Xsf.append(sf) # for sanity checks

        sf = np.cumsum(sf, axis=0)
        sf = sf[0:k*T + 32]  # 32 bin offset

        # from spm_Volterra.m
        #
        X = np.zeros(sf.shape)
        for i in range(sf.shape[1]):
            x = sf[:,i]
            d = range(x.shape[0])
            x = np.convolve(x, bf)
            x = x[d]
            X[:,i] = x

        # from spm_fMRI_design.m
        #
        with h5py.File(filename, 'r') as f:
            fMRI_T = int(f['SPM']['xBF']['T'][0][0])
            fMRI_T0 = int(f['SPM']['xBF']['T0'][0][0])

        # resample regressors at acquisition times (32 bin offset)
        assert k == 283
        idx = np.array(range(k)) * fMRI_T + fMRI_T0 + 32
        X = X[idx - 1, :]

        Xx.append(X)
        r_id.append(np.array([s+1]*X.shape[0]))

    Xx = np.concatenate(Xx, axis=0)
    assert Xx.shape[0] == k * nruns
    assert Xx.shape[1] == HRRs.shape[1]

    Xsf = np.concatenate(Xsf, axis=0)

    r_id = np.concatenate(r_id, axis=0)

    return Xx, r_id, Xsf



# generate kernel from output of convolve_HRRs, after gen_subject_HRRs
# Ks = [nsamples x TRs x TRs]
#
def gen_subject_kernels(subj_id, HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_w):

    nsamples = len(HRRs)

    Ks = []

    for j in range(nsamples):
        
        Xx, r_id, sf = convolve_HRRs(HRRs[j], ts, run_id, block_ons_idx, block_offs_idx)
        Sigma_w = np.identity(Xx.shape[1]) * sigma_w # Sigma_p in Rasmussen, Eq. 2.4

        K = np.matmul(np.matmul(Xx, Sigma_w), np.transpose(Xx)) # K in Rasmussen, Eq. 2.12

        Ks.append(K)

    Ks = [K.reshape((1, K.shape[0], K.shape[1])) for K in Ks]
    Ks = np.concatenate(Ks, axis=0)

    return Ks, r_id, Xx, sf


# generate kernel from output of convolve_HRRs, after gen_subject_HRRs
# Kss = sigma_ws x [nsamples x TRs x TRs]
#
def gen_subject_kernels_multisigma(subj_id, HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_ws):

    # copy of gen_subject_kernels but for multiple sigma_w's

    nsamples = len(HRRs)

    Kss = []

    for sigma_w in sigma_ws:
        Ks = []

        for j in range(nsamples):
            Xx, r_id, sf = convolve_HRRs(HRRs[j], ts, run_id, block_ons_idx, block_offs_idx)
            Sigma_w = np.identity(Xx.shape[1]) * sigma_w # Sigma_p in Rasmussen, Eq. 2.4

            K = np.matmul(np.matmul(Xx, Sigma_w), np.transpose(Xx)) # K in Rasmussen, Eq. 2.12

            Ks.append(K)

        Ks = [K.reshape((1, K.shape[0], K.shape[1])) for K in Ks]
        Ks = np.concatenate(Ks, axis=0)

        Kss.append(Ks)

    return Kss, r_id, Xx, sf

# generate RDMs from output of gen_subject_HRRs
#
def gen_subject_RDMs(subj_id, theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, dist='correlation', agg='avg', glmodel=24, shuffle=False):

    assert len(theory_HRRs[0]) == len(sprite_HRRs[0])
    assert len(theory_HRRs[0]) == len(interaction_HRRs[0])
    assert len(theory_HRRs[0]) == len(termination_HRRs[0])
    assert len(theory_HRRs[0]) == len(novelty_HRRs[0])
    assert len(theory_HRRs[0]) == len(ts)
    assert len(theory_HRRs[0]) == len(run_id)
    assert len(theory_HRRs[0]) == len(sprite_HRRs[0])
    assert all([len(theory_HRRs[0]) == len(theory_HRRs[j]) for j in range(len(theory_HRRs))])
    assert all([len(sprite_HRRs[0]) == len(sprite_HRRs[j]) for j in range(len(sprite_HRRs))])
    assert all([len(interaction_HRRs[0]) == len(interaction_HRRs[j]) for j in range(len(interaction_HRRs))])
    assert all([len(termination_HRRs[0]) == len(termination_HRRs[j]) for j in range(len(termination_HRRs))])
    assert all([len(novelty_HRRs[0]) == len(novelty_HRRs[j]) for j in range(len(novelty_HRRs))])

    nsamples = len(theory_HRRs)

    # 
    # subset good runs only
    #
    which_run_ids = np.where(goodRuns[subj_id - 1])[0] + 1
    run_id_mask = np.isin(run_id, which_run_ids)
    print 'which_run_ids', which_run_ids
    print 'run_id_mask', run_id_mask

    SPM_nruns = len(which_run_ids)
    run_id = np.array(run_id)[run_id_mask]
    ts = np.array(ts)[run_id_mask]
    for j in range(nsamples):
        theory_HRRs[j] = np.array(theory_HRRs[j])[run_id_mask]
        sprite_HRRs[j] = np.array(sprite_HRRs[j])[run_id_mask]
        interaction_HRRs[j] = np.array(interaction_HRRs[j])[run_id_mask]
        termination_HRRs[j] = np.array(termination_HRRs[j])[run_id_mask]
        novelty_HRRs[j] = np.array(novelty_HRRs[j])[run_id_mask]

    #
    # first aggregate HRRs according to boxcars from beta series GLM
    #

    # aggregate for boxcars
    agg_theory_HRRs = [[] for _ in range(nsamples)] 
    agg_sprite_HRRs = [[] for _ in range(nsamples)] 
    agg_interaction_HRRs = [[] for _ in range(nsamples)]
    agg_termination_HRRs = [[] for _ in range(nsamples)] 
    agg_novelty_HRRs = [[] for _ in range(nsamples)] 
    agg_run_id = []
    agg_SPM_run_id = []
    beta_id = [] # boxcar/beta idx within run, before aggregation

    r = 1 # current run id
    onsets, durations = get_onsets_and_durs_from_beta_series_GLM(glmodel, subj_id, r)

    b = 0 # current boxcar index
    st = 0 # index of first theory for current boxcar
    for en in range(len(theory_HRRs[0])):

        print 'st', st, 'en', en, 'b', b, 'r', r, 'ts[st]', ts[st], 'ts[en]', ts[en], 'onsets[b]', onsets[b], 'durations[b]', durations[b], 'ts+dur', onsets[b] + durations[b]
        print 'run_id[en]', run_id[en], 'run_id[en+1]', run_id[en+1], 'ts[en+1]', ts[en+1], 'which_run_ids[r-1]', which_run_ids[r-1]
        assert ts[st] >= onsets[b] and ts[st] <= onsets[b] + durations[b]

        beta_id.append(b)

        # if we're at the last frame, 
        # or we're about to move to the next boxcar,
        # or we're about to move to the next run,
        # compute aggregate theory until now
        if en + 1 == len(theory_HRRs[0]) or run_id[en + 1] > run_id[en] or ts[en + 1] > onsets[b] + durations[b]:

            print '          end of boxcar!!! aggregate [', st, ',', en, ']; b =', b, ' r =', r
           
            for j in range(nsamples):
                theory_HRR = aggregate_HRRs(theory_HRRs[j], st, en + 1, agg)
                agg_theory_HRRs[j].append(theory_HRR)
                
                sprite_HRR = aggregate_HRRs(sprite_HRRs[j], st, en + 1, agg)
                agg_sprite_HRRs[j].append(sprite_HRR)

                interaction_HRR = aggregate_HRRs(interaction_HRRs[j], st, en + 1, agg)
                agg_interaction_HRRs[j].append(interaction_HRR)

                termination_HRR = aggregate_HRRs(termination_HRRs[j], st, en + 1, agg)
                agg_termination_HRRs[j].append(termination_HRR)

                novelty_HRR = aggregate_HRRs(novelty_HRRs[j], st, en + 1, agg)
                agg_novelty_HRRs[j].append(novelty_HRR)
                
            agg_SPM_run_id.append(r)
            agg_run_id.append(run_id[en])

            st = en + 1

            if en + 1 == len(theory_HRRs[0]):
                print '               ...last iter!'
                pass # last iteration

            elif run_id[en + 1] > run_id[en]:
                print '               ...next run!'

                # end of run => go to next one
                assert b + 1 == len(onsets)
                assert ts[en + 1] < ts[en]

                b = 0
                r += 1
                if r <= SPM_nruns:
                    onsets, durations = get_onsets_and_durs_from_beta_series_GLM(glmodel, subj_id, r)

            else:
                print '               ...next boxcar!'
                # go to next boxcar
                assert ts[en + 1] > onsets[b] + durations[b]
                assert run_id[en + 1] == run_id[en]
                assert run_id[en + 1] == which_run_ids[r - 1]
                assert b + 1 < len(onsets)

                b += 1

        else:
            assert ts[en] >= onsets[b] and ts[en] <= onsets[b] + durations[b]
            assert run_id[en] == which_run_ids[r - 1]
       
    assert b == len(onsets) - 1
    assert r == SPM_nruns
    assert len(agg_theory_HRRs[0]) == len(onsets) * SPM_nruns

    #
    # second, compute RDMs
    #

    n = len(agg_theory_HRRs[0])
    theory_RDMs = np.zeros((nsamples, n, n))
    sprite_RDMs = np.zeros((nsamples, n, n))
    interaction_RDMs = np.zeros((nsamples, n, n))
    termination_RDMs = np.zeros((nsamples, n, n))
    novelty_RDMs = np.zeros((nsamples, n, n))

    for j in range(nsamples):

        if dist == 'correlation':
            theory_RDM = 1 - np.corrcoef(agg_theory_HRRs[j])
            sprite_RDM = 1 - np.corrcoef(agg_sprite_HRRs[j])
            interaction_RDM = 1 - np.corrcoef(agg_interaction_HRRs[j])
            termination_RDM = 1 - np.corrcoef(agg_termination_HRRs[j])
            novelty_RDM = 1 - np.corrcoef(agg_novelty_HRRs[j])

        elif dist == 'cosine':
            theory_RDM = 1 - k.cosine_similarity(agg_theory_HRRs[j])
            sprite_RDM = 1 - k.cosine_similarity(agg_sprite_HRRs[j])
            interaction_RDM = 1 - k.cosine_similarity(agg_interaction_HRRs[j])
            termination_RDM = 1 - k.cosine_similarity(agg_termination_HRRs[j])
            novelty_RDM = 1 - k.cosine_similarity(agg_novelty_HRRs[j])

        elif dist == 'euclidean':
            theory_RDM = k.euclidean_distances(agg_theory_HRRs[j])
            sprite_RDM = k.euclidean_distances(agg_sprite_HRRs[j])
            interaction_RDM = k.euclidean_distances(agg_interaction_HRRs[j])
            termination_RDM = k.euclidean_distances(agg_termination_HRRs[j])
            novelty_RDM = k.euclidean_distances(agg_novelty_HRRs[j])

        else: 
            assert False, 'invalid distance metric'

        theory_RDMs[j,:,:] = theory_RDM
        sprite_RDMs[j,:,:] = sprite_RDM
        interaction_RDMs[j,:,:] = interaction_RDM
        termination_RDMs[j,:,:] = termination_RDM
        novelty_RDMs[j,:,:] = novelty_RDM

    theory_RDM = np.mean(theory_RDMs, axis=0)
    sprite_RDM = np.mean(sprite_RDMs, axis=0)
    interaction_RDM = np.mean(interaction_RDMs, axis=0)
    termination_RDM = np.mean(termination_RDMs, axis=0)
    novelty_RDM = np.mean(novelty_RDMs, axis=0)

    return theory_RDM, sprite_RDM, interaction_RDM, termination_RDM, novelty_RDM, theory_RDMs, sprite_RDMs, interaction_RDMs, termination_RDMs, novelty_RDMs, agg_theory_HRRs, agg_sprite_HRRs, agg_interaction_HRRs, agg_termination_HRRs, agg_novelty_HRRs, agg_SPM_run_id, beta_id, agg_run_id





def gen_and_save_subject_RDMs_batched(subj_id,  K=10, N=10, E=0.05, nsamples=100, batch_size=10, normalize=True, 
    dist='correlation', glmodel=24, agg='avg'):

    # generate HRRs and RDMs in batches, b/c of OOM (HRRs are too big)
    # batches is better than 1 by 1 b/c of overhead of querying mongo
    #
    RDM_filename = os.path.join(matDir, 'HRR_subject_RDM_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d_dist=%s_glmodel=%d_agg=%s_norm=%d.mat' % (
        subj_id, K, N, E, nsamples, dist, glmodel, agg, normalize))
    print 'filename', RDM_filename

    assert nsamples % batch_size == 0

    all_theory_RDMs = []
    all_sprite_RDMs = []
    all_interaction_RDMs = []
    all_termination_RDMs = []
    all_novelty_RDMs = []

    for batch in range(nsamples / batch_size):
        print 'BATCH ', batch

        theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, play_key, frame, block_ons_idx, block_offs_idx = gen_subject_HRRs(subj_id, K, N, E, batch_size)

        _, _, _, _, theory_RDMs, sprite_RDMs, interaction_RDMs, termination_RDMs, novelty_RDMs, agg_theory_HRRs, agg_sprite_HRRs, agg_interaction_HRRs, agg_termination_HRRs, agg_novelty_HRRs, agg_SPM_run_id, beta_id, agg_run_id = gen_subject_RDMs(subj_id, theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, dist, agg, glmodel)

        all_theory_RDMs.append(theory_RDMs)
        all_sprite_RDMs.append(sprite_RDMs)
        all_interaction_RDMs.append(interaction_RDMs)
        all_termination_RDMs.append(termination_RDMs)
        all_novelty_RDMs.append(novelty_RDMs)

    theory_RDMs = np.concatenate(all_theory_RDMs, axis=0)
    sprite_RDMs = np.concatenate(all_sprite_RDMs, axis=0)
    interaction_RDMs = np.concatenate(all_interaction_RDMs, axis=0)
    termination_RDMs = np.concatenate(all_termination_RDMs, axis=0)
    novelty_RDMs = np.concatenate(all_novelty_RDMs, axis=0)

    theory_RDM = np.mean(theory_RDMs, axis=0)
    sprite_RDM = np.mean(sprite_RDMs, axis=0)
    interaction_RDM = np.mean(interaction_RDMs, axis=0)
    termination_RDM = np.mean(termination_RDMs, axis=0)
    novelty_RDM = np.mean(novelty_RDMs, axis=0)

    # save last batch of HRRs, for sanity checks
    # ...or not (memory)
    #
    '''
    HRR_filename = os.path.join(matDir, 'HRR_subject_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d.mat' % (subj_id, K, N, E, nsamples))

    d = {
        'theory_HRRs': theory_HRRs,
        'sprite_HRRs': sprite_HRRs,
        'interaction_HRRs': interaction_HRRs,
        'termination_HRRs': termination_HRRs,
        'novelty_HRRs': novelty_HRRs,
        'ts': ts,
        'run_id': run_id,
        'play_key': play_key,
        'K': K,
        'N': N,
        'E': E,
        'nsamples': nsamples,
        'batch_size': batch_size,
        'subj_id': subj_id
    }

    scipy.io.savemat(HRR_filename, d)
    '''

    # save RDMs
    #
    d = {
        'theory_RDM': theory_RDM,
        'sprite_RDM': sprite_RDM,
        'interaction_RDM': interaction_RDM,
        'termination_RDM': termination_RDM,
        'novelty_RDM': novelty_RDM,
        #'theory_RDMs': theory_RDMs,  # -- too much memory
        #'sprite_RDMs': sprite_RDMs,
        #'interaction_RDMs': interaction_RDMs,
        #'termination_RDMs': termination_RDMs,
        #'novelty_RDMs': novelty_RDMs,
        'agg_theory_HRRs': agg_theory_HRRs,
        'agg_sprite_HRRs': agg_sprite_HRRs,
        'agg_interaction_HRRs': agg_interaction_HRRs,
        'agg_termination_HRRs': agg_termination_HRRs,
        'agg_novelty_HRRs': agg_novelty_HRRs,
        'ts': ts,
        'run_id': run_id,
        'beta_id': beta_id,
        'agg_SPM_run_id': agg_SPM_run_id, # SPM run id
        'agg_run_id': agg_run_id,  # behavioral run id
        'K': K,
        'N': N,
        'E': E,
        'dist': dist,
        'nsamples': nsamples,
        'normalize': normalize,
        'subj_id': subj_id,
        'glmodel': glmodel,
        'agg': agg
    }

    scipy.io.savemat(RDM_filename, d)


def gen_and_save_subject_kernels_batched(subj_id, K=10, N=10, E=0.05, nsamples=1, batch_size=1, normalize=True, concat=False, novelty=False):

    # copy of gen_and_save_subject_RDMs_batched but for kernels

    # generate HRRs and kernels in batches, b/c of OOM (HRRs are too big)
    # batches is better than 1 by 1 b/c of overhead of querying mongo
    #
    sigma_w = 1; # This is effectively a constant scaling factor of the kernel K, which gets canceled out in the posterior mean equation and gets absorbed in the noise variance (see equation 2.23 in Rasmussen's GP book)

    # REPRO: output name follows --approach-avoid (1: R1 approach/avoid kernels, Fig S4H; 0: main-paper cannon-repro kernels, Fig S2/S8)
    prefix = 'HRR_approach_avoid_subject_kernel' if APPROACH_AVOID else 'HRR_cannon_repro_subject_kernel'
    kernel_filename = os.path.join(matDir, prefix + '_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d_sigma_w=%.3f_norm=%d_concat=%d_novelty=%d.mat' % (subj_id, K, N, E, nsamples, sigma_w, normalize, concat, novelty))
    print 'filename', kernel_filename

    assert nsamples % batch_size == 0

    all_theory_kernels = []
    all_sprite_kernels = []
    all_interaction_kernels = []
    all_termination_kernels = []
    all_novelty_kernels = []

    for batch in range(nsamples / batch_size):
        print 'BATCH ', batch

        theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, play_key, frame, block_ons_idx, block_offs_idx = gen_subject_HRRs(subj_id, K, N, E, batch_size, normalize, concat, novelty)

        theory_kernels, r_id, theory_Xx, theory_sf = gen_subject_kernels(subj_id, theory_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_w)
        sprite_kernels, _, sprite_Xx, sprite_sf = gen_subject_kernels(subj_id, sprite_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_w)
        interaction_kernels, _, interaction_Xx, interaction_sf = gen_subject_kernels(subj_id, interaction_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_w)
        termination_kernels, _, termination_Xx, termination_sf = gen_subject_kernels(subj_id, termination_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_w)
        novelty_kernels, _, novelty_Xx, novelty_sf = gen_subject_kernels(subj_id, novelty_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_w)

        all_theory_kernels.append(theory_kernels)
        all_sprite_kernels.append(sprite_kernels)
        all_interaction_kernels.append(interaction_kernels)
        all_termination_kernels.append(termination_kernels)
        all_novelty_kernels.append(novelty_kernels)

    theory_kernels = np.concatenate(all_theory_kernels, axis=0)
    sprite_kernels = np.concatenate(all_sprite_kernels, axis=0)
    interaction_kernels = np.concatenate(all_interaction_kernels, axis=0)
    termination_kernels = np.concatenate(all_termination_kernels, axis=0)
    novelty_kernels = np.concatenate(all_novelty_kernels, axis=0)

    theory_kernel = np.mean(theory_kernels, axis=0)
    sprite_kernel = np.mean(sprite_kernels, axis=0)
    interaction_kernel = np.mean(interaction_kernels, axis=0)
    termination_kernel = np.mean(termination_kernels, axis=0)
    novelty_kernel = np.mean(novelty_kernels, axis=0)

    theory_kernel_std = np.std(theory_kernels, axis=0)
    sprite_kernel_std = np.std(sprite_kernels, axis=0)
    interaction_kernel_std = np.std(interaction_kernels, axis=0)
    termination_kernel_std = np.std(termination_kernels, axis=0)
    novelty_kernel_std = np.std(novelty_kernels, axis=0)

    # save last batch of HRRs, for sanity checks
    # ...or not (memory)
    #
    '''
    HRR_filename = os.path.join(matDir, 'HRR_subject_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d_for_ker.mat' % (subj_id, K, N, E, nsamples))

    d = {
        'theory_HRRs': theory_HRRs,
        'sprite_HRRs': sprite_HRRs,
        'interaction_HRRs': interaction_HRRs,
        'termination_HRRs': termination_HRRs,
        'novelty_HRRs': novelty_HRRs,
        'ts': ts,
        'run_id': run_id,
        'play_key': play_key,
        'K': K,
        'N': N,
        'E': E,
        'nsamples': nsamples,
        'batch_size': batch_size,
        'subj_id': subj_id
    }

    scipy.io.savemat(HRR_filename, d)
    '''

    # save kernels
    #
    d = {
        'theory_kernel': theory_kernel,
        'sprite_kernel': sprite_kernel,
        'interaction_kernel': interaction_kernel,
        'termination_kernel': termination_kernel,
        'novelty_kernel': novelty_kernel,
        'theory_kernel_std': theory_kernel_std,
        'sprite_kernel_std': sprite_kernel_std,
        'interaction_kernel_std': interaction_kernel_std,
        'termination_kernel_std': termination_kernel_std,
        'novelty_kernel_std': novelty_kernel_std,
        #'theory_kernels': theory_kernels, # -- too much memory
        #'sprite_kernels': sprite_kernels,
        #'interaction_kernels': interaction_kernels,
        #'termination_kernels': termination_kernels,
        #'novelty_kernels': novelty_kernels,
        'theory_Xx': theory_Xx,
        'sprite_Xx': sprite_Xx,
        'interaction_Xx': interaction_Xx,
        'termination_Xx': termination_Xx,
        'novelty_Xx': novelty_Xx,
        #'theory_sf': theory_sf, # -- too much memory
        #'sprite_sf': sprite_sf,
        #'interaction_sf': interaction_sf,
        #'termination_sf': termination_sf,
        #'novelty_sf': novelty_sf,
        'r_id': r_id,
        'ts': ts,
        'block_ons_idx': block_ons_idx,
        'block_offs_idx': block_offs_idx,
        'K': K,
        'N': N,
        'E': E,
        'normalize': normalize,
        'sigma_w': sigma_w,
        'nsamples': nsamples,
        'subj_id': subj_id,
    }

    scipy.io.savemat(kernel_filename, d)




def gen_and_save_subject_kernels_batched_multisigma(subj_id):

    # copy of gen_and_save_subject_kernels_batched but for multiple sigma_w's 
    # notice that this might not be necessary - sigma_w is a constant factor that gets absorbed in the noise variance (see equation 2.23 in the GP book)

    # generate HRRs and kernels in batches, b/c of OOM (HRRs are too big)
    # batches is better than 1 by 1 b/c of overhead of querying mongo
    #

    K = 10 
    N = 10
    E = 0.05
    nsamples = 100
    normalize = True

    sigma_ws = np.logspace(-10, 10) # grid search the parameter space

    batch_size = 10
    assert nsamples % batch_size == 0

    theory_kernel_aggregate = [None] * len(sigma_ws)
    sprite_kernel_aggregate = [None] * len(sigma_ws)
    interaction_kernel_aggregate = [None] * len(sigma_ws)
    termination_kernel_aggregate = [None] * len(sigma_ws)
    novelty_kernel_aggregate = [None] * len(sigma_ws)

    for batch in range(nsamples / batch_size):
        print 'BATCH ', batch

        # theory_HRRs = batch_size x TRs x HRR_dim
        theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, play_key, frame, block_ons_idx, block_offs_idx = gen_subject_HRRs(subj_id, K, N, E, batch_size, normalize)

        # theory_kernelss = sigma_ws x [batch_size x TRs x TRs]
        theory_kernelss, r_id, theory_Xx, theory_sf = gen_subject_kernels_multisigma(subj_id, theory_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_ws)
        sprite_kernelss, _, sprite_Xx, sprite_sf = gen_subject_kernels_multisigma(subj_id, sprite_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_ws)
        interaction_kernelss, _, interaction_Xx, interaction_sf = gen_subject_kernels_multisigma(subj_id, interaction_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_ws)
        termination_kernelss, _, termination_Xx, termination_sf = gen_subject_kernels_multisigma(subj_id, termination_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_ws)
        novelty_kernelss, _, novelty_Xx, novelty_sf = gen_subject_kernels_multisigma(subj_id, novelty_HRRs, ts, run_id, block_ons_idx, block_offs_idx, sigma_ws)

        # use online algorithm for computing mean and std kernels 
        assert len(theory_kernelss) == len(sigma_ws)
        assert len(sprite_kernelss) == len(sigma_ws)
        assert len(interaction_kernelss) == len(sigma_ws)
        assert len(termination_kernelss) == len(sigma_ws)
        assert len(novelty_kernelss) == len(sigma_ws)
        # compute separate aggregate for each sigma_w
        for i in range(len(sigma_ws)):
            assert len(theory_kernelss[i]) == batch_size
            assert len(sprite_kernelss[i]) == batch_size
            assert len(interaction_kernelss[i]) == batch_size
            assert len(termination_kernelss[i]) == batch_size
            assert len(novelty_kernelss[i]) == batch_size
            # update aggregate for each sample in the batch
            for j in range(batch_size):
                theory_kernel_aggregate[i] = Welford_update(theory_kernel_aggregate[i], theory_kernelss[i][j])
                sprite_kernel_aggregate[i] = Welford_update(sprite_kernel_aggregate[i], sprite_kernelss[i][j])
                interaction_kernel_aggregate[i] = Welford_update(interaction_kernel_aggregate[i], interaction_kernelss[i][j])
                termination_kernel_aggregate[i] = Welford_update(termination_kernel_aggregate[i], termination_kernelss[i][j])
                novelty_kernel_aggregate[i] = Welford_update(novelty_kernel_aggregate[i], novelty_kernelss[i][j])

    # save kernels separately for each sigma_w
    #
    for i in range(len(sigma_ws)):
        sigma_w = sigma_ws[i]

        theory_kernel, theory_kernel_std = Welford_finalize(theory_kernel_aggregate[i])
        sprite_kernel, sprite_kernel_std = Welford_finalize(sprite_kernel_aggregate[i])
        interaction_kernel, interaction_kernel_std = Welford_finalize(interaction_kernel_aggregate[i])
        termination_kernel, termination_kernel_std = Welford_finalize(termination_kernel_aggregate[i])
        novelty_kernel, novelty_kernel_std = Welford_finalize(novelty_kernel_aggregate[i])

        kernel_filename = os.path.join(matDir, 'HRR_subject_kernel_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d_sigma_w=%.3e_norm=%d.mat' % (subj_id, K, N, E, nsamples, sigma_w, normalize))

        d = {
            #'theory_HRRs': theory_HRRs, # -- too much memory
            #'sprite_HRRs': sprite_HRRs,
            #'interaction_HRRs': interaction_HRRs,
            #'termination_HRRs': termination_HRRs,
            #'novelty_HRRs': novelty_HRRs,
            'theory_kernel': theory_kernel,
            'sprite_kernel': sprite_kernel,
            'interaction_kernel': interaction_kernel,
            'termination_kernel': termination_kernel,
            'novelty_kernel': novelty_kernel,
            'theory_kernel_std': theory_kernel_std,
            'sprite_kernel_std': sprite_kernel_std,
            'interaction_kernel_std': interaction_kernel_std,
            'termination_kernel_std': termination_kernel_std,
            'novelty_kernel_std': novelty_kernel_std,
            #'theory_kernels': theory_kernels, # -- too much memory
            #'sprite_kernels': sprite_kernels,
            #'interaction_kernels': interaction_kernels,
            #'termination_kernels': termination_kernels,
            #'novelty_kernels': novelty_kernels,
            'theory_Xx': theory_Xx,
            'sprite_Xx': sprite_Xx,
            'interaction_Xx': interaction_Xx,
            'termination_Xx': termination_Xx,
            'novelty_Xx': novelty_Xx,
            #'theory_sf': theory_sf, # -- too much memory
            #'sprite_sf': sprite_sf,
            #'interaction_sf': interaction_sf,
            #'termination_sf': termination_sf,
            #'novelty_sf': novelty_sf,
            'r_id': r_id,
            'ts': ts,
            'block_ons_idx': block_ons_idx,
            'block_offs_idx': block_offs_idx,
            'K': K,
            'N': N,
            'E': E,
            'normalize': normalize,
            'sigma_w': sigma_w,
            'nsamples': nsamples,
            'subj_id': subj_id,
        }

        scipy.io.savemat(kernel_filename, d)




def gen_and_save_subject_unique_HRRs(subj_id, K=10, N=10, E=0.05, nsamples=1, normalize=True):

    # copy of gen_and_save_subject_kernels_batched but for unique HRRs

    # generate HRRs for each unique theory only, assign unique ID to each theory,
    # and pass to MATLAB to modify theory sequence and recompute kernels easily in the same loop as fittitg the GP, for decoding
    #
    HRR_filename = os.path.join(matDir, 'unique_HRR_subject_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d_norm=%d.mat' % (subj_id, K, N, E, nsamples, normalize))
    theories_filename = os.path.join(theoriesDir, 'unique_theories_subject_subj=%s_K=%d_N=%d_E=%.3f_nsamples=%d_norm=%d.pickle' % (subj_id, K, N, E, nsamples, normalize))
    print 'filenames', HRR_filename, theories_filename

    theory_id_seq, gameString_to_id, gameStrings, theories, theory_HRRs, sprite_HRRs, interaction_HRRs, termination_HRRs, novelty_HRRs, ts, run_id, play_key, frame, block_ons_idx, block_offs_idx, game_names = gen_subject_unique_HRRs(subj_id, K, N, E, nsamples, normalize)

    # save unique HRRs and theory sequence
    #
    with open(theories_filename, 'wb') as f:
        cloudpickle.dump(theories, f)

    d = {
        'theory_id_seq': theory_id_seq,
        'unique_theories_filename': theories_filename,
        'gameStrings': gameStrings,
        'theory_HRRs': theory_HRRs,
        'sprite_HRRs': sprite_HRRs,
        'interaction_HRRs': interaction_HRRs,
        'termination_HRRs': termination_HRRs,
        'novelty_HRRs': novelty_HRRs,
        'ts': ts,
        'run_id': run_id,
        'play_key': play_key,
        'K': K,
        'N': N,
        'E': E,
        'normalize': normalize,
        'block_ons_idx': block_ons_idx,
        'block_offs_idx': block_offs_idx,
        'nsamples': nsamples,
        'game_names': game_names,
        'subj_id': subj_id
    }

    scipy.io.savemat(HRR_filename, d)




if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--subj-id', required=True)
    parser.add_argument('--K', default=10, help='the maximum number of terms to be combined')
    parser.add_argument('--N', default=10, help='the number of atomic values in the language')
    parser.add_argument('--E', default=0.05, help='the probability of error')
    parser.add_argument('--nsamples', default=100, help='number of HRR samples; must be a multiple of batch_size')
    parser.add_argument('--batch-size', default=10, help='batch size')
    parser.add_argument('--normalize', default=1, help='whether/how to normalize the HRRs (0 = no, 2 = Z score, 1 = unit vector')
    parser.add_argument('--type', default='kernel')
    parser.add_argument('--concat', type=int, default=False, help='whether to concatenate the sprite, interaction, and termination HRRs instead of adding them')
    parser.add_argument('--novelty', type=int, default=True, help='whether to include the novelty terminations in the termination HRR')
    parser.add_argument('--dist', default='correlation')
    parser.add_argument('--glmodel', default=24)
    parser.add_argument('--agg', default='avg')
    parser.add_argument('--approach-avoid', type=int, default=1, help='REPRO: 1 = approach/avoid sprite HRRs (R1, HRR_approach_avoid_subject_kernel_*), 0 = full sprite HRRs (HRR_cannon_repro_subject_kernel_*)')

    config = parser.parse_args()
    print(config)

    subj_id = int(config.subj_id)
    K = int(config.K)
    N = int(config.N)
    E = float(config.E)
    nsamples = int(config.nsamples)
    batch_size = int(config.batch_size)
    normalize = int(config.normalize)
    concat = bool(config.concat)
    novelty = bool(config.novelty)
    dist = config.dist
    glmodel = int(config.glmodel)
    agg = config.agg
    APPROACH_AVOID = bool(config.approach_avoid)

    if config.type == 'RDM':
        gen_and_save_subject_RDMs_batched(subj_id, K, N, E, nsamples, batch_size, normalize, dist, glmodel, agg)
    elif config.type == 'kernel':
        gen_and_save_subject_kernels_batched(subj_id, K, N, E, nsamples, batch_size, normalize, concat, novelty)
    elif config.type == 'unique':
        gen_and_save_subject_unique_HRRs(subj_id, K, N, E, nsamples, normalize)
    #gen_and_save_subject_kernels_batched_multisigma(subj_id)

    print 'Done'
