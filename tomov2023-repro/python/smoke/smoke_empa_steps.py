"""EMPA start check: generative play (as fmri_agentPlay.py) of vgfmri3_chase level 0 for a few steps.
Game text from ddqn/rc_rl/fmri_all_games (same games as OpenNeuro ds004323 games/; fMRI runs read them from Mongo)."""
from __future__ import print_function
import os, sys, time
from vgdl.EMPA import Agent
from vgdl.environment import Environment
from vgdl.hyperparameters import hyperparameter_sets

steps = int(sys.argv[1]) if len(sys.argv) > 1 else 20
gdir = os.path.join(os.environ['TOMOV2023_PY'], 'ddqn', 'rc_rl', 'fmri_all_games')
game = 'vgfmri3_chase'
game_str = open(os.path.join(gdir, game + '.txt')).read()
level_str = open(os.path.join(gdir, game + '_lvl0.txt')).read()
t0 = time.time()
agent = Agent('full', game, hyperparameter_sets=hyperparameter_sets, hyperparameter_index='short-term',
              metacontroller_index=0, IW_k=1, extra_atom_allowed=True, task_ID='smoke')
env = Environment(game, agent, task_ID='smoke', produce_printout=False)
res = env.playCurriculum(level_game_pairs=[(game_str, level_str, 'smoke_empa', True, 1)],
                         make_movie=False, heatmap=False, steps_per_level=steps)
print('EMPA played %d step budget in %.1f s; result type %s' % (steps, time.time() - t0, type(res).__name__))
print('RESULT PASS')
