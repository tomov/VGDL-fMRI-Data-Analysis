"""DDQN layer-extraction start check: build py_vgdl's DQNAgent (used by fmri_agentReplay.py --agent-name=DQN to
dump layer activations + frames) and load the 25M-step RC_RL weights for vgfmri3_chase (TOMOV2023_DDQN_WEIGHTS_DIR)."""
from __future__ import print_function
import os
import vgdl.core
from vgdl.dqn_agent import DQNAgent
assert os.path.isdir(os.environ.get('TOMOV2023_DDQN_WEIGHTS_DIR', '')), 'set TOMOV2023_DDQN_WEIGHTS_DIR'
w = os.environ['TOMOV2023_WORK_DIR']
a = DQNAgent('vgfmri3_chase', (vgdl.core.render_screensize[0], vgdl.core.render_screensize[1], 3), task_ID='smoke',
             make_videos=False, movie_names=[], videos_dir=os.path.join(w, 'VGDL', 'videos', 'smoke'),
             images_dir=os.path.join(w, 'VGDL', 'images', 'smoke'))
n = sum(p.numel() for p in a.policy_net.parameters())
print('DQNAgent loaded', a.model_path, 'params', n)
print('RESULT PASS')
