import common
import numpy as np

for file in common.files_from_argv('particle_linking/data', 'trajs_'):
    data = common.load(f'particle_linking/data/trajs_{file}.npz')
    particles = data['particles']

    # we want particles sorted by time
    time_column = common.get_particles_column('t', data)
    particles = particles[particles[:, time_column].argsort()]

    drift_at_time = np.full(particles[:, time_column].max() + 1, np.nan)

    i = 0
    while i < particles.shape[0]:
        