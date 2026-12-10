import common
import numpy as np
import tqdm

def go(file):

    data = common.load(f'particle_detection/data/particles_{file}.npz')
    particles = data['particles']
    particle_diameter = data['particle_diameter']
    time_column = common.get_particles_column('t', data)
    id_column = common.get_particles_column('id', data)
    x_column = common.get_particles_column('x', data)
    y_column = common.get_particles_column('y', data)

    bin_edges = np.linspace(particle_diameter, 2*particle_diameter, num=100)
    counts = np.zeros(bin_edges.size-1)
    total_n = 0

    # sort by time:
    particles = particles[particles[:, time_column].argsort()]
    num_timesteps_to_do = int(particles[:, time_column].max()) + 1
    # num_timesteps_to_do = 100
    for timestep in tqdm.trange(num_timesteps_to_do):
        mask = particles[:, time_column] == timestep
        distances = np.sqrt(particles[mask, x_column]**2 + particles[mask, y_column]**2)

        n, _ = np.histogram(distances, bins=bin_edges)
        counts += n
        total_n += mask.sum()
    
        print()
        for i in range(min(counts.size, 10)):
            epsilon = bin_edges[i]/(particle_diameter/2) - 2
            print(f'e < {epsilon:.3f}: {np.sum(counts[:i])/total_n:.6%} +- {np.sqrt(np.sum(counts[:i]))/total_n:.6%}')

for file in common.files_from_argv('particle_detection/data', 'particles_'):
    go(file)

# python -m particle_detection.separation ld_nbody_flat_0.1_singlewall_L2560_t1h_1s_dt125