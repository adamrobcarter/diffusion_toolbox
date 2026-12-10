import numpy as np
import common
import pandas

file_base = 'eleanorsmall024'

if __name__ == '__main__':
    
    df = pandas.read_pickle(f'raw_data/eleanor/{file_base}/trajs_section.pkl')
    particles = df.to_numpy(dtype=np.float32)

    print(particles.shape)

    pixel_size = 0.288
    particles[:, [0, 1]] *= pixel_size
    # particles[:, 2] /= 40

    num_timesteps = int(particles[:, 2].max()) + 1
    window_size_x = particles[:, 1].max()
    window_size_y = particles[:, 0].max()
    print(particles[:, 1].min(), particles[:, 1].max(), particles[:, 0].min(), particles[:, 0].max())

    EDGE_CROP = 4
    particles = common.crop_particles(particles, window_size_y-EDGE_CROP, window_size_x-EDGE_CROP, EDGE_CROP, EDGE_CROP)

    metadata = dict(
        time_step = 0.25,
        # pack_frac_given = 0.342,
        particle_diameter = 2.01,
    )


    common.save_trajs(
        f'{file_base}short',
        particles = particles,
        particles_labels = ['y', 'x', 't', 'id'],
        **metadata
    )
    common.save_particles(
        f'{file_base}short',
        particles = particles[:, [0, 1, 2]],
        particles_labels = ['y', 'x', 't'],
        **metadata
    )

    end_timestep = num_timesteps // 8
    particles = particles[particles[:, 2] < end_timestep, :]

    common.save_trajs(
        f'{file_base}short_div8',
        particles = particles,
        particles_labels = ['y', 'x', 't', 'id'],
        **metadata
    )
    common.save_particles(
        f'{file_base}short_div8',
        particles = particles[:, [0, 1, 2]],
        particles_labels = ['y', 'x', 't'],
        **metadata
    )



    df = pandas.read_pickle(f'raw_data/eleanor/{file_base}/trajs_downsampled.pkl')
    particles = df.to_numpy(dtype=np.float32)

    print(particles.shape)

    pixel_size = 0.288
    particles[:, [0, 1]] *= pixel_size
    particles[:, 2] /= 40

    num_timesteps = int(particles[:, 2].max()) + 1
    window_size_x = particles[:, 1].max()
    window_size_y = particles[:, 0].max()
    print(particles[:, 1].min(), particles[:, 1].max(), particles[:, 0].min(), particles[:, 0].max())

    EDGE_CROP = 4
    particles = common.crop_particles(particles, window_size_y-EDGE_CROP, window_size_x-EDGE_CROP, EDGE_CROP, EDGE_CROP)

    metadata = dict(
        time_step = 10,
        # pack_frac_given = 0.342,
        particle_diameter = 2.01,
    )

    common.save_trajs(
        f'{file_base}long',
        particles = particles,
        particles_labels = ['y', 'x', 't', 'id'],
        **metadata
    )
    common.save_particles(
        f'{file_base}long',
        particles = particles[:, [0, 1, 2]],
        particles_labels = ['y', 'x', 't'],
        **metadata
    )

    end_timestep = num_timesteps // 8
    particles = particles[particles[:, 2] < end_timestep, :]

    common.save_trajs(
        f'{file_base}long_div8',
        particles = particles,
        particles_labels = ['y', 'x', 't', 'id'],
        **metadata
    )
    common.save_particles(
        f'{file_base}long_div8',
        particles = particles[:, [0, 1, 2]],
        particles_labels = ['y', 'x', 't'],
        **metadata
    )