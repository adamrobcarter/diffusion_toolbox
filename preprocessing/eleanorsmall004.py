import numpy as np
import common
import pandas

if __name__ == '__main__':
    df = pandas.read_pickle('raw_data/eleanor/260311-1.pkl')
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
        time_step = 0.5,
        # pack_frac_given = 0.342,
        particle_diameter = 2.01,
    )

    common.save_trajs(
        'eleanorsmall004',
        particles = particles,
        particles_labels = ['y', 'x', 't', 'id'],
        **metadata
    )
    common.save_particles(
        'eleanorsmall004',
        particles = particles[:, [0, 1, 2]],
        particles_labels = ['y', 'x', 't'],
        **metadata
    )

    end_timestep = num_timesteps // 8
    particles = particles[particles[:, 2] < end_timestep, :]

    common.save_trajs(
        'eleanorsmall004_div8',
        particles = particles,
        particles_labels = ['y', 'x', 't', 'id'],
        **metadata
    )
    common.save_particles(
        'eleanorsmall004_div8',
        particles = particles[:, [0, 1, 2]],
        particles_labels = ['y', 'x', 't'],
        **metadata
    )



"""
python pickle file of a pandas DataFrame

columns: 'y', 'x', 'frame', 'particle'
y and x are coordinates in pixels. to convert to um use 0.288(+/-0.003)um/px
frame is the time in frames. to convert to s use 2fps
particle is an integer ID label assigned to distinct trajectories

particles are 1.9um diameter
I get a packing fraction of 0.040 and a short-time self diffusion coefficient of 0.142um2/s

My reference for this experiment is 260311/1
    """