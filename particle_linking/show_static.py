import common
# import preprocessing.stack_movie
# import particle_detection.show_movie
import numpy as np
import matplotlib.pyplot as plt
import tqdm
import matplotlib.cm

MAX_TIME = 100000
# CROP = 150

AT_TIME = 900 
# 200 or 400 best so far for 43.0.2
# 300 not too bad for 56.0.1
# 300, 500, 700 good for 45.0.2. 400, 600 maybe shows the most lateral dispersion
# for 43.0.1, 100 is bad but the best so far
TIME_OFFSET = 4 # don't plot this many frames of trajectory before the current point, to make the particle position clearer

def go(file, destination_trajs, destination_positions, destination_intensities, at_time=AT_TIME, dotted_left=None, dotted_right=None, crop_size=None, crop_start=None):

    fig, ax = plt.subplots(1, 1, figsize=(5, 5))

    try:
        data_stack = common.load(f'preprocessing/data/stack_{file}.npz')
        stack      = data_stack['stack']
        pixel_size = data_stack['pixel_size']
        found_stack = True


    except FileNotFoundError:
        found_stack = False

    data_particles = common.load(f'particle_linking/data/trajs_{file}.npz')
    particles = data_particles['particles']
    
    # def add_outlines(timestep, ax):
    #     particle_detection.show.add_particle_outlines(ax, pixel_size, particles, radius, timestep)
    
    if found_stack:
        # crop
        # if CROP:
        #     stack = stack[:, int(X_START//pixel_size):int(X_START//pixel_size+CROP//pixel_size), int(Y_START//pixel_size):int(Y_START//pixel_size+CROP//pixel_size)]

        # stack = stack - stack.mean(axis=0) # remove space background
        # this should surely use show_single_frame or something?
        cmap = matplotlib.cm.Greys
        if 'faxtor' in file:
            cmap = matplotlib.cm.Greys_r
        
        frame = stack[at_time, :, :]
        print('frame shape', frame.shape)
        # ax.imshow(frame, cmap=cmap, interpolation='none', vmin=vmin, vmax=vmax, extent=(0, window_size_x, 0, window_size_y))
        X, Y = np.meshgrid(np.linspace(0, frame.shape[0], frame.shape[1])*pixel_size, np.linspace(0, frame.shape[1], frame.shape[1])*pixel_size, indexing='ij')
        # X, Y = np.meshgrid(np.arange(0, window_size_x, pixel_size), np.arange(0, window_size_y, pixel_size), indexing='ij')
        ax.pcolormesh(X, Y, frame, cmap=cmap,
                      vmin=np.quantile(frame, 0.01), vmax=np.quantile(frame, 0.99),
                      shading='nearest')
        
        # ax.imshow(stack[0, :, :], cmap=matplotlib.cm.Greys)

    if destination_intensities:
        common.save_fig(fig, destination_intensities, only_plot=True)

    circles = []

    time_column = 2
    id_column = 3

    # find particles in view
    ids = []
    for row_i in tqdm.trange(particles.shape[0]):
        row = particles[row_i, :]
        if row[time_column] == at_time:
            # if X_START*pixel_size < row[0] < (X_START+CROP)*pixel_size:
            #     if Y_START*pixel_size < row[1] < (Y_START+CROP)*pixel_size:
                    ids.append(row[id_column])

                    s = ax.scatter(row[1], row[0], edgecolors='red', facecolors='none', s=1500)

                    circles.append(s)

    if destination_positions:
        common.save_fig(fig, destination_positions, only_plot=True)

    for s in circles:
        s.remove()

    print('xmax ymax', particles[:, 0].max(), particles[:, 1].max())

    # find trajs
    for id in tqdm.tqdm(ids):
        particles_this_id = particles[particles[:, id_column] == id, :]
        particles_this_time = particles_this_id[particles_this_id[:, time_column] < at_time-TIME_OFFSET, :]
        x = particles_this_time[:, 0]# - X_START
        y = particles_this_time[:, 1]# - Y_START

        ax.plot(x, y, linewidth=0.7)

        # to do the dotted thing we need to plot stepwise
        # unless we want to identify the crossings
        # for i in range(1, len(x)):
        #     solid = True
        #     if dotted_left is not None and x[i] < dotted_left:
        #         solid = False
        #     if dotted_right is not None and x[i] > dotted_right:
        #         solid = False
        #     if solid:
        #         ax.plot(x[i-1:i], y[i-1:i], linewidth=0.7)
        #     else:
        #         ax.plot(x[i-1:i], y[i-1:i], linewidth=0.7, color='white', linestyle='dotted')


    if crop_size is not None:
        ax.set_xlim(crop_start[0], crop_start[0] + crop_size[0])
        ax.set_ylim(crop_start[1], crop_start[1] + crop_size[1])
    ax.set_aspect('equal')
    print('xlim', ax.get_xlim(), 'ylim', ax.get_ylim())

    if 'window_size_x' not in data_particles:
        print(particles[:, 0].min(), particles[:, 0].max())
        print(particles[:, 1].min(), particles[:, 1].max())
        ax.set_xlim(particles[:, 0].min(), particles[:, 0].max())
        ax.set_ylim(particles[:, 1].min(), particles[:, 1].max())
        
    common.add_scale_bar(ax)

    common.save_fig(fig, destination_trajs, only_plot=True, dpi=300)

if __name__ == '__main__':
    for file in common.files_from_argv('particle_linking/data', 'trajs_'):
        destination = f'particle_linking/figures_png/linked_static_{file}.png'
        go(
            file,
            f'particle_linking/figures_png/static_linked_{file}.png',
            None,
            # f'particle_linking/figures_png/static_positi_{file}.png',
            None,
            # f'particle_linking/figures_png/static_intens_{file}.png',
        )