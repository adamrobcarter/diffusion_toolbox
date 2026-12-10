import common
import matplotlib.pyplot as plt
import matplotlib.cm
import numpy as np
import tqdm
import preprocessing.stack_movie
#import scattering_functions

REMOVE_BKG = False
SHOW_AS_HOLLOW = True

def find_color(row, bhwindow=False, window_size_x=None, window_size_y=None, channel=None):
    """
    not used if particle_color param is given
    """
    if row.size == 4:
        c = matplotlib.cm.tab20(int(row[3]%20))
    else:
        if channel == 'red':
            c = 'grey' # was white
        elif channel == 'green':
            c = 'red'
        else:
            c = 'black'

    if bhwindow:
        alpha = scattering_functions.blackman_harris_window(window_size_x, window_size_y, row[0], row[1])
    else:
        alpha = 1

    return c, alpha

def add_particle_outlines(ax, particles, data, timestep, particle_diameter, channel=None, outline=True,
                          window_size_x=None, window_size_y=None, bhwindow=False, color=None):
    """
    :param window_size_x: only used for coloring if bhwdindow is True
    :param window_size_y: only used for coloring if bhwdindow is True
    :param bhwindow: if True, use a blackman-harris window to fade out the outlines at the edges of the image
    """

    assert particles.size

    time_column = common.get_particles_column('t', data)
    x_column = common.get_particles_column('x', data)
    y_column = common.get_particles_column('y', data)

    particles_at_t = particles[:, time_column] == timestep
    # print(particles_at_t.sum())
    if particles_at_t.sum() == 0:
        raise Exception(f'No particles found at timestep {timestep}')
    # assert particles_at_t.sum() > 0

    x = particles[particles_at_t, x_column]
    y = particles[particles_at_t, y_column]
    print(f'adding {x.size} particle outlines')

    # assert np.all(x <= window_size_x), f'max x = {x.max()}, window_size_x = {window_size_x}'
    # assert np.all(x >= 0),             f'min x = {x.min()}'
    # assert np.all(y <= window_size_y), f'max y = {y.max()}, window_size_y = {window_size_y}'
    # assert np.all(y >= 0),             f'min y = {y.min()}'
    print('assertions removed')

    # x = window_size_x - x
    # i think this probably happens because when we plot the image the origin is bottom left
    # but when trackpy does the positions it's top left, or something

    radius = particle_diameter / 2

    alpha_mult = 1
    if not color:
        color, alpha = find_color(particles[particles_at_t, :][0, :], bhwindow=bhwindow, window_size_x=window_size_x, window_size_y=window_size_y, channel=channel)
    else:
        alpha = 1
    # cross = False
    # if cross:
    #     pass

    if outline:
        circles = [plt.Circle((x[i], y[i]), edgecolor=color, facecolor='none', radius=radius*2, linewidth=0.4, alpha=alpha*alpha_mult) for i in range(particles_at_t.sum())]
        assert len(circles)
        c = matplotlib.collections.PatchCollection(circles, match_original=True)
    else:
        circles = [plt.Circle((x[i], y[i]), facecolor=color, radius=radius, alpha=alpha*alpha_mult) for i in range(particles_at_t.sum())]
        assert len(circles)
        c = matplotlib.collections.PatchCollection(circles, match_original=True)

    ax.add_collection(c)

def add_particle_tracks(ax, particles, timestep, dimension, min_track_length=0):
    assert particles.size
    assert particles.size < 1e8, 'trying to plot tracks for this big a dataset is foolish'


    # before_t = particles[:, dimension] <= timestep
    
    # if before_t.sum() == 0:
    #     raise Exception(f'No particles found at timestep {timestep}')
    
    time_column = dimension
    id_column = dimension + 1

    total_length = 0

    for i, id in enumerate(np.unique(particles[:, id_column])):
    # for i, id in enumerate(tqdm.tqdm(np.unique(particles[:, dimension + 1]))):

        particles_this_id = particles[particles[:, id_column] == id, :]

        if particles_this_id.shape[0] < min_track_length:
            continue

        particles_this_time = particles_this_id[particles_this_id[:, time_column] <= timestep, :]
        x = particles_this_time[:, 0]# - X_START
        # x = window_size_x - particles_this_time[:, 0]# - X_START
        ## ^^^^^^^^^^^^^^ this again si because trackpy uses top left as origin
        # not bottom left, really you should correct that in the particle detection
        y = particles_this_time[:, 1]# - Y_START

        total_length += x.size

        ax.plot(x, y, linewidth=2, zorder=1) # zorder was -1 (so we're behind the lines if we plot them)
        # ax.plot(x, 1024 - y) # please don't ask me
        # might that 

        # if i > 500:
        #     break
    print('added tracks of total length', total_length, 'for', np.unique(particles[:, id_column]).size, 'particles')
    

def go(file, ax, fig, bhwindow=False, show_as_hollow=SHOW_AS_HOLLOW, scale_bar=True, xlim=None, ylim=None,
       particle_color=None, scale_bar_color='black'):
    """
    :param fig: needed to we can resize it to fit the shape of the image.
        if you don't want the fig size changed, pass None
    """


    filename_particles = file
    if file.endswith('_first'):
        filename_particles = file.split('_first')[0]

    data_particles = common.load(f'particle_detection/data/particles_{filename_particles}.npz')
    particles = data_particles['particles']
    radius    = data_particles.get('radius', np.zeros(particles.shape[0]))
    time_step = data_particles['time_step']
    channel   = data_particles.get('channel')

    if xlim is None:
        xlim = (0, data_particles['window_size_x'])
    if ylim is None:
        ylim = (0, data_particles['window_size_y'])
    ax.set_xlim(*xlim) # need to be done before the scale bar
    ax.set_ylim(*ylim)

    try:
        data_stack = common.load(f'preprocessing/data/stack_{file}.npz')
        stack      = data_stack['stack']
        pixel_size = data_stack['pixel_size']
            
            # crop
            # stack = stack[:, X_START:X_START+CROP, Y_START:Y_START+CROP]
            # stack = stack[:, :500, :500]
        if REMOVE_BKG:
            print('removing background')
            stack = stack - stack.mean(axis=0) # remove space background
            # stack = np.interp(stack, (stack.min(), stack.max()), (0, 1)) # convert to 0->1 range
        no_stack = False

    except FileNotFoundError:
        no_stack = True
        num_timesteps = int(particles[:, 2].max() - 1)
            # stack = np.zeros((num_timesteps, 320, 320)) # this is very silly
        pixel_size = 1
        print()

        # particles = particles[:, [1, 0, 2]] # DON'T ASK ME WHY


    def add_outlines(timestep, ax):
        add_particle_outlines(ax, particles, data_particles, timestep, particle_diameter=data_particles.get('particle_diameter', 3),
                                  channel=channel, outline=show_as_hollow, window_size_x=data_particles['window_size_x'], window_size_y=data_particles['window_size_y'],
                                  bhwindow=bhwindow, color=particle_color)

    figsize = 4 * np.array([data_particles['window_size_x'], data_particles['window_size_y']]) / data_particles['window_size_x']
        # figsize=None

    if fig is not None:
        fig.set_size_inches(*figsize)
        # ax.set_xlim(particles[:, 0].min(), particles[:, 0].max())
        # ax.set_ylim(particles[:, 1].min(), particles[:, 1].max())
    # if 'unwrap' in file:
    #     ax.set_xlim(-data_particles['window_size_x'], 2*data_particles['window_size_x'])
    #     ax.set_ylim(-data_particles['window_size_y'], 2*data_particles['window_size_y'])
    # else:
    #     ax.set_xlim(0, data_particles['window_size_x'])
    #     ax.set_ylim(0, data_particles['window_size_y'])
    # any ylim here is overridden later
        

        # print(frame.shape)
        # frame = frame.transpose([1, 0])
        # print(frame.shape)
    if not no_stack:
        frame = stack[0, :, :][::-1, :]
        print('^^^^^^ ahhh why is this here')

        preprocessing.stack_movie.show_single_frame(file, ax=ax, frame=frame, pixel_size=pixel_size,
                                                        window_size_x=data_particles['window_size_x'], window_size_y=data_particles['window_size_y'],
                                                        hide_scale_bar=not scale_bar)
    else:
        # need to add the scale bar potentially
        if scale_bar:
            common.add_scale_bar(ax, color=scale_bar_color)

    add_outlines(0, ax)

if __name__ == '__main__':
    for file in common.files_from_argv('preprocessing/data', 'stack_'):

        fig, ax = plt.subplots(1, 1)

        go(file, ax, fig)

        common.save_fig(fig, f'particle_detection/figures_png/frame1_{file}.png', dpi=300, only_plot=True)
