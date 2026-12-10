import numpy as np
import common
import sys
import particle_detection.show
import preprocessing.stack_movie
import typing

CROP = None
HIGHLIGHTS = True
FORCE_FPS = 10

def go(file, infile=None, outfile=None, crop=False, every_nth_frame=None,
       output_type : typing.Literal['movie', 'frames'] = 'movie',
       dpi=300, tracks=False, highlights=False, show_blobs_too=False,
       particle_color='red', outline=True, min_track_length=0,
        **kwargs):
        """
        :param output_type: 'movie' will produce a gif, 'frames' saves each frame of the movie to a separate .png
        :param tracks: True will plot the history of the trajectory not just the current position
        :param crop: ((x_start, x_end), (y_start, y_end)) in pixels to crop the stack to a smaller region. If None, no cropping is done.
             it's annoying that this is in pixels not um, but life was not meant to be easy
        
        annotation_color should be in kwargs if needed
        """
        
        if not infile:
            infile = f'particle_detection/data/particles_{file}.npz'
        assert outfile
        
        if 'trajs' in infile and tracks == False:
            print('WARNING the colours seem to be messed up when tracks=False')

        data_particles = common.load(infile)
        particles = data_particles['particles']
        # particles = particles[:, [1, 0, 2]] # DON'T ASK ME WHY

        print('particles max', particles[:, 0].max(), particles[:, 0].min())
        print('particles max', particles[:, 1].max(), particles[:, 1].min())
        
        time_step = data_particles['time_step']
        time_column = common.get_particles_column('t', data_particles)
        num_timesteps = particles[:, time_column].max() + 1
        assert num_timesteps > 0, f'num_timesteps = {num_timesteps}'
        window_size_x = data_particles['window_size_x']
        window_size_y = data_particles['window_size_y']

        try:
            data_stack = common.load(f'preprocessing/data/stack_{file}.npz')

        except FileNotFoundError:
            num_timesteps = int(particles[:, common.get_particles_column('t', data_particles)].max() - 1)
            print(particles[:, common.get_particles_column('t', data_particles)])
            assert num_timesteps > 0, f'num_timesteps = {num_timesteps}'
            stack = None
            pixel_size = None
            # radius = np.full(particles.shape[0], 0.002*160)

            # no_stack = True
        
        else:
            # no_stack = False

            stack = data_stack['stack']
            pixel_size = data_stack['pixel_size']

            print('stack shape', stack.shape[1], 'x', stack.shape[2], 'px')

            stack = stack - stack.mean(axis=0) # remove space background

        if crop:
            # remove cropped particles
            # this only makes things quicker as we don't have to draw particles that will get cropped off later
            in_crop = (particles[:, 0] > crop[0][0]*pixel_size) \
                    & (particles[:, 0] < crop[0][1]*pixel_size) \
                    & (particles[:, 1] > crop[1][0]*pixel_size) \
                    & (particles[:, 1] < crop[1][1]*pixel_size)
            particles = particles[in_crop, :]
            # window_size_x = (crop[0][1] - crop[0][0]) * pixel_size
            # window_size_y = (crop[1][1] - crop[1][0]) * pixel_size
            kwargs['crop'] = crop # we want to send crop to save_array_movie too
        
        def add_outlines(timestep, ax):
            if crop: # this is a bad way of doing it given what happens inside show_single_frame
                # but I cba
                ax.set_xlim(crop[0][0]*pixel_size, crop[0][1]*pixel_size)
                ax.set_ylim(crop[1][0]*pixel_size, crop[1][1]*pixel_size)

            if tracks:
                assert particles is not None
                particle_detection.show.add_particle_tracks(ax, particles, timestep, dimension=data_particles.get('dimension', 2),
                                                            min_track_length=min_track_length)
            if not tracks or show_blobs_too:
                particle_detection.show.add_particle_outlines(
                    ax, particles, data_particles, timestep,
                    outline=outline, particle_diameter=data_particles.get('particle_diameter', 5),
                    window_size_x=window_size_x, window_size_y=window_size_y, color=particle_color)

            if crop: # this is a bad way of doing it given what happens inside show_single_frame
                # but I cba
                ax.set_xlim(crop[0][0]*pixel_size, crop[0][1]*pixel_size)
                ax.set_ylim(crop[1][0]*pixel_size, crop[1][1]*pixel_size)

            ax.set_facecolor('#DAE8FC')

        preprocessing.stack_movie.save_array_movie(stack, pixel_size, time_step, file, outfile,
                                                func=add_outlines, num_timesteps_in_data=num_timesteps,
                                                window_size_x=window_size_x, window_size_y=window_size_y,
                                                highlights=highlights, every_nth_frame=every_nth_frame, output_type=output_type,
                                                dpi=dpi,
                                                **kwargs)


if __name__ == '__main__':
    parser = common.argparser()
    parser.add_argument('--highlights', action='store_true')
    parser.add_argument('--outline', action='store_true')
    args = parser.parse_args()

    for file in args.files:
        highlights = '_highlights' if args.highlights else ''
        go(
            file,
            outfile = f'particle_detection/figures_png/movie_{file}{highlights}.gif',
            highlights=args.highlights,
            outline = args.outline,
            force_fps = FORCE_FPS,
        )
