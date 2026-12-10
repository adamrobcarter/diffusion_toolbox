import particle_detection.show_movie

path = '/home/acarter/presentations/cecam_mainz_flash/figures'

particle_detection.show_movie.go(
    'ld_hydro_nbody_open_0.114_L2560',
    outfile = f'{path}/movie_fullsize',
    # crop = 100,
    every_nth_frame=10,
    highlights = False,
    output_type='frames',
    figsize_mult = 2,
    dpi = 150,
    particle_color='black',
    annotation_color='black',
    outline=False
)