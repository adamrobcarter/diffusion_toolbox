import preprocessing.stack_movie
import particle_detection.show_movie

width_pixels = 800

# crop = ((crop_pixels, width_pixels - crop_pixels), (crop_pixels, width_pixels - crop_pixels))
crop = ((250, width_pixels), (250, width_pixels))
nth_frame = 10
file = 'eleanor0.01'
#     # 'eleanor0.34',

# preprocessing.stack_movie.go(
#     file,
#     outputfilename='presentations/defence/videos/monolayer',
#     output_type='frames',
#     crop=crop,
#     every_nth_frame=nth_frame,
#     annotation_color='black',
#     inverse_colors = True,
#     dpi = 100,
# )

# particle_detection.show_movie.go(
#     file,
#     infile = f'particle_linking/data/trajs_{file}.npz',
#     outfile = f'presentations/defence/videos/monolayer_tracks',
#     crop = crop,
#     every_nth_frame=nth_frame,
#     tracks = True,
#     highlights = False,
#     output_type = 'frames',
#     inverse_colors = True,
#     dpi = 100,
# )

preprocessing.stack_movie.go(
    'eleanor0.01',
    outputfilename='presentations/defence/videos/monolayer_PBCs',
    output_type='frames',
    crop=((200, 550), (250, 600)),
    every_nth_frame=100,
    annotation_color='black',
    inverse_colors = True,
    dpi = 100,
    method = preprocessing.stack_movie.REMOVE_BACKGROUND,
)