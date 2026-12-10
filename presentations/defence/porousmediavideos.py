import preprocessing.stack_movie
import particle_detection.show_movie

crop_dist = 250
crop_pixels = int(crop_dist / 0.65)
width_pixels = 2048
crop = ((crop_pixels, width_pixels - crop_pixels), (crop_pixels, width_pixels - crop_pixels))

nth_frame = 10

preprocessing.stack_movie.go(
    'faxtor2_0045_0000_0002',
    outputfilename='presentations/defence/videos/raw',
    output_type='frames',
    crop=crop,
    every_nth_frame=nth_frame,
)

# preprocessing.stack_movie.go(
#     'faxtor2_0045_0000_0002_movavrem',
#     outputfilename='presentations/defence/videos/raw_movavrem',
#     output_type='frames',
#     crop=crop,
#     every_nth_frame=nth_frame,
# )

# preprocessing.stack_movie.go(
#     'faxtor2_0045_0000_0002_movavrem_rolling5',
#     outputfilename='presentations/defence/videos/raw_movavrem_rolling5',
#     output_type='frames',
#     crop=crop,
#     every_nth_frame=nth_frame,
# )

# particle_detection.show_movie.go(
#     'faxtor2_0045_0000_0002_movavrem_rolling5',
#     infile = f'particle_linking/data/trajs_faxtor2_0045_0000_0002_movavrem_rolling5.npz',
#     outfile = f'presentations/defence/videos/raw_movavrem_rolling5_tracks',
#     crop = crop,
#     every_nth_frame=nth_frame,
#     tracks = True,
#     highlights = False,
#     output_type = 'frames',
#     dpi = 1000, # idk why but this makes it match the others
#     min_track_length = 25
# )