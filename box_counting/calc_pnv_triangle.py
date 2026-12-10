import numpy as np
import common
import box_counting.calc_pnv
import time

# ASPECTS = [0.2, 1, 5]
ASPECTS = [1]


def go(file, aspect=1):
    data = common.load(f'particle_detection/data/particles_{file}.npz')

    output_filename = f'box_counting/data/pnv_{file}_aspect{aspect}_triangle'
        # output_filename += '_moreoverlap'
    output_filename += '.npz'

    # box_sizes_x = np.array([2, 5, 10, 20])
    # box_sizes_y = np.array([2, 5, 10, 20])
    # spacing_x = np.array([2, 2, 2, 2])
    # spacing_y = np.array([2, 2, 2, 2])
    box_sizes_x = np.logspace(np.log10(0.5), np.log10(20), num=5)

    # do the aspect ratio to get y
    box_sizes_y = np.copy(box_sizes_x)
    box_sizes_x *= np.sqrt(aspect)
    box_sizes_y /= np.sqrt(aspect)

    spacing_x = np.full_like(box_sizes_x, 10)
    spacing_y = spacing_x
    sep_sizes_x = spacing_x - box_sizes_x
    sep_sizes_y = spacing_y - box_sizes_y

    frame_deltas = np.arange(0, 100, step=1)

    t0 = time.time()
    box_counting.calc_pnv.calc_and_save(
        file=file, data=data, frame_deltas=frame_deltas,
        box_sizes_x=box_sizes_x, box_sizes_y=box_sizes_y,
        sep_sizes_x=sep_sizes_x, sep_sizes_y=sep_sizes_y,
        output_file_name=output_filename, save_counts=True,
        save_data=True, extra_to_save=dict(
            v_profile = data.get('v_profile'),
            velocity_multiplier = data.get('velocity_multiplier', 1),
        ),
    )
    print(f'took {time.time()-t0:.0f}s')

if __name__ == '__main__':
    for file in common.files_from_argv('particle_detection/data', 'particles_'):
        go(file)