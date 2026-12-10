import isf.calc_both
import common
import numpy as np

def go(file, window=False):
    d_frames = np.linspace(0, 4096, dtype=int)
    max_time_origins = 100

    # d_frames = common.exponential_integers(0, 4096)
    # d_frames = d_frames[d_frames < 623]
    # print("NOVTE 60/2 below")
    isf.calc_both.calc_for_f_type(
        file,
        'F',
        cores=16, # increasing this above 16 seems risky for big datasets
        max_time_origins=max_time_origins, # computation time is directly proportional
        use_zero=True, use_doublesided_k=False,
        # file_suffix='',
        d_frames=d_frames,
        num_k_bins=60,
        file_suffix = '_dense'
    )

if __name__ == '__main__':
    for file in common.files_from_argv('particle_detection/data', 'particles_'):
        go(file)