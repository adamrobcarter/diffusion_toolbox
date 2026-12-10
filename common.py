import os, sys
import scipy.optimize
import tifffile
import numpy as np
import datetime, math
import scipy.fft
import tqdm
import matplotlib.animation, matplotlib.cm, matplotlib.colors
import numba
import scipy.stats
import warnings, time
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
import matplotlib.pyplot as plt
import zipfile
import joblib
import argparse
import subprocess

memory = joblib.Memory('cache', verbose=0)

PLOT_COLOR = 'white'
# PLOT_COLOR = 'black'

if PLOT_COLOR == 'black':
    old_colors = plt.rcParams['axes.prop_cycle']
    plt.style.use('dark_background')
    plt.rcParams['axes.prop_cycle'] = old_colors
    FIT_COLOR = 'white'
else:
    FIT_COLOR = 'black'

def get_directory_files(directory, extension, file_starts_with=''):
    filenames = []
    all_filenames = os.listdir(directory)
    all_filenames.sort()
    for filename in all_filenames:
        if filename.endswith(extension) and filename.startswith(file_starts_with):
            filenames.append(f'{directory}/{filename}')
    endstring = f' starting with {file_starts_with}' if file_starts_with else ''
    print(f'found {len(filenames)} .{extension}s {endstring}in {directory}')
    return filenames

def load_tif(filename):
    tif = tifffile.imread(filename)
    return tif

def intensity_correlation(data1, data2):
    correlation = np.multiply.outer(data1, data2, dtype='int16')
    # correlation[a][b][c][d] is data1[a][b] * data2[c][d]
    print(correlation.shape, correlation.dtype)
    x = np.arange(0, data1.shape[0], dtype='float16')
    y = np.arange(0, data1.shape[1], dtype='float16')

    # x1, y1 = np.meshgrid(x, y)
    # x2, y2 = np.copy(x1), np.copy(y1)
    x1 = x[:, np.newaxis, np.newaxis, np.newaxis]
    y1 = y[np.newaxis, :, np.newaxis, np.newaxis]
    x2 = x[np.newaxis, np.newaxis, :, np.newaxis]
    y2 = y[np.newaxis, np.newaxis, np.newaxis, :]

    r_sq = (x1 - x2)**2 + (y1 - y2)**2

    print(r_sq.shape)

def get_npz_info(npz, key):
    if not key.endswith('.npy'):
        raise Exception()

    npy = npz.open(key)
    version = np.lib.format.read_magic(npy)
    

    if version == (1, 0):
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(npy)
    elif version == (2, 0):
        shape, fortran, dtype = np.lib.format.read_array_header_2_0(npy)
    else:
        raise ValueError(f"Unsupported .npy version: {version}")
    
    return key[:-4], shape, dtype

def load(filename, quiet=False):
    t0 = time.time()
    
    toolbox_store = os.environ.get('TOOLBOX_STORE', None)
    filename = f'{toolbox_store}/{filename}' if toolbox_store else filename

    if not (filename.endswith('.npz') or filename.endswith('.npy')):
        filename += '.npz'
    diff = get_last_modified_time(filename)
    if not quiet: print(f'loading {filename}, last modified {diff} ago')
    # print(f'loading {filename}, last modified ago')


    # try:
    # data = np.load(f'{filename}', allow_pickle=True)
    # except FileNotFoundError:
    #     psiche = filename.split('/')[-1]
    #     print(psiche)
    #     data = np.load(f'/media/com-psiche/Sans titre/psiche_export1_npzFiles/{psiche}', allow_pickle=True)

    if filename.endswith('.npz'):
        # https://stackoverflow.com/a/43223420/1103752
        print('loading', filename)
        with zipfile.ZipFile(filename) as npz:
            data = np.load(f'{filename}', allow_pickle=True) # quite janky to load it again, but I'm not sure how to get the numpy array from the zipfile object
            #### ^^^^^^ this sounds like a big RAM bad thing - actually I'm not sure if the npz thing does load them into RAM so it might be okay
            
            # keys = data.keys()
            names = npz.namelist()

            if len(names) > 50:
                if not quiet: print(f'  found {len(names)} key-value pairs')
            else:
            # for key in keys:
                for name in names:
                    key, shape, dtype = get_npz_info(npz, name)
                    

                    if shape: # array
                        if not quiet: print(f'  found  {key.ljust(20)} dtype={str(dtype).ljust(12)} shape={shape}, size={format_bytes(dtype.itemsize*np.prod(shape))}')
                    else: # single value
                        if data[key] != None:
                            if not quiet: print(f'  loaded {key.ljust(20)} dtype={str(dtype).ljust(12)} value={format_value_for_save_load(data[key])}')
    else:
        data = np.load(f'{filename}', allow_pickle=True)
        print(f'  loaded, dtype={data.dtype}, shape={data.shape}, size={arraysize(data)}')
        
    if (comp_time := time.time() - t0) > 60:
        if not quiet: print(f'  in {comp_time:.0f}s')

    return data

def get_last_modified_time(filename):
    modified = datetime.datetime.fromtimestamp(os.path.getmtime(f'{filename}'))
    diff = datetime.datetime.now() - modified
    return str(diff)[:-10]

def format_value_for_save_load(value):
    if hasattr(value, 'dtype'):
        if value.dtype.type is np.str_:
            return f'"{value}"'
    return value

def save_data(filename, quiet=False, **data):
    toolbox_store = os.environ.get('TOOLBOX_STORE', None)
    filename = f'{toolbox_store}/{filename}' if toolbox_store else filename

    total_data_size = 0

    print(f'saving {filename}')
    if not quiet:
        for key in list(data.keys()): # the `list()` makes a copy, allowing us to modify `data`
            if isinstance(data[key], np.ndarray):
                if data[key].shape: # array
                    if arraysize_raw(data[key]) > 10e9:
                        warnings.warn(f'Saving array of size {arraysize(data[key])}')
                    print(f'  saving {key.ljust(20)} dtype={str(data[key].dtype).ljust(12)} shape={data[key].shape}, size={arraysize(data[key])}')
                    total_data_size += arraysize_raw(data[key])
                else: # single value
                    print(f'  saving {key.ljust(20)} dtype={str(data[key].dtype).ljust(12)} value={format_value_for_save_load(data[key])}')
            else:
                if data[key] == None:
                    del data[key]
                    continue
                if type(data[key]) in [list,tuple]:
                    nparray = np.array(data[key])
                    print(f'  saving {key.ljust(20)} dtype={str(nparray.dtype).ljust(12)} shape={nparray.shape}, size={arraysize(nparray)}')
                else:
                    print(f'  saving {key.ljust(20)} type={type(data[key]).__name__.ljust(12)} value={format_value_for_save_load(data[key])}')
    
    t0 = time.time()
    np.savez(filename, **data)
    t1 = time.time()
    if dt := t1-t0 > 60:
        print(f'saved {format_bytes(total_data_size)} in {dt:.0f}s at {format_bytes(total_data_size/dt)}/s')

def arraysize(arr, mult=1):
    size = arraysize_raw(arr) * mult
    return format_bytes(size)

def format_bytes(size):
    size = int(size)
    if size < 1e3:
        # return str(size) + 'B'
        return f'{size}B'
    if size < 1e6:
        # return str(size/1e3) + 'kB'
        return f'{size/1e3:.0f}kB'
    if size < 1e9:
        # return str(size/1e6) + 'MB'
        return f'{size/1e6:.0f}MB'
    else:
        # return str(size/1e9) + 'GB'
        return f'{size/1e9:.0f}GB'

def arraysize_raw(arr):
    return arr.size * arr.itemsize

def fourier(t, x):
    """
    returns f, X
    """
    N = x.shape[0]
    r_spacing = t[1] - t[0]
    X = scipy.fft.rfft(x)
    f = scipy.fft.rfftfreq(N, r_spacing)
    # S = scipy.fft.fftshift(S)
    # k = scipy.fft.fftshift(k)
    # return k[N//2:], S[N//2:]
    X = np.abs(X)

    return f, X#f[:N//2], X[:N//2]

def inverse_fourier(f, X):
    # might need to remove the last
    N = f.shape[0] * 2
    # we gotta reconstruct the double sided spectrum
    # full_f = np.zeros(N)
    # full_f[:N//2] = f
    # full_f[N//2:] = f[::-1]
    x = scipy.fft.ifft(X, len(X))
    print('ifft', len(x), len(f))
    t = 1/f # TODO u ok?
    return t, x

def inverse_fourier_old(f, X):
    # might need to remove the last
    N = f.shape[0] * 2
    # we gotta reconstruct the double sided spectrum
    full_f = np.zeros(N)
    full_f[:N//2] = f
    full_f[N//2:] = f[::-1]
    x = scipy.fft.ifft(full_f)
    t = 1/f # TODO u ok?
    return t, x

def fourier_2D(x, spacing, axes):
    assert len(axes) == 2
    assert max(axes) < len(x.shape), f'you have asked for axis {max(axes)}, but your data only has {len(x.shape)} axes'
    N_x = x.shape[axes[0]]
    N_y = x.shape[axes[1]]
    X = scipy.fft.fftn(x, axes=axes, workers=16)
    f_x = scipy.fft.fftfreq(N_x, spacing)
    f_y = scipy.fft.fftfreq(N_y, spacing)
    f_xx, f_yy = np.meshgrid(f_y, f_x) # idk why these need to be the wrong way round
    # f_xx, f_yy = np.meshgrid(f_x, f_y)
    # S = scipy.fft.fftshift(S)
    # k = scipy.fft.fftshift(k)
    # return k[N//2:], S[N//2:]
    # X = np.abs(X)

    return f_xx, f_yy, X#f[:N//2], X[:N//2]

def r_squared(y_data, y_pred):
    # from https://stackoverflow.com/a/37899817/1103752
    residual_sum = np.sum((y_data - y_pred       )**2)
    total_sum    = np.sum((y_data - y_data.mean())**2)
    return 1 - (residual_sum / total_sum)

def add_watermark(fig, only_plot):
    command = '.'.join(sys.argv[0].split('/')[4:]).split('.py')[0] + ' ' + ' '.join(sys.argv[1:])
    time_str = time.strftime('%x %X')
    label = f'{time_str} {command}'

    if not only_plot:
        fig.tight_layout()
        fig.text(0.005, 0.008, label, fontsize=7)

def save_fig(fig, path, dpi=100, only_plot=False, hide_metadata=False, touch_sizing=True):
    # only_plot gets rid of the axes labels and border leaving you with just the chart area (for pictures)

    if '--noplot' in sys.argv:
        return
    
    toolbox_store = os.environ.get('TOOLBOX_STORE', None)
    path = f'{toolbox_store}/{path}' if toolbox_store else path

    fig.tight_layout()
    args = {}

    if not hide_metadata:
        add_watermark(fig, only_plot)

    if only_plot:
        for ax in fig.axes:
            ax.set_axis_off() # hide axes, ticks, etc
    if touch_sizing:
        args['bbox_inches'] = 'tight' # i moved this outside of the if
    args['pad_inches'] = 0

    path2 = path.replace('*', '')
    # if not path2.startswith('/'):
    #     path2 = f'~/Michot_0624/toolbox/{path}'
    print(f'saving {path2}    {len(fig.axes)} axes')
    fig.savefig(path, dpi=dpi, **args)

def add_scale_bar(ax, pixel_size=None, color='black'):
    assert pixel_size is None, 'no longer provide pixel size here please'
    image_width = ax.get_xlim()[1] - ax.get_xlim()[0]
    # warnings.warn('this is broken!!! at one point we moved from the xlim being px to um')
    # currently working on psiche089_small
    # print('image width', image_width)
    # if pixel_size:
    #     target_scale_bar_length = image_width / 10 # removed * pixel_size  
    #     target_scale_bar_length = image_width / 10 * pixel_size # unremoved * pixel_size  
    # else:
    target_scale_bar_length = image_width / 10
    possible_scale_bar_lengths = (0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)

    takeClosest = lambda num,collection:min(collection,key=lambda x:abs(x-num))
    scale_bar_length = takeClosest(target_scale_bar_length, possible_scale_bar_lengths)

    # if pixel_size:
    #     scale_bar_length_ax = scale_bar_length/pixel_size
    # else:
    # I had to comment this out - did we move from px to um at some point?
    scale_bar_length_ax = scale_bar_length
    # print('scale bar length ax', scale_bar_length_ax)

    asb = AnchoredSizeBar(ax.transData, scale_bar_length_ax,
                        #   rf"$\SI{{{scale_bar_length}}}{{\micro\meter}}$",
                        #   rf"${scale_bar_length}\mathrm{{\upmu m}}$",
                          rf"${scale_bar_length}\mathrm{{\mu m}}$",
                          loc='lower left', pad=0.1, borderpad=0.5, sep=5,
                          frameon=False, color=color)
    ax.add_artist(asb)

def save_gif(func, frames, fig, file, fps=1, dpi=300):
    assert len(frames) > 0, f'frames = {frames}'

    if fps > 10:
        warnings.warn(f'asked for fps = {fps:.1f} which seems dangerous. I have set to 10')
        fps = 10
    if fps < 0.5:
        warnings.warn(f'asked for fps = {fps:.1f} which seems annoying. I have set to 1')
        fps = 1

    progress = tqdm.tqdm(total=len(frames)+1) # unsure why +1 but it seems to be needed

    def frame(timestep):
        func(timestep)
        progress.update()

    # add_watermark(fig, False)

    ani = matplotlib.animation.FuncAnimation(fig, frame, frames=frames, interval=500, repeat=False)
    # ani.save(file, dpi=dpi, writer=matplotlib.animation.PillowWriter(fps=fps))
    writer = None
    used_fps = fps
    if file.endswith('.gif'):
        writer = matplotlib.animation.PillowWriter(fps=fps)
        fps = None

    fig.tight_layout()
    ani.save(file, dpi=dpi, fps=fps, writer=writer)
    progress.close()
    print(f'saved {file} fps={used_fps:.2g}')

def save_frames(func, frames, fig, folder, file, fps, dpi=300):
    assert len(frames) > 0, f'frames = {frames}'

    # folder used to be prepended by preprocessing/frames/ but that should be in show_movie.py or whatever

    folder = f'{folder}_fps{fps:.1f}'

    if not os.path.exists(f'{folder}'):
        os.makedirs(f'{folder}')
        print('created directory', folder)

    for i, frame in enumerate(tqdm.tqdm(frames)):
        func(frame)
        filename = f'{folder}/frame_{i:04d}.png'
        fig.savefig(filename, dpi=dpi)

    print(f'saved {folder} ({filename})')

    
def N2_nointer_2D(t, D0, N_mean, Lx, Ly=None):
    if Ly == None:
        Ly = Lx
    return 2 * N_mean * (1 - famous_f(4*D0*t/Lx**2) * famous_f(4*D0*t/Ly**2)) # countoscope eq. 2, countoscope overleaf doc

def N2_nointer_2D_drift(t, D0, N0, L, drift_x):
    # assert len(drift) == 2
    
    # Grace's presentation slide 7
    # we compute this in a slightly different way to in the presentation
    # as the denominator of tau_0 is zero when drift is zero, so we get tau_0 = np.inf
    # then when this goes on the denominator again, numpy does 1/inf which gives nan

    tau = 4 * D0 * t / L**2
    tau_n_denom = lambda n : (drift_x*t/L + n)**2
    F_of_tau_n = lambda n : famous_f(tau / tau_n_denom(n)) * np.sqrt(tau_n_denom(n) / tau)
    F_of_tau   = famous_f(tau) / np.sqrt(tau)

    N2  = 2 * N0 * (1 - tau*F_of_tau * (0.5 * (F_of_tau_n(1) + F_of_tau_n(-1)) - F_of_tau_n(0)))

    return N2

def N2_nointer_3D(t, D0, N_mean, Lx, Ly, Lz):
    return 2 * N_mean * (1 - famous_f(4*D0*t/Lx**2) * famous_f(4*D0*t/Ly**2) * famous_f(4*D0*t/Lz**2))

def famous_f(tau):
    # print(tau)
    if np.all(np.isinf(tau)):
        return np.zeros_like(tau)
    elif np.any(np.isinf(tau)):
        raise Exception("I can't yet handle a mix of nan and non-nan")
    
    return np.sqrt(tau / np.pi) * ( np.exp(-1/tau) - 1) + scipy.special.erf(np.sqrt(1/tau)) # countoscope eq. 2

def structure_factor_2d_hard_spheres(k, phi, sigma):
    # sigma is disk diameter
    rho = 4 * phi / (np.pi * sigma**2)

    phi = np.pi/4 * rho * sigma**2
    J0 = lambda x: scipy.special.jv(0, x)
    J1 = lambda x: scipy.special.jv(1, x)

    prefactor = np.pi / ( 6 * ( 1 - phi)**3 * k**2 )
    line1 = -5/4 * (1 - phi)**2 * k**2 * sigma**2 * J0(k * sigma / 2)**2
    line23 = 4 * ( (phi - 20) * phi + 7) + 5/4 * (1 - phi)**2 * k**2 * sigma**2
    line23factor = J1(k * sigma / 2)**2
    line4 = 2 * (phi - 13) * (1 - phi) * k * sigma * J1(k * sigma / 2) * J0(k * sigma / 2)
    c = prefactor * (line1 + line23*line23factor + line4)
    # ^^^ Thorneywork et al 2018
    
    S = 1 / (1 - rho * c) # Hansen & McDonald (3.6.10)

    return S

def N1N2_nointer(t, D0, N0, L, drift):
     # Grace's presentation slide 10
    print(drift)
    assert len(L) == 2
    assert len(drift) == 2

    tau_i = lambda i : 4 * D0 * t / L[i-1]**2 # (i-1) so i in {1, 2}
    tau = lambda j, n, i : tau_i(i) / (drift[j-1]*t/L[i-1] + n)**2
    F = lambda t : famous_f(t) / np.sqrt(t) if not np.all(np.isinf(t)) else np.zeros_like(t)

    N1N2  = N0 * np.sqrt(tau_i(1)*tau_i(2))
    # print(N1N2)
    N1N2 *= F(tau(1,1,1)) - F(tau(1,2,1)) - 0.5*(F(tau(1,2,1)) - F(tau(1,-2,1)))
    # print(F(tau(1,-2,1)))
    # print(N1N2)
    N1N2 *= 0.5*(F(tau(2,1,2)) + F(tau(2,-1,2))) - F(tau(2,0,2))
    print(tau(2,0,2), F(tau(2,0,2)))
    # print(N1N2)

    print()
    return N1N2

def N1N2_square(t, D0, N0, L, drift):
    # Grace's presentation slide 7
    # we compute this in a slightly different way to in the presentation
    # as the denominator of tau_0 is zero when drift is zero, so we get tau_0 = np.inf
    # then when this goes on the denominator again, numpy does 1/inf which gives nan

    tau = 4 * D0 * t / L**2
    tau_n_denom = lambda n : (drift*t/L + n)**2
    F_of_tau_n = lambda n : famous_f(tau / tau_n_denom(n)) * np.sqrt(tau_n_denom(n) / tau)
    F_of_tau   = famous_f(tau) / np.sqrt(tau)
    
    N1N2  = N0 * tau * F_of_tau
    N1N2 *= F_of_tau_n(1) - F_of_tau_n(-1) - 0.5*(F_of_tau_n(2) - F_of_tau_n(-2))

    return N1N2


@numba.njit
def numba_binned_statistic(x, y, bins):
    # print(x.min(), x.max())
    # bin_edges = np.linspace(0, 100, bins+1) # +1 because you need eg. 3 points to define 2 bins
    # this will have broken if u used to supply num_bins
    bin_edges = bins
    num_bins = len(bins)-1
    bin_sums   = np.zeros((num_bins))
    bin_counts = np.zeros((num_bins))

    for value_i in range(x.shape[0]):
        for bin_i in range(num_bins):
            # print(x[value_i], '>', bin_edges[bin_i], x[value_i] > bin_edges[bin_i])
            if x[value_i] < bin_edges[bin_i+1]:
                # print('y[value_i]', y[value_i])
                bin_sums  [bin_i] += y[value_i]
                bin_counts[bin_i] += 1
                # print(x[value_i], bin_i)
                # break

    # print('suns', bin_sums)
    # print('counts', bin_counts)
    # print()

    return bin_sums / bin_counts, bin_edges, None

@numba.njit
def numba_sum_3d_axis01(array):
    # numba compatible version of array.sum(axis=(0, 1))
    sums = np.zeros((array.shape[2]))
    for i in range(array.shape[0]):
        sums[i] = array[:, :, i].sum()
    return sums

@numba.njit
def numba_nanmean_2d_axis0(array):
    nanmeans = np.zeros(array.shape[1])
    for i in range(array.shape[1]):
        nanmeans[i] = np.nanmean(array[:, i])
    return nanmeans

@numba.njit
def numba_mean_2d_axis0(array):
    means = np.zeros(array.shape[1])
    for i in range(array.shape[1]):
        means[i] = np.mean(array[:, i])
    return means

@numba.njit
def numba_nanstd_2d_axis0(array):
    nanstds = np.zeros(array.shape[1])
    for i in range(array.shape[1]):
        nanstds[i] = np.nanstd(array[:, i])
    return nanstds

@numba.njit
def numba_p_assert(condition, message):
    if not condition:
        print('Assertion failed: ', message)

def exponential_integers(mini, maxi, num=50):
    warnings.warn('this is deprecated, use exponential_indices')


    # note: i might return less than num - if the integers are closely spaced I will remove duplicates
    assert mini < maxi, f'I got min={mini}, max={maxi}'
    assert isinstance(num, (int, np.integer)), 'num must be an integer'
    # assert mini != 0, 'min cannot be 0'
    add_zero = False
    if mini == 0:
        mini = 1
        add_zero = True
    num = min(num, maxi-mini)
    # assert max-min > num, 'you must request fewer integers than the difference between min and max'
    # print('minmax', min, max)
    integers = np.unique(np.round(10**np.linspace(np.log10(mini), np.log10(maxi), num)).astype('int'))
    if add_zero:
        integers = np.concatenate(([0], integers))
    return integers

def exponential_indices(t, num=100):
    # returns `num` indexes to `t`, such that the values are spaced logarithmically between t[0] (or t[1] if t[0] == 0) and t[-1]
    
    assert num > 0
    assert np.isfinite(t).all()
    assert np.all(t >= 0), f't should not be negative. t.min() = {t.min()}'

    # assert len(t) > num, f'len(t) = {len(t)} !> num = {num}'
    if len(t) < num:
        num = len(t)
    # this is as above but it will work for indexing time arrays
    # even if the time interval is not constant

    if t[0] == 0:
        t = t[1:]
    #     ratio = (t[-1]/t[1]) ** (1/num)
    # else:
    ratio = (t[-1]/t[0]) ** (1/num)
    assert ratio > 1, f'ratio = {ratio}'

    points = [1]
    last_t = t[1]
    for t_index in range(1, t.size):
        if t[t_index] > last_t * ratio:
            points.append(t_index)
            last_t = last_t * ratio

    assert 0.75 < len(points)/num < 2, f'fraction given = {len(points)/num} (ratio={ratio})' # check that we gave roughly the right number of points

    # assert t[0] in points

    return np.array(points)

def add_drift(particles, drift_x, drift_y):
    # drift should be per frame, particles should be rows of x,y,t

    width_before  = particles[:, 0].max()
    height_before = particles[:, 1].max()
    max_t = particles[:, 2].max()
    # print('drift over full time as fraction of window:', drift_x*max_t/width_before, drift_y*max_t/height_before)
    assert drift_x * max_t < width_before,  'drift over full time is greater than window width'
    assert drift_y * max_t < height_before, 'drift over full time is greater than window height'

    particles_drifted = particles.copy()
    for i in range(particles_drifted.shape[0]):
        t = particles_drifted[i, 2]
        particles_drifted[i, 0] += t * drift_x
        particles_drifted[i, 1] += t * drift_y

    # now the problem is the viewing window has shifted, at late times there will be
    # no particles in the bottom left (for +ve drift) of the image
    # so we gotta do a crop
    max_t = particles[:, 2].max()
    crop_x_low = max(0, drift_x * max_t)
    crop_y_low = max(0, drift_y * max_t)
    crop_x_high = min(width_before  + drift_x * max_t, width_before)
    crop_y_high = min(height_before + drift_x * max_t, height_before)

    removed_rows = (
          (particles_drifted[:, 0] < crop_x_low)
        | (particles_drifted[:, 1] < crop_y_low)
        | (particles_drifted[:, 0] > crop_x_high)
        | (particles_drifted[:, 1] > crop_y_high)
    )
    assert removed_rows.sum() < removed_rows.size

    particles_drifted = particles_drifted[~removed_rows, :]
    
    # now we've got a square box but without it's bottom left corner at (0, 0)
    particles_drifted[:, 0] -= particles_drifted[:, 0].min()
    particles_drifted[:, 1] -= particles_drifted[:, 1].min()

    print(f'cropped {1-particles_drifted[:, 0].max()/width_before}, {1-particles_drifted[:, 1].max()/height_before}')

    # after doing this cropping, we may have totally removed some particles
    # so we need to resample the particle numbers so they're continuous again
    # but only if we were provided with particle IDs
    if particles.shape[1] == 4:
        particle_ids = np.unique(particles_drifted[:, 3])
        id_map = {}
        for i in range(len(particle_ids)):
            new_id = i
            old_id = particle_ids[i]
            id_map[old_id] = new_id
        for i in range(particles_drifted.shape[0]):
            particles_drifted[i, 3] = id_map[particles_drifted[i, 3]]

    return particles_drifted

def find_drift(data):
    particles = data['particles']
    num_dimensions = particles_num_dimensions(data)

    ID_COLUMN   = get_particles_column('id', data)
    TIME_COLUMN = get_particles_column('t',  data)
    
    return find_drift_internal(particles, num_dimensions, ID_COLUMN, TIME_COLUMN)

@memory.cache
def find_drift_internal(particles, num_dimensions, ID_COLUMN, TIME_COLUMN):
    # tactic:
    # for each particle, do a linear fit to where it exists
    # then weight the fits by length

    # this is a bad idea! because we are fitting different functions to each particle
    # but the drift must be the same for all particles!
    # so we should only fit one function
    # I wonder if there is a clever way to do this with vectors

    num_particles = int(particles[:, ID_COLUMN].max()) + 1
    assert particles[:, ID_COLUMN].min() == 0, 'particles should be zero-based'

    num_particles_per_timestep = np.bincount(particles[:, ID_COLUMN].astype('int'))

    ts = np.unique(particles[:, TIME_COLUMN])
    assert ts[0] == 0

    if np.all(num_particles_per_timestep == num_particles_per_timestep[0]):
        print('using fast centre of mass method')
        # let's just use the centre of mass!
        # as a hack we just replace `particles` with the centre of mass
        particles = particles[particles[:, TIME_COLUMN].argsort()] # sort by time

        com = np.full((ts.size, num_dimensions+2), np.nan)
        
        for frame in range(ts.size):
            t = ts[frame]
            particles_at_t = particles[frame*num_particles:(frame+1)*num_particles, :]
            assert np.all(particles_at_t[:, TIME_COLUMN] == t), f'particles_at_t[:, TIME_COLUMN] = {particles_at_t[:, TIME_COLUMN]}, t = {t}'

            for dimension in range(num_dimensions):
                com[frame, dimension] = particles_at_t[:, dimension].mean()
            com[frame, TIME_COLUMN] = t
            com[frame, ID_COLUMN] = 0

        num_particles = 1
        particles = com
    else:
        print('using slow original method')


    skip = 1
    if num_particles > 1000:
        skip = 5
    if num_particles > 5000:
        skip = 25
    used_particles = list(range(0, num_particles, skip))

    drifts = np.full((num_dimensions, len(used_particles)), np.nan)
    fit_lens = []

    assert len(used_particles), 'no particles being used'

    for particle_index, particle in enumerate(tqdm.tqdm(used_particles)):
        row_indexes = particles[:, ID_COLUMN] == particle
        t = particles[row_indexes, TIME_COLUMN]

        if t.size < 2:
            # can't regress with only one point!
            continue
        
        for dimension in range(num_dimensions):
            res = scipy.stats.linregress(t, particles[row_indexes, dimension])
            drifts[dimension, particle_index] = res.slope
        
        fit_lens.append(row_indexes.sum())

    drift_avg = np.full(num_dimensions, np.nan)
    drift_std = np.full(num_dimensions, np.nan)

    assert np.isfinite(drifts).all()

    for dimension in range(num_dimensions):
        drift_avg[dimension] = np.average(drifts[dimension, :], weights=fit_lens)
        # print(np.cov(drifts[dimension, :], aweights=fit_lens))
        drift_std[dimension] = np.sqrt(np.cov(drifts[dimension, :], aweights=fit_lens))
        
        assert not np.isnan(drift_avg[dimension])
        # assert not np.isnan(drift_std[dimension])

    return drift_avg, drift_std

def remove_drift(data):
    print('starting drift removal')
    drift_x, drift_y = find_drift(data)
    print('drift', (drift_x, drift_y))

    particles_driftremoved = add_drift(data['particles'], -drift_x, -drift_y)

    residual_drift = find_drift(particles_driftremoved)
    print('residual drift', residual_drift)

    return particles_driftremoved

import fnmatch

def files_from_argv(location, prefix):
    parser = argparse.ArgumentParser()
    parser.add_argument('files', nargs='+') # nargs='+' means 1 or more positional args required
    infiles = parser.parse_args().files
    # infiles = sys.argv[1:]

    return files_from_filenames(location, prefix, infiles)

def argparser(nofiles=False):
    parser = argparse.ArgumentParser()
    if not nofiles:
        parser.add_argument('files', nargs='+', action=ReplaceGroup) # nargs='+' means 1 or more positional args required
    return parser

class ReplaceGroup(argparse.Action):
    """
    this is a way of doing replace_group on all the file arguments but also keeping a flat list
    """
    def __call__(self, parser, namespace, values, option_string=None):
        result = []
        for value in values:
            expanded = replace_group(value)
            if isinstance(expanded, (list, tuple)):
                result.extend(expanded)
            else:
                result.append(expanded)

        setattr(namespace, self.dest, result)

def expand_file_groups(infiles):
    # replace_group returns a list, so we gotta flatten here
    files = [file for infile in infiles for file in replace_group(infile)]
    return files

def replace_group(file):
    """
    This gets called separately for each command line file argument

    always returns a list of files (even if just one)
    """
    if file.startswith('g:'):
        if file == 'g:el001_crop':
            return ['eleanorlong001_crop1.0', 'eleanorlong001_crop0.5', 'eleanorlong001_crop0.25', 'eleanorlong001_crop0.125', 'eleanorlong001_crop0.0625']
        elif file == 'g:el034_crop':
            return ['eleanorlong034_crop1.0', 'eleanorlong034_crop0.5', 'eleanorlong034_crop0.25', 'eleanorlong034_crop0.125', 'eleanorlong034_crop0.0625']
        elif file == 'g:sim_nohydro_001':
            return ['sim_nohydro_001_L160', 'sim_nohydro_001_L320', 'sim_nohydro_001_L640', 'sim_nohydro_001_L1280']
        elif file == 'g:sim_nohydro_010':
            return ['sim_nohydro_010_L160', 'sim_nohydro_010_L320', 'sim_nohydro_010_L640']
        elif file == 'g:sim_nohydro_034':
            return ['sim_nohydro_034_L320', 'sim_nohydro_034_L640', 'sim_nohydro_034_L1280']
        elif file == 'g:psiche_emptymatrix_small':
            return [f'psiche{str(i).zfill(3)}' for i in (52, 57, 63, 73, 74, 79, 86, 87, 88, 94, 98, 103, 104, 113, 114, 142, 149, 162, 176, 185, 194)]
        elif file == 'g:sheargrav_tmax1000':
            return ['sim_shear0_T296_nograv_nowall_EMRFD_nblobs42_dt0.005_tmax1000', 'sim_shear0_T296_theta0_EMRFD_nblobs42_dt0.005_tmax1000', 'sim_shear0_T296_theta10_EMRFD_nblobs42_dt0.005_tmax1000', 'sim_shear0.080357_T296_theta0_EMRFD_nblobs42_dt0.005_tmax1000', 'sim_shear0.080357_T296_theta10_EMRFD_nblobs42_dt0.005_tmax1000']
        elif file == 'g:sheargrav_tmax10000':
            return ['sim_shear0_T296_nograv_nowall_EMRFD_nblobs42_dt0.005_tmax10000', 'sim_shear0_T296_theta0_EMRFD_nblobs42_dt0.005_tmax10000', 'sim_shear0_T296_theta10_EMRFD_nblobs42_dt0.005_tmax10000', 'sim_shear0.080357_T296_theta0_EMRFD_nblobs42_dt0.005_tmax10000', 'sim_shear0.080357_T296_theta10_EMRFD_nblobs42_dt0.005_tmax10000']
            # return ['sim_shear0_T298_theta0_EMRFD_nblobs42_dt0.005_tmax1000', 'sim_shear0_T298_theta10_EMRFD_nblobs42_dt0.005_tmax1000', 'sim_shear0.080357_T298_theta0_EMRFD_nblobs42_dt0.005_tmax1000', 'sim_shear0.080357_T298_theta10_EMRFD_nblobs42_dt0.005_tmax1000']
        elif file == 'g:ld_dt':
            return ['ld_hydro_dpstokes_0.114_L640_dt150', 'ld_hydro_dpstokes_0.114_L640_dt100', 'ld_hydro_dpstokes_0.114_L640_dt50',
                    'ld_hydro_nbody_0.114_L640_dt150', 'ld_hydro_nbody_0.114_L640_dt100', 'ld_hydro_nbody_0.114_L640_dt50']
        
        elif file == 'g:single_shear':
            return ['sim_shear0.080357_T300_theta10_EMmid_nblobs42_dt0.005_tmax36000', 'sim_shear0_T300_theta0_EMmid_nblobs42_dt0.005_tmax36000']
        elif file == 'g:single_shear_all':
            return ['sim_shear0.080357_T300_theta10_EMmid_nblobs42_dt0.005_tmax36000', 'sim_shear0_T300_theta0_EMmid_nblobs42_dt0.005_tmax36000', 'sim_shear0_T300_theta10_EMmid_nblobs42_dt0.005_tmax36000', 'sim_shear0.080357_T300_theta0_EMmid_nblobs42_dt0.005_tmax36000']
        elif file == 'g:shear_multi':
            return ['shear0_T300_theta0_L100_phi0.5_multi_EMmid_nblobs42_dt0.005_tmax60', 'shear0.080357_T300_theta10_L100_phi0.5_multi_EMmid_nblobs42_dt0.005_tmax60']
        elif file == 'g:shear_multi_all':
            return ['shear0_T300_theta0_L100_phi0.5_multi_EMmid_nblobs42_dt0.005_tmax60', 'shear0.080357_T300_theta10_L100_phi0.5_multi_EMmid_nblobs42_dt0.005_tmax60', 'shear0_T300_theta10_L100_phi0.5_multi_EMmid_nblobs42_dt0.005_tmax60', 'shear0.080357_T300_theta0_L100_phi0.5_multi_EMmid_nblobs42_dt0.005_tmax60']

        elif file == 'g:varied_a_0.02':
            return ['ld_nbody_flat_0.02_singlewall_L50_t1s_0s_dt0_a0.25', 'ld_nbody_flat_0.02_singlewall_L100_t2s_0s_dt5_a0.5', 'ld_nbody_flat_0.02_singlewall_L200_t4s_0s_dt50_a1.0', 'ld_nbody_flat_0.02_singlewall_L300_t6s_0s_dt125_a1.5', 'ld_nbody_flat_0.02_singlewall_L400_t8s_0s_dt125_a2.0', 'ld_nbody_flat_0.02_singlewall_L500_t10s_0s_dt125_a2.5']
        elif file == 'g:varied_a_0.1':
            return ['ld_nbody_flat_0.1_singlewall_L50_t1s_0s_dt0_a0.25', 'ld_nbody_flat_0.1_singlewall_L100_t2s_0s_dt5_a0.5', 'ld_nbody_flat_0.1_singlewall_L200_t4s_0s_dt50_a1.0', 'ld_nbody_flat_0.1_singlewall_L300_t6s_0s_dt125_a1.5', 'ld_nbody_flat_0.1_singlewall_L400_t8s_0s_dt125_a2.0', 'ld_nbody_flat_0.1_singlewall_L500_t10s_0s_dt125_a2.5']
        elif file == 'g:varied_a_0.5':
            return ['ld_nbody_flat_0.5_singlewall_L50_t1s_0s_dt0_a0.25', 'ld_nbody_flat_0.5_singlewall_L100_t2s_0s_dt5_a0.5', 'ld_nbody_flat_0.5_singlewall_L200_t4s_0s_dt50_a1.0', 'ld_nbody_flat_0.5_singlewall_L300_t6s_0s_dt125_a1.5', 'ld_nbody_flat_0.5_singlewall_L400_t8s_0s_dt125_a2.0', 'ld_nbody_flat_0.5_singlewall_L500_t10s_0s_dt125_a2.5']
        elif file == 'g:donev':
            return ['ld_hydro_nbody_0.114_L2560_t1h_1', 'ld_hydro_nbody_0.114_L2560', 'ld_hydro_nbody_open_0.114_L2560_t1h_1', 'ld_hydro_nbody_open_0.114_L2560_t8h_32']
        raise Exception('group not found')
    else:
        return [file]

def files_from_filenames(location, prefix, infiles):
    print('infiles', type(infiles), infiles)
    if type(infiles) is str:
        infiles = [infiles]
    print('infiles', type(infiles), infiles)

    if not location.endswith('/'):
        location = f'{location}/'

    assert len(infiles) > 0, f'len(sys.argv[1:]) = {len(sys.argv[1:])}'

    infiles = expand_file_groups(infiles)
    print('infiles3', type(infiles), infiles)

    outfiles = []

    for infile in infiles:

        if '*' in infile:
            target = prefix + infile + '.npz'
            
            all_filenames = os.listdir(location)
            all_filenames.sort()

            filenames = fnmatch.filter(all_filenames, target)
            assert len(filenames), f'no files found, wildcard searching for {location}{target}'
            
            for filename in filenames:
                filename_wo_ext = '.'.join(filename.split('.')[:-1])
                filename_wo_stem = filename_wo_ext.split(prefix)[1]
                assert len(filename_wo_stem) > 1
                outfiles.append(filename_wo_stem)

        else:
            outfiles.append(infile)

    assert len(outfiles), f'no files found. searching for {prefix}'
    print('outfiles', type(outfiles), outfiles)
    return outfiles

def format_val_and_unc(val, unc, sigfigs=2, latex=True):
    if isinstance(val, np.ndarray):
        assert np.sum(val.shape) < 2, f'You gave an array of shape {val.shape}. Only scalars are allowed'

    assert np.isfinite(val), f'val = {val}'

    # print(val.shape, unc.shape)
    if val == 0: # log(0) is undefined
        digits_after_decimal = 0
    else:
        digits_after_decimal = -math.floor(math.log10(abs(val))) + sigfigs-1
    # print(f'.{digits_after_decimal}f digi')
    if digits_after_decimal < 0:
        digits_after_decimal = 0
    # assert digits_after_decimal
    if latex:
        return fr'{val:.{digits_after_decimal}f} \pm {unc:.{digits_after_decimal}f}'
    else:
        return f'{val: .{digits_after_decimal}f}±{unc:.{digits_after_decimal}f}'

def nanfrac(arr):
    return np.isnan(arr).sum() / arr.size

def add_drift_intensity(stack, drift):
    # drift is px/frame
    assert drift != 0
    assert np.mod(drift, 1) == 0 # check integer-ness
    fraction_of_width_kept = 0.6
    new_width = int(stack.shape[1] * fraction_of_width_kept)
    useable_timesteps = (stack.shape[1] - new_width) // drift
    useable_timesteps = min(useable_timesteps, stack.shape[0])
    print(new_width, useable_timesteps)

    output = np.full((useable_timesteps, new_width, new_width), np.nan)

    new_x = np.arange(useable_timesteps) * drift
    # new_x[new_x.size//2:] = new_x[:new_x.size//2-1:-1]

    for t in range(useable_timesteps):
        # print(t, useable_timesteps)
        output[t, :, :]
        output[t, :, :] = stack[t, t*drift:t*drift+new_width, :new_width] # we could actually make the y axis keep it's original height, but for now, we crop to square
        # output[t, :, :] = stack[0, new_x[t]:new_x[t]+new_width, :new_width] # we could actually make the y axis keep it's original height, but for now, we crop to square

    return output

def term_hist(data, bins=20, quantile=0.995):
    assert not np.any(np.isnan(data)), 'term_hist: nan found in data'
    if type(bins) is int:
        bin_locs = np.linspace(np.quantile(data, 1-quantile), np.quantile(data, quantile), num=bins)
    else:
        bin_locs = bins
    counts, bin_edges = np.histogram(data, bins=bin_locs)
    term_bar(counts, bin_edges)

def term_bar(y, x=None):
    import termplotlib
    
    # note x and y are their normal meanings, despite the axes being switched
    y = np.array(y)
    if x is not None:
        x = np.array(x)
    else: x = np.arange(0, y.size+1)

    if np.any(y < 0):
        y -= y.min()
        
    assert x.size == y.size + 1

    # # disable scientific notation on x
    # x = [f'{v}' for v in x]

    term_fig = termplotlib.figure()
    term_fig.hist(y, x, force_ascii=False, orientation="horizontal")
    term_fig.show()

    
def print_memory_use(s=''):
    import psutil
    pid = os.getpid()
    python_process = psutil.Process(pid)
    memoryUse = python_process.memory_info().rss / 2.0**30  # memory use in GB...I think
    print(f'memory use: {memoryUse:.1f}GB', s)

def density_to_pack_frac(density, diameter):
    return np.pi/4 * density * diameter**2

def pack_frac_to_density(pack_frac, diameter):
    return 4/np.pi * pack_frac / diameter**2

    
names = {
    'psiche0': '?',
    'psiche0007': '?',
    'psiche0008': 'solution_mere_10dil_3mu_COOH_NaOH',
    'psiche0009': 'test_flat_long_corr',
    'psiche0010': 'emptyglasscap',
    'psiche0011': 'H2O_glass_cap',
    'psiche0012': 'PS2um_COOH_Au_solution_mere',
    'psiche0013': '',
    'psiche0014': 'vermiculite_1_2um-dil10',
    'psiche0020': 'silice7p75um_sediment_x6p8_z15',
    'psiche0021': 'silice1p7um',
    'psiche0024': 'silice4um_sediment',
    'psiche0026': 'silice1p7um_texp500ms',
    'psiche0027': 'silice1p7um_texp200ms',
    'psiche0028': 'silice1p7um_bottom_texp1s',
    'psiche0029': 'silice0p96_texp500ms',
    'psiche0030': 'silice0p96_texp500ms',
    'psiche0031': 'silice0p96_texp1s',
    'psiche0035': 'PS2um_Au_texp200ms',
    'psiche0036': 'PS2um_Au_texp500ms',
    'psiche0036': 'PS2um_Au_texp1s',    
    'psiche0040': 'silice0p9um_10dil_texp200ms',
    'psiche0041': 'silice0p9um_10dil_texp500ms',
    'psiche0042': 'silice0p9um_10dil_texp1s',
    'psiche0045': 'muscovite_100_200um',
    'psiche0047': 'muscovite_100-200um_time15min-silice4um',
    'psiche0048': 'muscovite 100-200um silica 4um interface',
    'psiche0049': 'muscovite_100-200um_time15min-silice4um',

    # 'psiche0047': 'muscovite_100-200um_time15min-silice4um',
    # 'psiche0048': 'muscovite 100-200um silica 4um interface',
    # 'psiche0049': 'muscovite_100-200um_time15min-silice4um',
}

def name(file):
    if file.startswith('psiche'):
        if file.endswith('_small'):
            file = file[:-6]

        # try:
        #     with open(f'/media/com-psiche/Sans titre/psiche_export_1/{file}/NAME', 'r') as namefile:
        #         name = namefile.read()
        #     return f'{file} {name}'
        # except FileNotFoundError:
        #     pass

        try:
            with open(f'raw_data/psiche/{file}/NAME', 'r') as namefile:
                name = namefile.read()
            return f'{file} {name}'
        except FileNotFoundError:
            pass
    return names.get(file, file)

def colormap(value, min=0, max=1):
    if PLOT_COLOR == 'black':
        return matplotlib.cm.afmhot(np.interp(value, (min, max), (0.25, 0.85)))
    else:
        return matplotlib.cm.afmhot(np.interp(value, (min, max), (0.2, 0.65)))

def colormap_colorbar(min=0, max=1):
    cmap = matplotlib.cm.afmhot
    # min should map to 0.25 and max to 0.85
    interper = scipy.interpolate.interp1d((0.25, 0.85), (min, max), fill_value="extrapolate")
    vmin = interper(0)
    vmax = interper(1)
    print('vmin, vmax', vmin, vmax)
    norm = matplotlib.colors.Normalize(vmin=vmin, vmax=vmax)
    print(norm(0))
    print(norm(19))
    return matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)

    # there is surely a much better solution to this which is to create a custom colormap that has the range you want

def colormap_cool(value, min=0, max=1):
    # return matplotlib.cm.summer(np.interp(value, (min, max), (0, 0.8)))
    return matplotlib.cm.summer(np.interp(value, (min, max), (0, 1)))

def tab_color(i):
    colors = ['tab:blue', 'tab:orange', 'tab:green', 'tab:red', 'tab:purple', 'tab:brown', 'tab:pink', 'tab:grey', 'tab:olive', 'tab:cyan']
    return colors[i % len(colors)]

# class DisplayScript:
#     figs = []

#     def go(self, file_or_files):
#         raise NotImplementedError
    
#     def run(self, *args):
#         self.go(*args)

#         for figdata in self.figs:
#             path = figdata['path'] + '/' + figdata['name']
#             if type(figdata['file_or_files']) is list:
#                 path += '_' + '_'.join(figdata['file_or_files'])
#             else:
#                 path += '_' + figdata['file_or_files']

#             save_fig(figdata['fig']+'.png', path, dpi=figdata['dpi'])

#     def fig(self, path, name, file_or_files, subplots=(1, 1), figsize=None, dpi=100):
#         fig, ax = plt.subplots(*subplots, figsize=figsize)
#         self.figs.append({
#             fig: fig,
#             path: path,
#             name: name,
#             dpi: dpi,
#             file_or_files: file_or_files,
#         })
#         return fig, ax


def rotate_particles(rotation_degrees, particles, width, height):
    th = rotation_degrees / 180 * np.pi
    rotation = np.array([[np.cos(th), -np.sin(th)],[np.sin(th), np.cos(th)]])

    if rotation_degrees % 90 == 45:
        # if it's a 45deg rotation, lets make our life easier by making it square first
        crop = min(width, height)
        particles = crop_particles(particles, crop, crop)
        width  = crop
        height = crop

    particles[:, [0, 1]] = particles[:, [0, 1]] @ rotation # note xys is a view of particles!
        # now we have rotated but we've also probably moved
        # so we find where corners have moved to and move them back
    corners = np.array([
            [0, 0],
            [width, 0],
            [0, height],
            [width, height]
        ])
    new_corners = corners @ rotation
    if rotation_degrees % 90 == 0:
        pass
    elif rotation_degrees % 90 == 45:
        # new_corners is now the midpoints of the sides of the rectangle defined by new_corners
        new_corners = (new_corners[[0, 1, 2, 3], :] + new_corners[[1, 2, 3, 0], :]) / 2

    else:
        raise Exception()
    
    x_offset = new_corners[:, 0].min()
    y_offset = new_corners[:, 1].min()
    particles[:, 0] -= x_offset
    particles[:, 1] -= y_offset
    new_corners[:, 0] -= x_offset
    new_corners[:, 1] -= y_offset

    width  = new_corners[:, 0].max()
    height = new_corners[:, 1].max()
    
    if rotation_degrees % 90 == 45:
        # we need to crop out the particles that didn't make it
        in_x = (0 < particles[:, 0]) & (particles[:, 0] < width)
        in_y = (0 < particles[:, 1]) & (particles[:, 1] < height)
        # print('removing', np.sum(in_x & in_y)/(in_x & in_y).size)
        particles = particles[in_x & in_y, :]

    # assert particles[:, 0].min() >= 0
    # assert particles[:, 1].min() >= 0
    # assert particles[:, 0].max() <= width
    # assert particles[:, 1].max() <= height

    return particles, width, height

def crop_particles(particles, end_x, end_y, start_x=0, start_y=0):
    particles_in_crop = (start_x <= particles[:, 0]) & (particles[:, 0] < end_x) & (start_y <= particles[:, 1]) & (particles[:, 1] < end_y)
    p = particles[particles_in_crop, :]
    p[:, 0] -= start_x
    p[:, 1] -= start_y
    return p

def get_used_window(file, window_size_x, window_size_y):
    # note this does not do crop or anything
    # it just sets max L and min k
    x, y = window_size_x,  window_size_y

    # if file == 'brennan_hydro_010_L1280':
    #    x, y = 640, 640
    # if file == 'brennan_hydro_002_L800' or file == 'eleanorlong001_cropbrennan': # L1600, L800
    #     x, y = 200, 200
    #     # return 287.90280468749995, 361.63744921874996 # same as eleanorlong001
    # if file.startswith('sim_nohydro'):
    #     if 'L1280' in file or 'L640' in file:
    #         x, y = 320, 320

    assert window_size_x % x == 0, f'window_size_x % x = {window_size_x % x}, window_size_x = {window_size_x}, x = {x}'
    assert window_size_y % y == 0, f'window_size_y % y = {window_size_y % y}, window_size_y = {window_size_y}, y = {y}'
    # these ensure when we do f(k, t) we have the proper periodic conditions

    return x, y

def set_legend_handle_size(legend):
    for handle in legend.legend_handles:
        handle.set_markersize(6.0)

def curve_fit(func, x, y, p0=None, sigma=None, absolute_sigma=None, **kwargs):
    """
    :return: popt, perr
    """
    popt, pcov, infodict, mesg, ier = scipy.optimize.curve_fit(
        func,
        x,
        y, 
        p0=p0,
        sigma=sigma,
        absolute_sigma=absolute_sigma,
        check_finite=True,
        full_output=True,
        **kwargs
    )
    print('fit', mesg)
    return popt, np.diag(np.sqrt(pcov))

def calc_pack_frac(particles, particle_diameter, window_size_x, window_size_y, dimension):
    density = calc_density(particles, window_size_x, window_size_y, dimension)
    return calc_pack_frac_from_density(particle_diameter, density)

def calc_pack_frac_from_density(particle_diameter, density):
    pack_frac = np.pi/4 * density * particle_diameter**2
    assert 0 < pack_frac
    assert pack_frac < 1, f'pack_frac = {pack_frac}'
    return pack_frac

def calc_density(particles, window_size_x, window_size_y, dimension):
    t0 = time.time()
    assert np.isfinite(particles).all(), f"only {np.isfinite(particles).sum()} = {np.isfinite(particles).sum()/particles.size:.1%} of particles were finite"

    time_column = dimension
    num_timesteps = len(np.unique(particles[:, time_column]))
    assert np.all(particles[:, time_column] % 1 == 0), f't = {particles[:, time_column]}, that doesnt look like a frame number'
    avg_particles_per_frame = particles.shape[0] / num_timesteps
    density = avg_particles_per_frame / (window_size_x * window_size_y)
    # print('avg part per frame', avg_particles_per_frame)#, 'L^2', orig_width**2)
    if avg_particles_per_frame == 1:
        warnings.warn('found just one particle per frame')

    t1 = time.time()
    if t1 - t0 > 60:
        print(f'calculated density in {t1-t0:.0f}s')
    return density

def add_exponential_index_indicator(ax, exponent, anchor, xlabel, x_limits=None, fontsize=10):
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()

    orders_of_mag = 3
    ax.loglog() # doesn't make sense otherwise
    if x_limits is not None:
        x0, x1 = x_limits
    else:
        x0 = anchor[0] / 10**(orders_of_mag)
        x1 = anchor[0] * 10**(orders_of_mag)
    #     x1 = x_limits[1] / 10**(orders_of_mag)

    # first find the coefficent in front of the exponential
    C = anchor[1] / (anchor[0]**exponent)
    # now use it
    y_func = lambda x: C * x**exponent
    
    y0 = y_func(x0)
    y1 = y_func(x1)
    
    ax.plot([x0, x1], [y0, y1], color=FIT_COLOR, linewidth=0.7)
    
    if ylim[0] < anchor[1] < ylim[1]:
        ax.text(anchor[0]*1.1, anchor[1], f'${xlabel}^{{{exponent}}}$', color=FIT_COLOR, fontsize=fontsize)

    # reset xlim and ylim
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)

def stokes_einstein_D(particle_diameter, T=300, eta=1.75e-3):
    k_B = scipy.constants.k
    #T = 300 # K, current value in libmobility_diffusion
    # T = 273.15 + 21
    # warnings.warn('T=250K is bad! you should get it from the sim!')
    #eta = 1.75e-3 # Pa.s, current value in libmobility_diffusion
    # eta = 1.8e-3
    # isn't Eleanor's viscosity not this?
    r = particle_diameter * 1e-6 / 2 # assumed um
    D =  k_B * T / (6 * np.pi * eta * r) # m^2 / s
    D_um = D * (1e6)**2 # um^2 / s
    return D_um

def stokes_einstein_D_rot(particle_diameter):
    k_B = scipy.constants.k
    T = 290 # K
    eta = 1e-3 # Pa.s
    # isn't Eleanor's viscosity not this?
    r = particle_diameter * 1e-6 / 2 # assumed um
    D =  k_B * T / (8 * np.pi * eta * r**3) # 1 / s. is this rad^2 / s or cycles^2 / s or something else? https://pubs.rsc.org/en/content/articlelanding/2014/sm/c4sm00148f
    return D



def stokes_einstein_v(particle_diameter, particle_material=None, rho_particle=None):
    # https://iopscience.iop.org/article/10.1088/0034-4885/77/5/056602
    # V_particle = 4/3 * np.pi * (particle_diameter/2)**3

    d = particle_diameter * 1e-6 # assumed um

    if particle_material == 'SiO2' or  particle_material == 'Si02':
        rho_particle = 2648 # wikipedia
    elif particle_material == 'PS':
        rho_particle = 1050 # random, not checked
    elif particle_material == 'PS':
        rho_particle = 1050 # random, not checked
    else:
        assert rho_particle is not None, 'you must provide rho_particle if you do not provide particle_material'
        
    rho_water = 1000

    delta_rho = rho_particle - rho_water # kg m^-3
    # m_star = delta_rho * V_particle # kg

    g = 9.81 # gravity, m s^-2
    viscosity = 1e-3 # wikipedia, kg/m/s
    
    v = 2 * delta_rho * g * (d/2)**2 / (9 * viscosity) # m/s
    # force balance of stokes drag, weight, and bouyancy
    v_um = v * 1e6

    return v_um

def gravitational_height(particle_diameter, particle_material=None, rho_particle=None, T=300):

    d = particle_diameter * 1e-6 # assumed um

    if particle_material == 'SiO2' or  particle_material == 'Si02':
        rho_particle = 2648 # wikipedia
    elif particle_material == 'PS':
        rho_particle = 1050 # random, not checked
    elif particle_material == 'PS':
        rho_particle = 1050 # random, not checked
    else:
        assert rho_particle is not None, 'you must provide rho_particle if you do not provide particle_material'
        
    rho_water = 1000

    delta_rho = rho_particle - rho_water # kg m^-3
    # m_star = delta_rho * V_particle # kg

    g = 9.81 # gravity, m s^-2

    mg = delta_rho * g * (4/3) * np.pi * (d/2)**3 # N
    kT = scipy.constants.k * T # J
    return (d/2 + kT / mg) * 1e6 # um


def S_k_zero(phi):
    return (1 - phi)**3 / (1 + phi)

def copy_not_stack(data):
    # return a copy of the npz minus the 'data' entry
    
    newdata = dict() # can't assign to npz dict so we copy it
    for key in data: # copy data to newdata except data['particles'] cause we wanna save RAM
        if key == 'stack':
            pass
        else:
            newdata[key] = data[key]

    return newdata

def copy_not_particles(data):
    # return a copy of the npz minus the 'particles' entry
    
    newdata = dict() # can't assign to npz dict so we copy it
    for key in data: # copy data to newdata except data['particles'] cause we wanna save RAM
        if key == 'particles':
            pass
        else:
            newdata[key] = data[key]

    return newdata

def periodic_unwrap(particles, num_dimensions, columns_to_unwrap, unwrap_size, quiet=False):
    assert len(unwrap_size) == len(columns_to_unwrap)
    unwrap_size = np.array(unwrap_size)
    columns_to_unwrap = np.array(columns_to_unwrap)
    assert particles.shape[1] == num_dimensions + 2, f'particles should have time and ID columns at the end (particles.shape[1] = {particles.shape[1]} != num_dimensions + 2 = {num_dimensions + 2})'

    for column_i, column in enumerate(columns_to_unwrap):
        column_range = particles[:, column].max() - particles[:, column].min()
        assert column_range <= unwrap_size[column_i], f'column {column} has a range of {column_range} but you specified it should unwrap by {unwrap_size[column_i]}'

    time_column = num_dimensions
    id_column = num_dimensions + 1

    assert time_column not in columns_to_unwrap
    assert id_column not in columns_to_unwrap

    particles_per_frame = np.bincount(particles[:, time_column].astype('int'))
    assert np.all(particles_per_frame == particles_per_frame[0]), f'particles_per_frame = {particles_per_frame}'
    num_particles_per_frame = int(particles_per_frame[0])

    num_timesteps = particles.shape[0] / num_particles_per_frame
    assert num_timesteps % 1 == 0
    num_timesteps = int(num_timesteps)

    # sort by ID then time
    print('sorting')
    t0 = time.time()
    # particles = particles[np.lexsort((particles[:, time_column], particles[:, id_column]))]
    # chatgpt says the below is faster and more memory-efficient
    particles = particles[np.argsort(particles[:, time_column], kind='mergesort')]
    particles = particles[np.argsort(particles[:, id_column], kind='mergesort')]
    # this is gonna be slow but as it's a simulation we could use the fact we know where each row is to come up with a better way

    t1 = time.time()
    if t1 - t0 > 60:
        print(f'sorted in {t1 - t0:.0f}s')
    
    print('copying array')
    particles_new = np.copy(particles)
    print('copied array')

    for particle in tqdm.trange(num_particles_per_frame, desc='periodic unwrapping', disable=quiet):
        
        this_particle = particles_new[particle*num_timesteps:(particle+1)*num_timesteps, :]
        assert np.all(this_particle[:, id_column] == particle)

        unwrap_single_particle(columns_to_unwrap, unwrap_size, time_column, num_timesteps, particles_new, particle)
    # progress.close()

    return particles_new

@numba.njit
def unwrap_single_particle(columns_to_unwrap, unwrap_size, time_column, num_timesteps, particles_new, particle):
    # strategy is to find each time a particle jumps way too far, and then add or subtract the window size to fix
    last_coord = np.full(len(columns_to_unwrap), np.nan, dtype=particles_new.dtype) # need to formally define this for numba
    
    for t in range(num_timesteps):
        row_i = particle*num_timesteps + t
        assert particles_new[row_i, time_column] == t
            
        coord = particles_new[row_i, columns_to_unwrap]


        if t > 0:
            coord_change = coord - last_coord

            for column_i, column in enumerate(columns_to_unwrap):
                while_protect = 0
                while coord_change[column_i] > unwrap_size[column_i]/2:
                    particles_new[row_i, column] -= unwrap_size[column_i]
                        
                        # recalculate the change - if it is more than one window over we will need to do this multiple times
                    coord_change = particles_new[row_i, columns_to_unwrap] - last_coord
                        # print(f't={t}', 'moved', particles[row_i, 3], 'down in', 'xy'[dimension])

                    while_protect += 1
                    assert while_protect < 1e4
                while_protect = 0
                while coord_change[column_i] < -unwrap_size[column_i]/2:
                    particles_new[row_i, column] += unwrap_size[column_i]
                        
                        # recalculate the change - if it is more than one window over we will need to do this multiple times
                    coord_change = particles_new[row_i, columns_to_unwrap] - last_coord
                        # print(f't={t}', 'moved', particles[row_i, 3], 'up in', 'xy'[dimension])
                    while_protect += 1
                    assert while_protect < 1e4

            # assert np.all(np.abs(coord_change) < unwrap_size/2), f'this coord={particles_new[row_i, columns_to_unwrap]}, last_coord={last_coord}, unwrap_size={unwrap_size}' # numba asserts must be constant strings
            assert np.all(np.abs(coord_change) < unwrap_size/2), f'np.abs(coord_change) < unwrap_size/2 failed'

        last_coord = particles_new[row_i, columns_to_unwrap]

def save_particles(file, particles, particles_labels, time_step=None, window_size_x=None, window_size_y=None, **kwargs):
    # we could drop the ID column here
    save_particles_internal(f'particle_detection/data/particles_{file}.npz', particles, particles_labels, time_step, window_size_x=window_size_x, window_size_y=window_size_y, **kwargs)

def save_trajs(file, particles, particles_labels, time_step=None, window_size_x=None, window_size_y=None, **kwargs):
    
    id_column = get_particles_column('id', particles_labels=particles_labels)
    particles[:, id_column] -= particles[:, id_column].min() # make zero-based

    save_particles_internal(f'particle_linking/data/trajs_{file}.npz', particles, particles_labels, time_step, window_size_x=window_size_x, window_size_y=window_size_y, **kwargs)

def save_particles_internal(filepath, particles, particles_labels, time_step, window_size_x=None, window_size_y=None, **kwargs):
    # we should do some proper parameter checking here
    x_column  = get_particles_column('x',  particles_labels=particles_labels)
    y_column  = get_particles_column('y',  particles_labels=particles_labels)
    t_column  = get_particles_column('t',  particles_labels=particles_labels)

    if window_size_x is None:
        window_size_x = particles[:, x_column].max()
    if window_size_y is None:
        window_size_y = particles[:, y_column].max()

    if time_step is None:
        assert 'time_step' in kwargs, 'you must provide time_step either as a parameter or as a kwarg'

    if 'density' not in kwargs:
        kwargs['density'] = calc_density(particles, window_size_x, window_size_y, particles_num_dimensions({'particles_labels': particles_labels}))
    
    if 'pack_frac' not in kwargs and 'particle_diameter' in kwargs:
        kwargs['pack_frac'] = calc_pack_frac(particles, kwargs['particle_diameter'], window_size_x, window_size_y, particles_num_dimensions({'particles_labels': particles_labels}))

    assert np.all(particles[:, x_column] >= 0),             f'min x = {particles[:, x_column].min()}'
    assert np.all(particles[:, x_column] <= window_size_x), f'max x = {particles[:, x_column].max()}, window_size_x = {window_size_x}'
    assert np.all(particles[:, y_column] >= 0),             f'min y = {particles[:, y_column].min()}'
    assert np.all(particles[:, y_column] <= window_size_y), f'max y = {particles[:, y_column].max()}, window_size_y = {window_size_y}'

    num_timesteps = int(particles[:, t_column].max())
    kwargs['max_time_hours'] = num_timesteps * time_step / 60 / 60
    
    particles[:, t_column ] -= particles[:, t_column ].min() # make zero-based

    save_data(filepath, particles=particles, particles_labels=particles_labels, time_step=time_step, 
              window_size_x=window_size_x, window_size_y=window_size_y,
              **kwargs)
    
def rsync(filepath_remote, filepath_local, manual=False, quiet=False):
    rsync_command = ['rsync', f'cartera@login.mesu.sorbonne-universite.fr:{filepath_remote}', filepath_local, '--progress']
    if manual:
        print('please run, in a new terminal:')
        print(' '.join(rsync_command))
        input()
    else:
        if not quiet: print('launching', ' '.join(rsync_command))
        subprocess.run(rsync_command, check=True)

def get_particles_column(column_name, data=None, particles_labels=None, dimension=None):
    """
    get the index of the given column name in a particles array.
    provide either data (which should contain 'particles_labels' or 'dimension'),
    or provide particles_labels or dimension directly.
    """
    assert (data is not None) or (particles_labels is not None) or (dimension is not None), 'you must provide either data, particles_labels, or dimension'

    if data:
        if 'particles_labels' in data:
            particles_labels = data['particles_labels']
        elif 'dimension' in data:
            dimension = data['dimension']

    if particles_labels is not None:
        particles_labels = np.array(particles_labels)
        column_index = np.where(particles_labels == column_name)
        assert len(column_index[0]) == 1, f'column_name {column_name} not found in particles_labels {particles_labels}'
        return column_index[0][0]
    
    elif dimension is not None:
        # legacy
        return {
            'x': 0,
            'y': 1,
            'z': 2 if dimension == 3 else np.nan,
            't': dimension,
            'id': dimension + 1,
        }[column_name]
    
    else:
        # even more legacy
        return {
            'x': 0,
            'y': 1,
            't': 2,
            'id': 3,
        }[column_name]
    
def particles_has_z(data):
    """
    Does this data include z coordinates?
    """
    return particles_num_dimensions(data) == 3


def particles_num_dimensions(data):
    """
    How many translational dimensions in the given dataset?
    """
    if 'particles_labels' in data:
        return 3 if 'z' in data['particles_labels'] else 2
    
    elif 'dimension' in data:
        return data['dimension']
    
    else:
        raise Exception('cannot determine number of dimensions')



def format_time(t):
    if t < 1:
        return f'{t*1000:.0f}ms'
    elif t < 60:
        return f'{t:.0f}s'
    elif t < 60 * 60:
        return f'{t/60:.0f}m'
    else:
        return f'{t/(60*60):.0f}h'
