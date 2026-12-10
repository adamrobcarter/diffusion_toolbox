import common
import stepsize.stepsize
import scipy.stats
import numpy as np
import tqdm
import matplotlib.pyplot as plt

def go(file, yax, xax, yvelax=None, quantile_y=0.002, quantile_x=0.002, logy=False, nbins=30, show_mean=False):
    data = common.load(f'particle_linking/data/trajs_{file}.npz')

    # what happened to discarding trajectories shorter than 10?

    particles = data['particles']
    time_step = data['time_step']

    crop_left=250 
    crop_right=980 # 1330 - 250
    
    # version that doesn't need reshaping - probably slower but a lot less memory
    assert particles[:, 3].min() == 0

    # need the data are sorted by particle ID
    particles = particles[particles[:, 3].argsort()]
    
    num_particles = int(particles[:, 3].max()) + 1
    num_timesteps = int(particles[:, 2].max()) + 1
    print(f'{num_particles} particles, {num_timesteps} timesteps')

    progress = tqdm.tqdm(total=num_particles)

    start_index = 0
    current_id = 0
    skipped = 0
    out_of_crop = 0
    in_crop = 0

    all_steps_x = np.full(particles.shape[0] - num_particles, np.nan)
    all_steps_y = np.full(particles.shape[0] - num_particles, np.nan)
    all_steps_next_index = 0

    all_velocities_y  = np.full(particles.shape[0] - num_particles, np.nan)
    # this is a way of making a weighted average of the velocity per trajectory (not step size per step)

    trajectory_lengths = []

    while start_index < particles.shape[0]-1:
        current_id = particles[start_index, 3]
        end_index = start_index + 1
        # print(start_index, end_index, particles.shape[0])
        # find the index of the last row that has this particle ID
        while end_index < particles.shape[0] and particles[end_index, 3] == current_id:
            end_index += 1

        data_this_particle = particles[start_index:end_index, :]
        assert np.all(data_this_particle[:, 3] == current_id)
        
        # now sort by time
        data_this_particle = data_this_particle[data_this_particle[:, 2].argsort()]

        if data_this_particle.shape[0] == 0:
            pass

        else:
            # assert data_this_particle[0, 2] == 0
            # num_timesteps_this_particle = int(data_this_particle[:, 2].max()) + 1
            num_timesteps_this_particle = int(data_this_particle[-1, 2]) + 1
            # print(num_timesteps_this_particle, data_this_particle.shape)
            # print(data_this_particle)
            # [print(data_this_particle[i, :]) for i in range(data_this_particle.shape[0])]
            # print(num_timesteps_this_particle, data_this_particle.shape[0])
            if num_timesteps_this_particle != data_this_particle.shape[0]:
                # this means that the timestep was non-contiguous
                skipped += 1
            
            else:

                if np.all(data_this_particle[1:, 0] > crop_left) and np.all(data_this_particle[1:, 0] < crop_right):
                    x_steps = data_this_particle[1:, 0] - data_this_particle[:-1, 0]
                    y_steps = data_this_particle[1:, 1] - data_this_particle[:-1, 1]

                    # steps = np.sqrt(x_steps**2 + y_steps**2)
                    # assert not np.any(np.isnan(steps))

                    all_steps_x[all_steps_next_index:all_steps_next_index+x_steps.size] = x_steps
                    all_steps_y[all_steps_next_index:all_steps_next_index+x_steps.size] = y_steps
                    all_velocities_y[all_steps_next_index:all_steps_next_index+x_steps.size] = y_steps.mean()
                    all_steps_next_index += x_steps.size
                    in_crop += 1

                    trajectory_lengths.append(data_this_particle.shape[0])

                else:
                    out_of_crop += 1

        progress.update()
        start_index = end_index
    progress.close()

    print(f'skipped {skipped/num_particles:.2f}')
    print(f"cropped away {out_of_crop/(out_of_crop+in_crop):.3f}")

    all_steps_x = all_steps_x[:all_steps_next_index]
    all_steps_y = all_steps_y[:all_steps_next_index]
    all_velocities_y = all_velocities_y[:all_steps_next_index]

    all_steps_x      /= time_step
    all_steps_y      /= time_step
    all_velocities_y /= time_step

    print("x steps:")
    common.term_hist(all_steps_x)
    print("y steps:")
    common.term_hist(all_steps_y)
    print("y speed:")
    common.term_hist(all_velocities_y, quantile=0.999)

    print(f"step x  = {all_steps_x.mean():.3f} +- {all_steps_x.std():.3f}")
    print(f"step y  = {all_steps_y.mean():.3f} +- {all_steps_y.std():.3f}")
    print(f"speed y = {all_velocities_y.mean():.3f} +- {all_velocities_y.std():.3f}")

    if logy:
        yax.semilogy()
        xax.semilogy()

    all_steps_y      *= -1
    all_velocities_y *= -1

    yrange = (np.quantile(all_steps_y, quantile_y), np.quantile(all_steps_y, 1-quantile_y))
    xrange = (np.quantile(all_steps_x, quantile_x), np.quantile(all_steps_x, 1-quantile_x))
    bins_width_x = (xrange[1] - xrange[0]) / nbins
    bins_width_y = (yrange[1] - yrange[0]) / nbins
    bins_x = np.arange(all_steps_x.min(), all_steps_x.max() + bins_width_x, bins_width_x)
    bins_y = np.arange(all_steps_y.min(), all_steps_y.max() + bins_width_y, bins_width_y)
    ycount, ybins, _ = yax.hist(all_steps_y, bins=bins_y, density=True)
    xcount, xbins, _ = xax.hist(all_steps_x, bins=bins_x, density=True)

    print('xcount', np.histogram(all_steps_x, bins=bins_x)[0])

    x_bin_centers = (xbins[:-1] + xbins[1:]) / 2
    y_bin_centers = (ybins[:-1] + ybins[1:]) / 2

    # x fitting
    unnormalised_gaussian = lambda x, A, mu, sigma: A * np.exp(-(x-mu)**2/(2*sigma**2))
    normalised_gaussian = lambda x, mu, sigma: 1/(sigma * np.sqrt(2*np.pi)) * np.exp(-(x-mu)**2/(2*sigma**2))
    gaussian = normalised_gaussian
    p, perr = common.curve_fit(gaussian, x_bin_centers, xcount, p0=(all_steps_x.mean(), all_steps_x.std()))
    x_th = np.linspace(*xrange, 200)
    Dx = p[1]**2 / (2*time_step)
    print(f'Dx = {Dx:.3f}')
    if 'particle_diameter' in data:
        print(f'D_SE = {common.stokes_einstein_D(data["particle_diameter"])}')

    ylim = xax.get_ylim()
    xax.plot(x_th, gaussian(x_th, *p), color='tab:orange', alpha=0.6)
    xax.set_ylim(ylim)
    print('x kurtosis', scipy.stats.kurtosis(all_steps_x))
    print('x skewness', scipy.stats.skew(all_steps_x))

    xax.set_xlim(xrange)

    # y fitting
    lognormal = lambda x, A, mu, sigma: A * np.exp(-(np.log(x)-mu)**2/(2*sigma**2)) / x
    lognormal = lambda x, A, mu, sigma, x0: A * np.exp(-(np.log(x-x0)-mu)**2/(2*sigma**2)) / (x-x0)
    
    y_th = np.linspace(*yrange, 2000)
    ylim = yax.get_ylim()

    x_min = y_bin_centers[ycount > 0].min()   # ignore empty bins
    # Bounds: x0 must stay below x_min to keep (x - x0) > 0
    bounds = (
        [0,      -np.inf, 1e-6,  -np.inf],   # lower
        [np.inf,  np.inf, np.inf, x_min - 1e-9]  # upper
    )
    try:
        p, perr = common.curve_fit(lognormal, y_bin_centers, ycount, bounds=bounds)
        yax.plot(y_th, lognormal(y_th, *p), color='tab:orange', alpha=0.6)
    except:
        print("Failed to fit lognormal distribution")

    print('y skewness', scipy.stats.skew(all_steps_y))
    yax.set_ylim(ylim)
    
    if 'particle_diameter' in data:
        v_stokes_einstein = common.stokes_einstein_v(data.get('particle_diameter'), rho_particle=1900)
        # yax.axvline(v_stokes_einstein, color='tab:green')
    else:
        v_stokes_einstein = 0
    
    yax.set_xlim(min(0, yrange[0]), max(yrange[1], v_stokes_einstein))
    
    if yax.get_xlim()[0] < 0:
        yax.axvline(0, color='black', linestyle=':')
    xax.axvline(0, color='black', linestyle=':')

    if '0023_0000_0002' in file:
        all_steps_y = all_steps_y[all_steps_y > 26]

        
    yax.axvline(all_steps_y.mean(), color='#9cd9ff')
    xax.axvline(all_steps_x.mean(), color='#9cd9ff')

    if yvelax is not None:
        yvelax.hist(all_velocities_y, bins=30, density=True)

    yax.set_xlabel(r'longitudinal velocity ($\mathrm{\mu m/s}$)')
    xax.set_xlabel(r'transverse velocity ($\mathrm{\mu m/s}$)')
    yax.set_ylabel('probability density')


    print('trajectory lengths')
    common.term_hist(np.array(trajectory_lengths))
    dt = data['time_step']
    print(f'traj lengths num {len(trajectory_lengths)} min {np.min(trajectory_lengths)*dt}s, max {np.max(trajectory_lengths)*dt}s')
    print(f'mean {np.mean(trajectory_lengths):.0f} frames = {np.mean(trajectory_lengths)*dt:.0f}s')
    print(f'median {np.median(trajectory_lengths):.0f} frames = {np.median(trajectory_lengths)*dt:.0f}s')

    common.save_data(f'visualisation/data/velocities_{file}.npz',
        x_step = all_steps_x.mean(),
        x_step_std = all_steps_x.std(),
        y_step = all_steps_y.mean(),
        y_step_std = all_steps_y.std(),
        y_speed = all_velocities_y.mean(),
        y_speed_std = all_velocities_y.std(),
        num_points = all_velocities_y.size,

        particle_diameter = data['particle_diameter'],
        time_step = data['time_step'],
    )

if __name__ == '__main__':
    for file in common.files_from_argv('particle_linking/data/', 'trajs_'):
        
        fig, (yax, xax, yvelax) = plt.subplots(1, 3, figsize=(9, 3.2))
        go(file, yax, xax, yvelax, logy=True, show_mean=True)
        common.save_fig(fig, f'stepsize/figures/steps_{file}.png')