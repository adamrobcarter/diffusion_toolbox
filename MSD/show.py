import matplotlib.pyplot as plt
import common
import numpy as np
import scipy.optimize
import matplotlib.ticker

SHOW_NOLOG_SHORTTIME = False
NOLOG_SHORTTIME_END = 500
SHOW_ERRORBARS = True

def go(file, ax, show_errorbars=False, SHOW_FIT=False, SHOW_SHORT_FIT=True, SHOW_LONG_FIT=False,
       quiet=False, crop_end=False, index_exp=np.index_exp[1:], color=None, markersize=8):
    data = common.load(f'MSD/data/msd_{file}.npz')
    msd = data['msd']
    msd_unc = data['msd_unc']
    t = data['t']
    print('t[:10]', t[:10])

    if crop_end:
        t = t[:crop_end]
        msd = msd[:crop_end]
        msd_unc = msd_unc[:crop_end]

    if not quiet: print('nan', common.nanfrac(msd))
    
    t_indexes = np.arange(0, msd.size)
    n = (msd.size-1) / t_indexes
    msd_unc = msd_unc / np.sqrt(n)
    # ^^ this is based on thinking about how many independent measurements there are

    # ax.errorbar(t[1:], msd[1:], msd_unc[1:], linestyle='none', marker='none', color='lightskyblue')
    
    print('t[index_exp].shape', t[index_exp].shape, 'msd[index_exp].shape', msd[index_exp].shape, 'msd_unc[index_exp].shape', msd_unc[index_exp].shape)
    ax.plot(t[index_exp], msd[index_exp], marker='.', markersize=markersize, linestyle='none', color=color)#, label='observations')
    if show_errorbars:
        ax.fill_between(t[index_exp], msd[index_exp]-msd_unc[index_exp], msd[index_exp]+msd_unc[index_exp], alpha=0.2, color=color)

    # ax.set_xlim(t[1]*0.8, t[-1]/0.8)
    # ax.set_xlim(0, 20)
    # ax.set_ylim(0, 0.04)
    if SHOW_NOLOG_SHORTTIME:
        end = min(NOLOG_SHORTTIME_END, t.size-1)
        ax.set_xlim(0, t[end])
        ax.set_ylim(0, msd[end])
    else:
        ax.loglog()
        ax.set_ylim(msd[1:].min()*0.6, msd.max()/0.8)

    # ax.set_ylabel(r'$\langle r(t)^2 \rangle$ ($\mathrm{\mu m}^2$)')
    ax.set_ylabel(r'$\langle \Delta r(t)^2 \rangle$ (\si{\micro\meter\squared})') # might need matplotlib.rcParams['text.latex.preamble'] = r'\usepackage{siunitx}'
    ax.set_xlabel('$t$ (s)')

    if not quiet: print(f'<x>({t[1]}) = {np.sqrt(msd[1])/0.288:.3g} * 0.288um') # <x>({t[32]}) = {np.sqrt(msd[32])/0.288} * 0.288um'
    
    # common.save_fig(fig, f'/home/acarter/presentations/cin_first/figures/msd_nofit_{file}.pdf', hide_metadata=True)
    
    fits = fit_msd(t, msd, msd_unc)

    if not quiet: print('first D =' + common.format_val_and_unc(fits['first']['D'], fits['first']['D_unc'], sigfigs=3))
    if sigma := data.get('particle_diameter'):
        D_SE = common.stokes_einstein_D(sigma)
        if not quiet: print('         =' + common.format_val_and_unc(fits['first']['D']/D_SE, fits['first']['D_unc']/D_SE, sigfigs=3) + ' * D_SE')


    if t.size > 100:
        if SHOW_FIT:
            ax.plot(fits['full']['t'], fits['full']['MSD'], color=common.FIT_COLOR, linewidth=1, label='fit')
        if not quiet: print('fit D=' + common.format_val_and_unc(fits['full']['D'], fits['full']['D_unc'], sigfigs=3))

        if SHOW_SHORT_FIT:
            ax.plot(fits['short']['t'], fits['short']['MSD'], color=common.FIT_COLOR, linewidth=1, label='short fit')
        if not quiet: print('fit short D=' + common.format_val_and_unc(fits['short']['D'], fits['short']['D_unc'], sigfigs=3))

        if SHOW_LONG_FIT:
            ax.plot(fits['long']['t'], fits['long']['MSD'], color=common.FIT_COLOR, linewidth=1, label='long fit')
        if not quiet: print('fit long D=' + common.format_val_and_unc(fits['long']['D'], fits['long']['D_unc'], sigfigs=3))

    # ax.hlines(data.get('window_size_x')**2, *ax.get_xlim(), label='window size', color='black', linestyle='dotted')


    # go from D to get height (assuming it's above a wall)
    if 'pack_frac' in data:
        import rigiddynamics
        a = data['particle_diameter'] / 2
        z = np.linspace(1.0, 5.0, num=1000) * a
        lub_corr = 1 - 0.85 * data['pack_frac']
        print(f'lubrication correction = {lub_corr:.3f}')
        wall_corr = rigiddynamics.theory.Dt_correction_para(a/z)
        D_SE = common.stokes_einstein_D(data['particle_diameter'])
        print('D_SE', D_SE, 'lub_corr', lub_corr, 'D_SE * lub_corr', D_SE * lub_corr)
        # print('D_SE estimated', fits['first']['D'] / lub_corr)
        D = lub_corr * wall_corr * D_SE
        height = np.interp(fits['first']['D'], D, z)
        
        if height <= z.min() or height >= z.max():
            if not quiet:
                print('height is outside of interpolation range, cannot determine height above wall')
        else:
            height_unc = (fits['first']['D_unc'] / fits['first']['D']) * height
            if not quiet:
                print(f'height above wall = {common.format_val_and_unc(height, height_unc, latex=False, sigfigs=3)} um')
                print(f'                  = {common.format_val_and_unc(height/a, height_unc/a, latex=False, sigfigs=3)} a')
                print(f'gap = {common.format_val_and_unc(height - a, height_unc, latex=False, sigfigs=3)} um')
                print(f'    = {common.format_val_and_unc((height - a)/a, height_unc/a, latex=False, sigfigs=3)} a')
                
                if file.startswith('eleanor'):
                    kBT = scipy.constants.k * 298
                    mg = 4/3*np.pi*(a*1e-6)**3 * (1510 - 970) * scipy.constants.g # values from Eleanor in Slack/Soft Matter SI
                    print(f'kBT/mg = {kBT/mg*1e6:.3f} um')

    # ax.legend()
    ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, numticks=999))
    ax.grid(alpha=0.3)

    metadata = dict(
        particle_diameter=data.get('particle_diameter'),
        pack_frac_given  =data.get('pack_frac_given'),
        pack_frac        =data.get('pack_frac'),
        pixel_size       =data.get('pixel_size'),
        window_size_x    =data.get('window_size_x'),
        window_size_y    =data.get('window_size_y'),
        density          =data.get('density'),
        N_particles      =data.get('N_particles'),
    )

    if 'window_size_x' in data and data['window_size_x']:
        t_diffuse_window = data.get('window_size_x')**2 / (2*2*fits['first']['D'])
        print(f'time to diffuse across window = {t_diffuse_window/60/60:.1f}hr')

    if t.size > 100:
        common.save_data(f'visualisation/data/Ds_from_MSD_{file}',
            Ds=[fits['full']['D']], D_uncs=[fits['full']['D_unc']], labels=[''],
            **metadata
        )
        common.save_data(f'visualisation/data/Ds_from_MSD_short_{file}',
            Ds=[fits['short']['D']], D_uncs=[fits['short']['D_unc']], labels=[''],
            **metadata
        )
        common.save_data(f'visualisation/data/Ds_from_MSD_long_{file}',
            Ds=[fits['long']['D']], D_uncs=[fits['long']['D_unc']], labels=[''],
        **metadata
        )
    common.save_data(f'visualisation/data/Ds_from_MSD_first_{file}',
        Ds=[fits['first']['D']], D_uncs=[fits['first']['D_unc']], labels=[''],
        **metadata
    )

def fit_msd(t, msd, msd_unc):
    ret = {}

    if t.size > 100:
        ####### full fit #######
        fitting_points = common.exponential_indices(t)
        func = lambda t, D: 4*D*t
        popt, pcov = scipy.optimize.curve_fit(func, t[fitting_points], msd[fitting_points])

        t_th = np.logspace(np.log10(t[fitting_points[0]]), np.log10(t[fitting_points[-1]]))
        fit = func(t_th, *popt)
        ret['full'] = {
            'D': popt[0],
            'D_unc': np.sqrt(pcov[0, 0]),
            't': t_th,
            'MSD': fit,
        }
        # print(f'full  fit: D={popt[0]:.4f}')

        ######### short fit ##########
        fitting_points_short = range(1, min(10, t.size-1))
        func_short = lambda t, D: 4*D*t
        popt_short, pcov_short = scipy.optimize.curve_fit(func_short, t[fitting_points_short], msd[fitting_points_short])
        
        t_th_short = np.logspace(np.log10(t[fitting_points_short[0]]), np.log10(t[fitting_points_short[-1]]))
        fit_short = func_short(t_th_short, *popt_short)
        ret['short'] = {
            'D': popt_short[0],
            'D_unc': np.sqrt(pcov_short[0, 0]),
            't': t_th_short,
            'MSD': fit_short,
        }
        # print(f'short fit: D={popt_short[0]:.4f}')

        ######### long fit ###########
        fitting_points_long = common.exponential_integers(t.size//10, t.size-1)
        func_long = lambda t, D, a: 4*D*t + a
        popt_long, pcov_long = scipy.optimize.curve_fit(func_long, t[fitting_points_long], msd[fitting_points_long])
        
        t_th_long = np.logspace(np.log10(t[fitting_points_long[1]]), np.log10(t[fitting_points_long[-1]]))
        fit_long = func_long(t_th_long, *popt_long)
        ret['long'] = {
            'D': popt_long[0],
            'D_unc': np.sqrt(pcov_long[0, 0]),
            't': t_th_long,
            'MSD': fit_long,
        }
        # print(f'long  fit: D={popt_long[0]:.4f}')

    # assert msd[1] > 0, f'msd[:3] = {msd[:3]}'
    print('disabled assertion on msd[1] > 0')
    first_point_D = msd[1] / (2 * 2 * t[1])
    first_point_D_unc = msd_unc[1] / (2 * 2 * t[1])
    ret['first'] = {
        'D': first_point_D,
        'D_unc': first_point_D_unc
    }



    # print(f'first p  : D={first_point_D:.4f}')

    return ret

if __name__ == '__main__':
    for file in common.files_from_argv('MSD/data', 'msd_'):
        fig, ax = plt.subplots(1, 1, figsize=(4.5, 4))

        go(file, ax, show_errorbars=SHOW_ERRORBARS)
        
        filename = f'msd_{file}'
        # if SHOW_FIT:
        #     filename += '_fit'
        common.save_fig(fig, f'MSD/figures_png/{filename}.png')
        