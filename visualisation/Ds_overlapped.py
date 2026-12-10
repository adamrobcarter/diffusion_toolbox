import common
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker
import sys, warnings, os
import scipy.special

import visualisation.Ds_overlapped_mult

D0_SOURCE = 'MSD_first'
# D0_SOURCE = 'MSD_short
YLIM = (3e-2, 5e-2)

if __name__ == '__main__':
    argparser = common.argparser()
    argparser.add_argument('--against_k', action='store_true', help='Plot against k instead of L')
    args = argparser.parse_args()
    plot_against_k = args.against_k

    for file in args.files:
        fig, ax = plt.subplots(1, 1, figsize=(5.5, 4.5))

        sources = [
                # 'MSD_first',
                #   'MSD_long',
                #   'D0Sk', 
                #   'MSD_short',
                #   'D0Sk_theory',
                # 'D0_theory',
                #   'DDM',
                #   'dominiguez_theory',
                #   'panzuela_theory',
                #   'f_D1', 'f_D2',
                #   'f', 'f_short', 'f_long', 
                #   'f_first',
                # 'f_short',
                # 'f_long',
                # 'f',
                'f_first',
                # 'f_first_first',

                # 'f_t1',
                # 'f_t4',
                # 'f_t16',
                # 'f_t64',
                # 'f_t256',
                # 'f_t1024',
                # 'f_t4096',
                # 'f_t16384',
                # 'f_t65536',

                # 'f_t0.5'
                # 'f_t2',
                # 'f_t8',
                # 'f_t32',
                # 'f_t128',
                # 'f_t512',
                # 'f_t2048',

                # 'F_first32_first',
                # 'F_s',
                # 'F_s_first',
                # 'F_s_long',
                #   'boxcounting_shorttime',
                    # 'boxcounting_first_quad',
                    # 'boxcounting_collective_var',
                #   'timescaleint_',
                #   'timescaleint_nmsdfitinter',

                #   'timescaleint_nofit_cropped_var',
                #   'C_N_simplefit_var',
                # #   'timescaleint_nofit_var',
                #   'timescaleint_fixexponent_var',
                #   'timescaleint_var',

                #   'timescaleint_nofit_cropped_sDFT',
                #   'timescaleint_fixexponent_cutoff',
                # 'timescaleint_fixexponent_var',
                # 'timescaleint_fixexponent_sDFT',
                # 'timescaleint_fixexponent_target_fixexponent',
                #   'timescaleint_nofit_cropped_noshort_var',
                #   'timescaleint_nofit_cropped_nmsdfitinter',
                #   'MSD_centre_of_mass_proximity',
                # 'D_of_L_theory',
                # 'D_of_L_theory_Lh',
                # 'NtN0_first',
                # 'NtN0_fit',
                # 'F_s_first',

                # 'f_t10',
                # 'f_t40',
                # 'f_t160',
                # 'f_t640',
                # 'f_t2560',

                # 'DDM'
            ]

        colors = iter([common.colormap(i/len(sources)) for i in range(len(sources))])

        visualisation.Ds_overlapped_mult.go(
            [dict(
                file=file,
                source=source,
                color=next(colors),
            ) for source in sources],
            ax      = ax,
            plot_against_k=plot_against_k,
            # logarithmic_y=True, output_filename=filename,
            legend_fontsize=8,
            # linestyles = ['-']*len(sources),
            allow_rescale_x=True,
            show_twin_k_axis=False,
            )
        # ax.set_ylim(0.6, 16)
        # ax.semilogy()

        if YLIM:
            ax.set_ylim(YLIM)

        # common.add_exponential_index_indicator(ax, -1/2, (1, 1), 'k')   
        # common.add_exponential_index_indicator(ax, -1, (0.8, 1), 'k')    
        # common.add_exponential_index_indicator(ax, -2, (0.8, 1), 'k') 
        
        ax.set_title(file)   
        
        common.save_fig(fig, f'visualisation/figures_png/Ds_overlapped_{file}.png')


        # go(file, ['MSD_short', 'boxcounting_collective', 'timescaleint_nofit', 'timescaleint', 'C_N_simplefit'],
        #     PLOT_AGAINST_K=False, TWO_PI=True, logarithmic_y=True)

        # go(file, ['MSD_short', 'D0Sk', 'f', 'f_short', 'f_long'],
        #     PLOT_AGAINST_K=True, TWO_PI=True, logarithmic_y=True)



"""

SHOW_TWIN_K_AXIS = False
ERRORBAR_ALPHA = 0.4
LABELS_ON_PLOT = False
LABELS_ON_PLOT_FONTSIZE = 7
LEGEND_FONTSIZE = 7
PREVENT_Y_RESCALING = False
YLIM = None
DEFAULT_FIGSIZE = (6, 5)
"""
source_names = {
    'DDM': 'DDM',
    'DDM_short': 'DDM short',
    'DDM_long': 'DDM long',
    'f': '$f(k, t)$',
    'Fs': '$F_s(k, t)$',
    'f_short': '$f(k, t)$ short',
    'Fs_short': r'$F_s(k, \mathrm{short})$',
    'f_long': '$f(k, t)$ long',
    'f_first': '$f(k, t)$ first point',
    'Fs_long': r'$F_s(k, \mathrm{long})$',
    'boxcounting': 'counting full fit',
    'MSD': 'MSD',
    'MSD_short': 'MSD',
    'MSD_long': 'MSD long time',
    'MSD_first': 'MSD first',
    'MSD_centre_of_mass_onepoint': 'MSD CoM',
    'MSD_centre_of_mass_proximity': 'MSD CoM prox',
    'boxcounting_shorttime': 'Countoscope short time fit',
    'boxcounting_first_quad': 'Countoscope first point',
    'boxcounting_collective': 'Countoscope full fit',
    'timescaleint': 'timescale integral',
    'timescaleint_nofit': 'timescale integral (no fit)',
    'D0Sk': r'$D_{MSD}/S(k)$',
    'D0Sk_theory': r'$D(k)$ theory (no hydro)',
    'C_N_simplefit': '$C_N$ fit',
    'D_of_L_theory': '$D(L)$ theory (no hydro)',
}

colors = {
    'DDM_short': 'tab:purple',
    'f': 'lime',
    'f_first_first': 'lime',
    'f_short': 'tab:green',
    'f_long': 'yellowgreen',
    'f_first': 'green',
    'Fs_short': 'tab:green',
    'f_D1': 'tab:green',
    'f_D2': 'turquoise',
    # 'boxcounting': 'counting',
    'MSD_first': 'tab:cyan',
    'MSD_short': 'tab:blue',
    'MSD_centre_of_mass_onepoint': 'tab:blue',
    'MSD_centre_of_mass_proximity': 'tab:blue',
    'timescaleint': 'gold',
    'timescaleint_nofit': 'tab:orange',
    'timescaleint_nofit_cropped': 'tab:orange',
    'boxcounting_collective': 'tab:orange',
    'boxcounting_shorttime': 'tab:orange',
    'boxcounting_first_quad': 'tab:orange',
    'C_N_simplefit': 'tab:red',
    'D0Sk': 'mediumspringgreen',
    'D0Sk_theory': 'aquamarine', # tab:olive,
    'D_of_L_theory': 'tab:red',
    'NtN0_first': 'deeppink',
}

markers = {
    'DDM_short': '*',
    'f_short': 'x',
    'DDM_long': '*',
    'f_long': 'x',
    'DDM': '*',
    'f': '*',
    'f_first': '*',
    'MSD': '_',
    'MSD_short': '_',
    'MSD_long': '_',
    'MSD_first': '_',
    'MSD_centre_of_mass_onepoint': '_',
    'MSD_centre_of_mass_proximity': '_',
    'boxcounting': '_',
    'boxcounting_first_quad': '_',
    'boxcounting_shorttime': '*',
    'boxcounting_collective': 'x',
    'timescaleint': 'o',
    'timescaleint_nofit': 'o',
    'timescaleint_nofit_cropped': 'o',
    'D0Sk': 'o',
    'D0Sk_theory': 'none',
    'C_N_simplefit': '|',
    'D_of_L_theory': 'none',
    'dominiguez_theory': 'none',
    'D_of_L_theory_Lh': 'none',
}

# linestyle = {
#     'D0Sk_theory': '-',
#     'D_of_L_theory': '-',
#     'D_of_L_theory_Lh': '-',
#     'dominiguez_theory': '-',
# } seems to be unused


def get_D0(file, quiet=False):
    """
    :returns D_MSD, sigma, phi:
    """
    # we don't do these ones in get_D0_filename cause sometimes we might want to compare these ones
    suffixes = ['_crop', '_trim', '_first', '_smallbins', '_nozero', '_no_overlap',
                '_long', '_longer', '_moreoverlap', '_spacing', '_frac_of_window', '_windowed', '_nowindow', '_bhwindow',
                # '_mixt'
                '_xk',# '_unmix'
                '_mirrortile', '_fulltime', '_dense',
                ]
    if '_mixt' in file:
        warnings.warn('allowing mixt for now, would be good to do a proper msd calculation though')
    for suffix in suffixes:
        if suffix in file:
            file = file.split(suffix)[0]

    if '_unmix' in file:
        file = file.split('_unmix')[0] + '_mixt'
            
    usedfile = get_D0_filename(file)
    print(f'MSD file: {usedfile}')
            
    data = common.load(f"visualisation/data/Ds_from_{D0_SOURCE}_{usedfile}.npz", quiet=quiet)
    D_MSD = data["Ds"][0]
    sigma = data['particle_diameter']
    if 'pack_frac' in data:
        phi = data['pack_frac']
    else:
        print('using pack frac *given*')
        if 'pack_frac_given' in data:
            phi = data['pack_frac_given']
        else:
            warnings.warn('pack frac given not in data')
            phi = np.nan

    if not quiet: print(f'D_MSD = {D_MSD} ({file})')
    return D_MSD, sigma, phi

def get_D0_filename(file):
    print(f'get_D0_filename({file})')

    if file == 'sim_hydro_011_L640_pot_div8':
        return 'sim_hydro_011_L640_pot_div64'

    if file in ['sim_nohydro_011_L320_test_singlet_mixt', 'sim_nohydro_011_L320_test_mixt', 'sim_nohydro_011_L320_test_singlet']: # remove after this problem solved
        return 'sim_nohydro_011_L640_div64'

    suffixes = ['_merged', '_crop1.0'] # these are ones we will never want to compare
    for suffix in suffixes:
        if suffix in file:
            file = file.split(suffix)[0]

    root = 'visualisation/data/Ds_from_MSD_first'
    toolbox_store = os.environ.get('TOOLBOX_STORE', None)
    root = f'{toolbox_store}/{root}' if toolbox_store else root

    print(f'os.path.isfile({root}_{file}_unwrap.npz)', os.path.isfile(f'{root}_{file}_unwrap.npz'))

    print('trying', f'{root}_{file}_unwrap_2d.npz')

    if os.path.isfile(f'{root}_{file}.npz'):
        # print(f'found {file}')
        return file
    elif os.path.isfile(f'{root}_{file}_div8.npz'):
        # print(f'found {file}_div8')
        return f'{file}_div8'
    elif os.path.isfile(f'{root}_{file}_div64.npz'):
        # print(f'found {file}_div64')
        return f'{file}_div64'
    elif os.path.isfile(f'{root}_{file}_unwrap.npz'):
        # print(f'found {file}_unwrap')
        return f'{file}_unwrap'
    elif os.path.isfile(f'{root}_{file}_unwrap_div8.npz'):
        # print(f'found {file}_unwrap_div8')
        return f'{file}_unwrap_div8'
    elif os.path.isfile(f'{root}_{file}_unwrap_div64.npz'):
        # print(f'found {file}_unwrap_div64')
        return f'{file}_unwrap_div64'
    elif os.path.isfile(f'{root}_{file}_unwrap_2d.npz'):
        # print(f'found {file}')
        return f'{file}_unwrap_2d'
    elif os.path.isfile(f'{root}_{file}_2d.npz'):
        # print(f'found {file}')
        return f'{file}_2d'
    else:
        raise FileNotFoundError(f'MSD file not found for {file} ({root}_{file}_div64.npz not found)')

    if file in ['eleanorlong066', 'sim_nohydro_034_L640', 'sim_nohydro_034_L1280',
                'sim_nohydro_010_L320', 'sim_nohydro_010_L544', 'sim_nohydro_010_L544_dt2', 'sim_nohydro_010_L640',
                'brennan_hydro_010_L544', 'brennan_hydro_010_L1280',
                'sim_nohydro_011_L320', 'sim_nohydro_011_L320_long', 'sim_nohydro_011_L320_longer',
                'sim_nohydro_002_L320', 'sim_nohydro_002_L320_long', 'sim_nohydro_002_L320_longer',
                'sim_nohydro_002_L640', 'sim_nohydro_011_L640',
                'sim_nohydro_011_L160',
                'brennan_hydro_002_L320', 'brennan_hydro_002_L640', 'brennan_hydro_011_L320']:
        file += '_div8'

    if file in ['sim_nohydro_011_L1280']:
        file += '_div64'

    return file

def get_L_and_D(source, file, PLOT_AGAINST_K, TWO_PI, D_MSD, **kwargs):
    print(f'getting L and D for {file}, {source}')
    data = None

    phi = None
    sigma = None

    assert type(source) == str
    assert type(file)   == str

    if source == 'D0Sk':
        data = common.load(f"isf/data/F_{file}.npz")
        t                 = data["t"]
        F                 = data["F"] # (num timesteps) x (num k bins)
        F_unc             = data['F_unc']
        k                 = data["k"]

        S = F[0, :]
        S_unc = F_unc[0, :]
        
        # min_index = np.nanargmin(S)

        if PLOT_AGAINST_K:
            xs = k[0, :]
        else:
            if TWO_PI:
                xs = 2 * np.pi / k[0, :]
                # source_label += ' $2\pi/k$'
            else:
                xs = 1 / k[0, :]
                # source_label += ' $1/k$'

        Ds = D_MSD / S[:]
        D_uncs = D_MSD / S[:]**2 * S_unc[:]

    elif source == 'D0_theory':
        sigma = kwargs['sigma']

        assert sigma, 'we need sigma for D0 theory, probably the MSD file wasnt found'
        assert np.isfinite(sigma)
        L = np.logspace(np.log10(sigma*1e-2), np.log10(sigma*1e3), 200)
        L = L[::-1] # so that it's the same order as the others
        k = 2*np.pi/L
        

        if PLOT_AGAINST_K:
            xs = k
        else:
            if TWO_PI:
                xs = 2 * np.pi / k
                # source_label += ' $2\pi/k$'
            else:
                xs = 1 / k
                # source_label += ' $1/k$'

        Ds = D_MSD
        D_uncs = np.zeros_like(Ds)

    elif source == 'D0Sk_theory':
        sigma = kwargs['sigma']
        phi   = kwargs['phi']
        
        L = np.logspace(np.log10(sigma*1e-2), np.log10(sigma*1e3), 200)
        L = L[::-1] # so that it's the same order as the others
        k = 2*np.pi/L
        
        import countoscope_theory.structure_factor # here so we don't get errors running the file on a system without the countsocope_theory if we don't need it
        # import countoscope_theory.timescaleint
        S = countoscope_theory.structure_factor.hard_spheres_2d(k, phi, sigma)

        if PLOT_AGAINST_K:
            xs = k
        else:
            if TWO_PI:
                xs = 2 * np.pi / k
                # source_label += ' $2\pi/k$'
            else:
                xs = 1 / k
                # source_label += ' $1/k$'

        Ds = D_MSD / S
        D_uncs = np.zeros_like(Ds)

    elif source == 'Dk_theory_hydro':
        sigma = kwargs['sigma']
        phi   = kwargs['phi']

        H_data = common.load(kwargs['hydro_source_file'])
        k = H_data['k']
        H = H_data['H']

        # we might not want to do this in future,
        # but for now, a quick hack
        kzero = k == 0
        k = k[~kzero]
        H = H[~kzero]
        
        import countoscope_theory.structure_factor # here so we don't get errors running the file on a system without the countsocope_theory if we don't need it
        # import countoscope_theory.timescaleint
        S = countoscope_theory.structure_factor.hard_spheres_2d(k, phi, sigma)

        if PLOT_AGAINST_K:
            xs = k
        else:
            if TWO_PI:
                xs = 2 * np.pi / k
                # source_label += ' $2\pi/k$'
            else:
                xs = 1 / k
                # source_label += ' $1/k$'

        # Ds = D_MSD * H / S
        Ds = H / S
        Ds /= Ds[-1] # dirty dirty hack
        print('dirty dirty hack')
        D_uncs = np.zeros_like(Ds)

    elif source == 'D_of_L_theory':
        import countoscope_theory.timescaleint
        sigma = kwargs['sigma']
        phi   = kwargs['phi']

        L = np.logspace(np.log10(kwargs.get('Lmin', 0.1)), np.log10(kwargs.get('Lmax', 100)), 100)
        L = L[::-1] # so that it's the same order as the others
        D = countoscope_theory.timescaleint.D_of_L(L, D_MSD, phi, sigma)

        xs = L
        Ds = D
        D_uncs = np.zeros_like(Ds)

    # elif source == 'D_of_L_theory_Lh':
    #     import countoscope_theory.timescaleint

    #     L = np.logspace(np.log10(kwargs.get('Lmin', 0.1)), np.log10(kwargs.get('Lmax', 100)), 100)
    #     L = L[::-1] # so that it's the same order as the others
    #     D = countoscope_theory.timescaleint.D_of_L_Lh(L, 1, phi, sigma)

    #     xs = L
    #     Ds = D * D_MSD
    #     D_uncs = np.zeros_like(Ds)

    elif source == 'D_of_L_theory_hydro':
        import countoscope_theory.timescaleint
        assert 'sigma' in kwargs, 'need sigma in kwargs for D_of_L_theory_hydro'
        assert 'phi'   in kwargs, 'need phi in kwargs for D_of_L_theory_hydro'
        assert 'hydro_source_file' in kwargs, 'need hydro_source_file in kwargs for D_of_L_theory_hydro'
        sigma = kwargs['sigma']
        phi   = kwargs['phi']
        D0 = common.stokes_einstein_D(sigma)

        L = np.logspace(np.log10(kwargs.get('Lmin', 0.1)), np.log10(kwargs.get('Lmax', 100)), 100)
        L = L[::-1] # so that it's the same order as the others
        D = countoscope_theory.timescaleint.D_of_L_hydro(L, D0, phi, sigma, kwargs['hydro_source_file'])

        xs = L
        Ds = D
        D_uncs = np.zeros_like(Ds)

    elif source == 'dominiguez_theory':
        # xs = np.logspace()
        k = np.logspace(-2, 0.5)
        # L = 2*np.pi/k
        L = 1/k
        print('used k=1/L')
        # L*= 1.5
        xs = L
        Ds = np.zeros_like(xs)
        Lh = sigma / (3 * phi) # Dominiguez 2014 eq 31a
        # Lh = 0.2 * sigma
        # Lh = sigma
        Ds[L <= Lh] = D_MSD
        Ds[L > Lh] = D_MSD / (k[L > Lh] * Lh)
        D_uncs = np.zeros_like(Ds)

    elif source == 'panzuela_theory':

        L = np.logspace(-1, 2, 200)
        k = 1/L
        delta = 0.08 # Gaussian trap width
        print('used k=1/L')
        H = 3 * phi * delta / sigma * (1 / (2*k*delta + k*delta) * np.exp(k**2 * delta**2) * scipy.special.erfc(k*delta) - 1/np.sqrt(np.pi))
        S = countoscope_theory.structure_factor.hard_spheres_2d(k, phi, sigma)
        Ds = D_MSD * H / S
        D_uncs = np.zeros_like(Ds)
        xs = L

    else:
        usedfile = file
        if source.startswith('MSD'):
            usedfile = get_D0_filename(file)
        data = common.load(f'visualisation/data/Ds_from_{source}_{usedfile}.npz')

        Ds     = data['Ds']
        D_uncs = data['D_uncs']

        sigma = data.get('particle_diameter', None)
        phi   = data.get('pack_frac', None)

        if Ds.size == 0:
            print(f'skipping {source} {file}, no Ds found')
            raise FileNotFoundError(f'skipping {source} {file}, no Ds found')
        
        if source.startswith('f') or source.startswith('F_s') or source.startswith('F_first') or source.startswith('DDM') or source == 'H_theory':
            
            if PLOT_AGAINST_K:
                xs = data['ks']
            else:
                if TWO_PI:
                    xs = 2 * np.pi / data['ks']
                    # source_label += ' $2\pi/k$'
                else:
                    xs = 1 / data['ks']
                    # source_label += ' $1/k$'

            # if source == 'f_t1024':
            #     tau = 1/(data['ks']**2 * Ds)
            #     t_max = data['max_time_hours'] * 60 * 60
            #     print(f'decay t_max = {t_max/60/60}h', tau/60/60)
            #     thresh = 1
            #     keep = tau < thresh * t_max
            #     if keep.sum():
            #         print(f'removing {keep.sum()} points with tau > {thresh*t_max/60/60}hr')
            #         xs = xs[keep]
            #         Ds = Ds[keep]
            #         D_uncs = D_uncs[keep]

        elif source.startswith('boxcounting') or source.startswith('timescaleint') or source.startswith('C_N') or source.startswith('NtN0'):
            xs = data['Ls']
            # max_time = data['max_time_hours'] * 60 * 60

            # max_L = np.sqrt(4 * D_MSD * max_time / 10)
            # keep = xs < max_L
            # T_of_L = countoscope_theory.timescaleint.T_of_L(xs, D_MSD, phi, sigma)
            # keep = 10 * T_of_L < max_time

            # num_before = xs.size
            # xs = xs[keep]
            # Ds = Ds[keep]
            # if len(D_uncs.shape) == 1:
            #     D_uncs = D_uncs[keep]
            # else:
            #     D_uncs = D_uncs[:, keep]
            # assert xs.size, 'we dropped all points'
            
            # print(f'kept L<{xs[-1]/sigma:.2g}σ ({xs.size/num_before:.2f})')
            
            assert not PLOT_AGAINST_K

        elif source.startswith('MSD_centre_of_mass'):
            Ls = np.sqrt(data['Ns'] / data['density'])
            ks = 2*np.pi/Ls
            Ds = Ds / data['Ns']
            Ds = Ds / common.structure_factor_2d_hard_spheres(ks, 0.34, 3)

            xs = Ls

        elif source.startswith('MSD'):
            # xs = [np.nan]
            xs = np.array([1e-10, 1e10])
            Ds = np.array([Ds[0], Ds[0]])

        else:
            raise Exception(f'you need to specify the x scale for {source}')

    print(f'avg D_unc/D0 = {np.nanmean(D_uncs/Ds):.3f}, max =  {np.nanmax(D_uncs/Ds):.3f}')

    # if source == 'H_theory':
    #     D0 = data['D0'] this was stupid maybe

    pixel_size = None
    window_size = None
    pack_frac_calced = None
    pack_frac_given = None
    diameter = None
    
    if data: # why would this evaluate to false?
        diameter = data.get('particle_diameter')
    
        if 'pixel_size' in data and data['pixel_size'] != None:
            if diameter and not np.isnan(diameter):
                if PLOT_AGAINST_K:
                    pixel_size = data['pixel_size'] * diameter
                else:
                    pixel_size = data['pixel_size'] / diameter
            else:
                pixel_size = data['pixel_size']
        if 'window_size_x' in data and data['window_size_x'] != None:
            if diameter and not np.isnan(diameter):
                if PLOT_AGAINST_K:
                    window_size = max(data['window_size_x'], data['window_size_y']) * diameter
                else:
                    window_size = max(data['window_size_x'], data['window_size_y']) / diameter
            else:
                window_size = max(data['window_size_x'], data['window_size_y'])

        if 'pack_frac_given' in data and data['pack_frac_given'] != None:
            pack_frac_given = data['pack_frac_given']
        if 'pack_frac_calced' in data and data['pack_frac_calced'] != None:
            pack_frac_calced = data['pack_frac_calced']

    assert not np.any(np.isnan(xs)), f'nan found in xs from {source}'
    
    if np.all(Ds == 0):
        print('all Ds zero!')
    if np.all(D_uncs == 0):
        print('all D_uncs zero!')

    if not ('theory' in source) and False:
        print('forcing min 3%% errors')
        errs_too_low = D_uncs/np.abs(Ds) < 0.03
        if len(D_uncs.shape) == 1:
            D_uncs[errs_too_low] = 0.03 * np.abs(Ds[errs_too_low])
        else:
            D_uncs[errs_too_low] = 0.03 * np.repeat(np.abs(Ds)[np.newaxis, :], 2, axis=0)[errs_too_low]

    Ds     *= kwargs.get('mult', 1)
    D_uncs *= kwargs.get('mult', 1)

    return xs, Ds, D_uncs, pixel_size, window_size, phi, sigma