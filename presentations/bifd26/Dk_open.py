import matplotlib.pyplot as plt
import numpy as np
import visualisation.Ds_overlapped_mult
import matplotlib
import common
import scattering_functions

bleibel_phi = 0.12
bleibel_sigma = 0.4

fig, ax = plt.subplots(figsize=(3, 3.1))
ax.semilogy()
visualisation.Ds_overlapped_mult.go(
    [
        # dict(
        #     file='ld_hydro_nbody_open_0.114_L2560_t1h_1',
        #     source='f_t1',
        #     msd_file='ld_hydro_nbody_open_0.114_L2560_t1h_1_2d',
        #     plot_index=np.index_exp[17:],
        #     # color=OPEN_SHORT_COLOR,
        #     # label='potential confinement, $t=1\mathrm{{s}}$'
        #     label = 'sim. - short time'
        # ),
        # dict(
        #     file='ld_hydro_nbody_open_0.114_L2560_t8h_32',
        #     source='f_t1024',
        #     msd_file='ld_hydro_nbody_open_0.114_L2560_t1h_1_2d',
        #     plot_index=np.index_exp[1:20],
        #     # color=OPEN_LONG_COLOR,
        #     # label='potential confinement, $t=1024\mathrm{{s}}$'
        #     label = 'sim. - long time'
        # ),
        # dict(
        #     file='H_of_k_L2560_numkbins60_open_phi0.114_maxk10.0_theory_zpos0.00a_zwidth0.0a_rcutoff1.0_stepmult1.00_order3',
        #     source='H_theory',
        #     label = 'theory',
        #     msd_file='ld_hydro_nbody_open_0.114_L2560_t1h_1_2d',
        #     color = 'black'
        # ),
        # dict(
        #     file='H_of_k_L2560_numkbins60_open_phi0.114_maxk10.0_theory_zpos0.00a_zwidth1.0a_rcutoff1.0_stepmult1.00_order3',
        #     source='H_theory',
        #     label = 'theory 1.0a'
        # ),
    ],
    ax = ax,
    plot_against_k = True,
    show_twin_k_axis = False,
    allow_rescale_x=True,
    legend_fontsize=9,
)
# ax.set_xlim(*xlim)
# ax.set_ylim(*ylim)
ax.semilogx()

bleibel_k = np.array([0.3197,1.6304,2.1739,2.7174,4.2839,5.3708,6.9054,7.9284,9.4629,15.2813,16.5601,17.2634,18.5742,19.757])
bleibel_D0_H = np.array([53.1148,40.8197,25.1803,19.1803,15.8361,12.0984,8.0656,9.4426,5.8033,8.2623,12.7869,12.0984,14.1639,14.0656])
bleibel_Dk = bleibel_D0_H / scattering_functions.theory.structure_factor_hard_spheres_2d(bleibel_k, bleibel_phi, bleibel_sigma)
ax.scatter(bleibel_k, bleibel_Dk, label='Bleibel et al. 2016')

D0 = 11
Lhydro = 1

theory_k = np.logspace(-1, 1.5)
theory = D0 * (1 + 1/(Lhydro * theory_k))
ax.plot(theory_k, theory, label='theory')
ax.legend()

# Major ticks at powers of 10
ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10.0))
# Minor ticks exist but are unlabeled
ax.yaxis.set_minor_locator(matplotlib.ticker.LogLocator(base=10.0, subs=np.arange(2, 10)))
ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

ax.yaxis.labelpad = -10

# common.add_exponential_index_indicator(ax, -1, (3e-1, 5), 'k', (1e-2, 1e0))
common.save_fig(fig, f'presentations/bifd26/figures/theory_open.pdf', hide_metadata=True)