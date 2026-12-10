import matplotlib.pyplot as plt
import numpy as np
import visualisation.Ds_overlapped_mult
import matplotlib
import common
import scattering_functions
import workflows.thesis.common

bleibel_phi = 0.12
bleibel_sigma = 0.4

fig, ax = plt.subplots(figsize=(2.5, 2.3))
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
        dict(
            file = '',
            source = 'D0Sk_theory',
            phi = 0.1,
            sigma = 1,
            msd = 1,
            label = r'$\phi=0.1$',
        ),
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
ax.set_yscale('linear')

# # Major ticks at powers of 10
# ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10.0))
# # Minor ticks exist but are unlabeled
# ax.yaxis.set_minor_locator(matplotlib.ticker.LogLocator(base=10.0, subs=np.arange(2, 10)))
# ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

# ax.yaxis.labelpad = -10
# ax.set_xlim()
ax.set_ylim(0.9, 1.7)
ax.set_xlim(0.3e-1, 1e2)

ax.set_xlabel(r'wavevector $k\cdot2a$')
Dcoll = 1/common.S_k_zero(0.1)
print('Dcoll:', Dcoll)
ax.annotate(r'$D_\mathrm{coll}$', xy=(0.3e-1, Dcoll), xytext=(0.003, Dcoll), arrowprops=dict(arrowstyle='->', linewidth=0.5), annotation_clip=False)

# common.add_exponential_index_indicator(ax, -1, (3e-1, 5), 'k', (1e-2, 1e0))
common.save_fig(fig, f'presentations/bifd26/figures/Dk_nohydro.pdf', hide_metadata=True)