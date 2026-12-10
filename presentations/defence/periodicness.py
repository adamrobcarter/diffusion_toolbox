import visualisation.Ds_overlapped_mult
import common
from presentations.paper1 import MARKER_FKT, DS_OVERLAPPED_YLIM, DS_OVERLAPPED_XLIM_K, ticks_0p5
import matplotlib.pyplot as plt

fig, ax_d = plt.subplots(figsize=(3, 3))

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            source = 'D0Sk_theory',
            label = 'theory',
            color = 'black',
            linestyle = ':',
            sigma = 2.972,
            phi = 0.114,
            msd = 'sim_nohydro_011_L320',
        ),
        dict(
            file = 'sim_nohydro_011_L320',
            source = 'f_first_first',
            label = 'sim., periodic BCs',
            color = 'yellowgreen',
            marker = MARKER_FKT,
            elinewidth = 0.8,
        ),
    ],
    ax=ax_d,
    plot_against_k=True,
    allow_rescale_x = True,
    errorbar_alpha = 0.8,
)
# ax_d.text(0.95, 0.85, 'simulation', ha='right', fontsize=15, transform=ax_d.transAxes)
ax_d.set_ylim(0.87, 5.5)
ax_d.yaxis.set_major_locator(ticks_0p5)
ax_d.set_xlim(*DS_OVERLAPPED_XLIM_K)
ax_d.legend(fontsize=9, loc='upper right')
ax_d.xaxis.labelpad = -5
# ax_d.yaxis.labelpad = -1

common.save_fig(fig, 'presentations/defence/figures/periodicness-0.pdf', hide_metadata=True)


visualisation.Ds_overlapped_mult.go(
    [
        dict(
            file = 'sim_nohydro_011_L640_crop320',
            source = 'f_first_first',
            label = 'sim., non periodic BCs',
            color = 'darkgreen',
            marker = MARKER_FKT,
            elinewidth = 0.8,
        ),
    ],
    ax=ax_d,
    plot_against_k=True,
    allow_rescale_x = True,
    errorbar_alpha = 0.8,
)

ax_d.legend(fontsize=9, loc='upper right')

common.save_fig(fig, 'presentations/defence/figures/periodicness-1.pdf', hide_metadata=True)
common.save_fig(fig, 'presentations/defence/figures/periodicness.png')
