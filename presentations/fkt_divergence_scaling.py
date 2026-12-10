import matplotlib.pyplot as plt
from presentations.paper1 import *

fig, ((ax_a, ax_b), (ax_c, ax_d)) = plt.subplots(2, 2,
                                                    figsize=(WIDTH/2, 6),
                                                    gridspec_kw={'wspace': 0.28, 'hspace': 0.27},
                                                    )
isf.show_Fs_overlayed.go(
    'eleanorlong001',
    0,
    ax_a,
    target_ks = (0.2, 0.8, 2.4, 4.8),
    show_fit=False,
    colormap=COLORMAP_KS
)
ax_a.yaxis.labelpad = -1
ax_a.xaxis.labelpad = -1

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            file = 'eleanorlong001',
            source = 'f_first_first',
            label = '$f(k, t)$',
            color = COLOR_PHI002,
            marker = MARKER_FKT
        ),
        dict(
            file = 'eleanorlong001',
            source = 'F_s_first',
            label = '$F_s(k, t)$',
            color = COLOR_PHI002,
            marker = 'x',
        ),
    ],
    ax=ax_b,
    logarithmic_y=False,
    plot_against_k=True,
    legend_fontsize=LEGEND_FONTSIZE,
    allow_rescale_x = True,
)
ax_b.yaxis.set_major_locator(ticks_0p5)
ax_b.set_xlim(*DS_OVERLAPPED_XLIM_K)
ax_b.yaxis.labelpad = -1
ax_b.xaxis.labelpad = -1

# isf.show_Fs_overlayed.go(
#     'eleanorlong001',
#     ax_c,
#     target_ks = [0.07],
#     SHOW_FIT=False
# )
# ax_c.semilogy()
# ax_c.set_xscale('linear')
# ax_c.set_ylim(0.94, 1.01)
# ax_c.set_xlim(-5, 150)
# ax_c.yaxis.set_minor_formatter(matplotlib.ticker.ScalarFormatter()) # prevent scientific notation on axes
# ax_c.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter()) # prevent scientific notation on axes
L = np.array([361.6])
get_L = lambda c : rf'$L_x={L[0]*c:.0f}\mathrm{{\mu m}}$'
visualisation.Ds_overlapped_mult.go(
    # ['eleanorlong001_crop1.0', 'eleanorlong001_crop0.5', 'eleanorlong001_crop0.25', 'eleanorlong001_crop0.125',
    #     #'eleanorlong001_crop0.0625'
    # ],
    # sources=['f_first_first'],
    [
        dict(
            file = 'eleanorlong001_crop1.0',
            source = 'f_first_first',
            label = get_L(1),
            color = COLORMAP_FKT_CROPS(0.0),
            marker = 'd'
        ),
        dict(
            file = 'eleanorlong001_crop0.5',
            source = 'f_first_first',
            label = get_L(0.5),
            color = COLORMAP_FKT_CROPS(0.33),
            marker = 'd'
        ),
        dict(
            file = 'eleanorlong001_crop0.25',
            source = 'f_first_first',
            label = get_L(0.25),
            color = COLORMAP_FKT_CROPS(0.66),
            marker = 'd'
        ),
        dict(
            file = 'eleanorlong001_crop0.125',
            source = 'f_first_first',
            label = get_L(0.125),
            color = COLORMAP_FKT_CROPS(1.0),
            marker = 'd'
        ),
    ],
    ax=ax_c,
    plot_against_k=True,
    legend_fontsize=LEGEND_FONTSIZE,
    allow_rescale_x = True,
)
ax_c.yaxis.set_major_locator(ticks_0p5)
ax_c.set_xlim(*DS_OVERLAPPED_XLIM_K)
ax_c.xaxis.labelpad = -5
ax_c.yaxis.labelpad = -1

visualisation.Ds_overlapped_mult.go(
    # ['sim_nohydro_002_L320', 'sim_nohydro_002_L640_crop320'],
    # sources=[
    #     'f_first_first'
    # ],
    [
        dict(
            file = 'sim_nohydro_002_L320',
            source = 'f_first_first',
            label = 'periodic boundary',
            color = 'olivedrab',
            marker = MARKER_FKT,
        ),
        dict(
            file = 'sim_nohydro_002_L640_crop320',
            source = 'f_first_first',
            label = 'non periodic boundary',
            color = 'darkgreen',
            marker = MARKER_FKT,
        ),
    ],
    ax=ax_d,
    plot_against_k=True,
    allow_rescale_x = True,
)
ax_d.text(0.95, 0.85, 'simulation', ha='right', fontsize=15, transform=ax_d.transAxes)
ax_d.yaxis.set_major_locator(ticks_0p5)
ax_d.set_xlim(*DS_OVERLAPPED_XLIM_K)
ax_d.legend(fontsize=8, loc='upper right', bbox_to_anchor=(1, 0.8)) # puts upper right at specified position
ax_d.xaxis.labelpad = -5
ax_d.yaxis.labelpad = -1

ax_label(ax_a, 'a', x=0.95)
ax_label(ax_b, 'b')#, x=0.95)
ax_label(ax_c, 'c')#, x=0.95)
ax_label(ax_d, 'd')#, x=0.95)

ax_b.semilogy()
ax_c.semilogy()
ax_d.semilogy()

DS_OVERLAPPED_YLIM = (0.9, 10)
ax_b.set_ylim(*DS_OVERLAPPED_YLIM)
ax_c.set_ylim(*DS_OVERLAPPED_YLIM)
ax_d.set_ylim(*DS_OVERLAPPED_YLIM)
ax_b.grid()
ax_c.grid()
ax_d.grid()

common.save_fig(fig, f'presentations/figures/fkt_divergence_scaling.png')