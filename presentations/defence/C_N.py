import box_counting.D_of_L
import matplotlib.pyplot as plt
import common

path = 'presentations/defence/figures'

# fig, ax = plt.subplots(figsize=(3.2, 3))

# box_counting.D_of_L.go(
#     file = 'eleanorlong001',
#     plateau_source = 'var',
#     ax = ax,
#     box_size_indices = [12],
#     show_short_fits = False,
#     show_long_fits = False,
#     labels_on_plot = False,
#     plot_quantity = box_counting.D_of_L.PLOT_C_N_NORM,
# )

# # ax.set_xlim(1e0, 0.8e4)
# # ax.set_ylim(bottom=1e-6)
# # common.add_exponential_index_indicator(ax, exponent=-2, anchor=(1e3, 1e-3), xlabel='t', x_limits=(0.3e3, 3e3), fontsize=11)
# ax.set_yscale('linear')
# ax.set_ylim(bottom=0, top=1)
# # ax.set_xlim(1e0, 0.5e4)
# # ax.set_xscale('linear')
# # ax.set_xlim(0, 100)
# ax.yaxis.label.set_position((-0.1, 0.46)) 

# common.save_fig(fig, f'{path}/C_N_single.pdf', hide_metadata=True)
# common.save_fig(fig, f'{path}/C_N_single.png')






fig, ax = plt.subplots(figsize=(3.2, 3))

box_counting.D_of_L.go(
    file = 'eleanorlong010',
    plateau_source = 'var',
    ax = ax,
    box_size_indices = [7, 12, 17, 22, 27],
    show_short_fits = False,
    show_long_fits = False,
    # labels_on_plot = False,
    plot_quantity = box_counting.D_of_L.PLOT_C_N_NORM,
)

# ax.set_xlim(1e0, 0.8e4)
# ax.set_ylim(bottom=1e-6)
# common.add_exponential_index_indicator(ax, exponent=-2, anchor=(1e3, 1e-3), xlabel='t', x_limits=(0.3e3, 3e3), fontsize=11)
ax.set_yscale('linear')
ax.set_ylim(bottom=0, top=1)
ax.set_xlim(left=0.4, right=0.8e5)
# ax.set_xscale('linear')
# ax.set_xlim(0, 100)
ax.yaxis.label.set_position((-0.1, 0.46)) 

common.save_fig(fig, f'{path}/C_N_mult.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/C_N_mult.png')