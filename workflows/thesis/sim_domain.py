import common
import workflows.thesis.common
import particle_detection.show
import matplotlib.pyplot as plt


file = 'ld_hydro_nbody_0.114_L2560_t1h_1'
# file = ''ld_nbody_flat_0.1_singlewall_L2560_t1h_1s_dt125'


fig, ax = plt.subplots(figsize=(workflows.thesis.common.textwidth, workflows.thesis.common.textwidth))

particle_detection.show.go(file, ax, fig, show_as_hollow=False)


inset_displaysize = 0.3
inset_displaymargin = 0.03
inset_displayx = 1 - inset_displaysize - inset_displaymargin
inset_displayy = inset_displaymargin

inset_size = 200
x1, y1 = 1400, 980
x2, y2 = x1 + inset_size, y1 + inset_size

axins = ax.inset_axes(
    [inset_displayx, inset_displayy, inset_displaysize, inset_displaysize],
    xlim=(x1, x2), ylim=(y1, y2),
    alpha=1,
    xticklabels=[], yticklabels=[]
)
inset_indicator = ax.indicate_inset_zoom(axins, edgecolor="black")
inset_indicator.connectors[0].set_visible(True) # bottom left
inset_indicator.connectors[1].set_visible(False) # top left
inset_indicator.connectors[2].set_visible(False) # bottom right
inset_indicator.connectors[3].set_visible(True)


axins.set_xticks([])
axins.set_yticks([])

particle_detection.show.go(file, axins, None,
                           show_as_hollow=False, xlim=(x1, x2), ylim=(y1, y2), scale_bar=False)

common.save_fig(fig, 'workflows/thesis/figures/sim_domain.png', only_plot=True, dpi=600)
# common.save_fig(fig, 'workflows/thesis/figures/sim_domain.pdf', only_plot=True) pdf is probably silly with this many particles