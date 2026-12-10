import particle_detection.show
import matplotlib.pyplot as plt
import common
import workflows.thesis.common

size = 100

fig, ax = plt.subplots(figsize=(workflows.thesis.common.textwidth/2, workflows.thesis.common.textwidth/2))
particle_detection.show.go('ld_nbody_flat_0.1_singlewall_L200_t4s_0s_dt50_a1.0',
                           ax=ax, fig=None, show_as_hollow=False, scale_bar=False)
ax.set_xlim(0, size)
ax.set_ylim(0, size)
ax.set_xlabel('$x/a$')
ax.set_ylabel('$y/a$')

common.save_fig(fig, 'workflows/thesis/figures/little_sim_0.1.pdf', hide_metadata=True, dpi=300)

fig, ax = plt.subplots(figsize=(workflows.thesis.common.textwidth/2, workflows.thesis.common.textwidth/2))
particle_detection.show.go('ld_nbody_flat_0.5_singlewall_L200_t4s_0s_dt50_a1.0',
                           ax=ax, fig=None, show_as_hollow=False, scale_bar=False)
ax.set_xlim(0, size)
ax.set_ylim(0, size)
ax.set_xlabel('$x/a$')
ax.set_ylabel('$y/a$')

common.save_fig(fig, 'workflows/thesis/figures/little_sim_0.5.pdf', hide_metadata=True, dpi=300)