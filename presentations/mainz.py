import common
import workflows.thesis.common
import particle_detection.show
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(46, 46))
fig.patch.set_facecolor('lightsteelblue')

particle_detection.show.go('ld_nbody_flat_0.1_singlewall_L2560_t1h_1s_dt125', ax, fig, show_as_hollow=False,
                           particle_color='mediumblue', scale_bar=False)

common.save_fig(fig, '/home/acarter/presentations/cecam_mainz/figures/sim_domain.png', only_plot=True, dpi=1200)