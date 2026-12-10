import common
import workflows.thesis.common
import matplotlib.pyplot as plt
import preprocessing.libmobility_diffusion
import van_hove.calc_g
import van_hove.show_g
import numpy as np

# raw_directory = '/store/cartera/libmobility_diffusion/solver_Self_N_4522_L_320_single_wall_dt_20_t_100_0.02_a_1.395_run_1/'
# preprocessing.libmobility_diffusion.load_and_save(raw_directory)

file = 'ld_self_flat_0.27_singlewall_L320_t2m_20ms_dt20_nolub'

# file = 'eleanorsmall016short'
# file = 'eleanorsmall016long'
file = 'sim_nohydro_0.25_L320_short'
# van_hove.calc_g.go(file, num_r_bins=50, max_r=10, outputfilename=f'van_hove/data/g_{file}')

fig, ax = plt.subplots(figsize=(2.7, 2.5))
van_hove.show_g.go(file, ax, plot_params=dict(
    color=workflows.thesis.common.COLOR_SIMULATION,
    marker='o',
    linestyle='none',
    label = r'simulation, $\phi=0.25$'
))

ax.plot([0, 1, np.nan, 1, 10], [0.015, 0.015, np.nan, 1, 1],
        color='black', linestyle='--', label=r'dilute hard spheres', zorder=10)

ax.set_xlabel(r'$r/2a$')

ax.set_xlim(0, 4)
ax.set_ylim(0, 2.5)
ax.legend()

workflows.thesis.common.savefig(fig, f'workflows/thesis/figures/gr_dilute_hs.png', dpi=200)
workflows.thesis.common.savefig(fig, f'workflows/thesis/figures/gr_dilute_hs.pdf')