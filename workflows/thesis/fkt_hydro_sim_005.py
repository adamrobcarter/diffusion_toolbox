import common
import workflows.thesis.common
import visualisation.Ds_overlapped_mult
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_small)

file_005_short = 'ld_nbody_flat_0.05_singlewall_L1700_t30m_500ms_dt20_nolub_a1.005'
file_005_long  = 'ld_nbody_flat_0.05_singlewall_L1700_t4h_16s_dt20_nolub_a1.005'
file_msd       = 'ld_nbody_flat_0.05_singlewall_L1700_t30m_500ms_dt20_nolub_a1.005_2d'

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            file = file_005_short,
            source = 'f_t0.5',
            label = 'short',
            msd = file_msd,
        ),
        dict(
            file = file_005_long,
            source = 'f_t64',
            label = 't=64s',
            msd = file_msd,
        ),
        dict(
            file = file_005_long,
            source = 'f_t256',
            label = 't=256s',
            msd = file_msd,
        ),
        # dict(
        #     file = file_005_long,
        #     source = 'f_t1024',
        #     label = 't=1024s',
        #     msd = file_msd,
        # ),
        # dict(
        #     file = file_005_long,
        #     source = 'f_t4096',
        #     label = 't=4096s',
        #     msd = file_msd,
        # ),
    ],
    ax = ax,
    allow_rescale_x = True,
    show_twin_k_axis = False,
)

ax.set_ylim(0.8, 2.5)

workflows.thesis.common.savefig(fig, 'workflows/thesis/figures/fkt_hydro_sim_005.png', dpi=200)