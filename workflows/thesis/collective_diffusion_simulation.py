import matplotlib.pyplot as plt
import visualisation.Ds_overlapped_mult
import numpy as np
import workflows.thesis.common

# hydrofile_wall_particle = '/data2/acarter/direct_to_H/' f'data/H_of_k_L300_numkbins60_single_wall_walllub_particlelub_phi0.181_maxk10.0_montecarlo_full_zpos1.23a_zwidth0.0a_numis200.npz'
hydrofile_blobs  = 'workflows/thesis/data/H_of_k_L200_numkbins60_single_wall_phi0.114_maxk10.0_montecarlo_full_zpos1.06a_zwidth0.0a_repeats1_numis100_nblobs162.npz'
hydrofile_blobs2 = 'workflows/thesis/data/H_of_k_L300_numkbins100_single_wall_phi0.114_maxk10.0_montecarlo_full_zpos1.06a_zwidth0.0a_repeats1_numis100_nblobs162.npz'
hydrofile_blobs3 = 'workflows/thesis/data/H_of_k_L400_numkbins60_single_wall_phi0.114_maxk10.0_montecarlo_full_zpos1.06a_zwidth0.0a_repeats1_numis10_nblobs162.npz'
hydrofile_blobs4 = 'workflows/thesis/data/H_of_k_L400_numkbins60_single_wall_phi0.114_maxk10.0_montecarlo_full_zpos1.06a_zwidth0.0a_repeats1_numis30_nblobs162.npz'

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_halfpage)


visualisation.Ds_overlapped_mult.go(
    (
        dict(
            file='ld_hydro_nbody_0.114_L2560_t1h_1',
            source='f_t1',
            plot_index=np.index_exp[23:],
            # color=WALL_SHORT_COLOR,
            color=workflows.thesis.common.COLOR_SIMULATION,
            marker=workflows.thesis.common.MARKER_SIMULATION,
            msd_file='ld_hydro_nbody_0.114_L2560_t1h_1_2d',
            label=r'simulation',
            msd = 'ld_hydro_nbody_0.114_L2560_t1h_1',
        ),
        dict(
            file='ld_hydro_nbody_0.114_L2560',
            source='f_t1024',
            msd_file='ld_hydro_nbody_0.114_L2560_t1h_1_2d',
            color=workflows.thesis.common.COLOR_SIMULATION,
            marker=workflows.thesis.common.MARKER_SIMULATION,
            label='',
            msd = 'ld_hydro_nbody_0.114_L2560_t1h_1',
        ),
        dict(
            file='',
            source='D0Sk_theory',
            label=r'theory, no hydrodynamics',
            color=workflows.thesis.common.COLOR_NOHYDRO,
            sigma = 2.79,
            phi = 0.114,
            msd = 'ld_hydro_nbody_0.114_L2560_t1h_1',
        ),
        # theory, hydro
        dict(
            file = '',
            source='Dk_theory_hydro',
            label=r'theory, hydro.',
            color=workflows.thesis.common.COLOR_THEORY,
            sigma = 2.79,
            phi = 0.114,
            # msd = 'ld_hydro_nbody_0.114_L2560_t1h_1',
            msd = 1, # connected to dirty hack in get_L_and_D
            hydro_source_file = 'workflows/thesis/data/H_of_k_L500_numkbins100_single_wall_phi0.114_maxk10.0_montecarlo_full_zpos1.06a_zwidth0.0a_numis_all.npz'
        ),
        dict(
            file = '',
            source='Dk_theory_hydro',
            label=r'theory, hydro., lubrication',
            color = workflows.thesis.common.COLOR_MONTECARLO_162BLOBS,
            sigma = 2.79,
            phi = 0.114,
            msd = 1, # connected to dirty hack in get_L_and_D
            hydro_source_file = hydrofile_blobs4,
        ),
    ),
    ax = ax,
    plot_against_k=True,
    allow_rescale_y=True,
    show_twin_k_axis=False,
    discrete_colors=True,
    allow_rescale_x=True
)
# ax.set_ylim(0.8, 8.2) # with rescale
# ax.set_ylim(0.03, 0.1) # without rescale (ignore divergent curve)
ax.set_xlim(6e-2, 3e1)
ax.set_ylim(0.8, 3)
# ax.semilogy()
# common.add_exponential_index_indicator(ax, -1, (2.3e-1, 5e0), 'k', x_limits=(3e-2, 3.5e-1), )

# ax.text(0.6, 0.65, r'$\phi=0.11$', transform=ax.transAxes)
ax.legend(fontsize=8, loc='upper right', handlelength=1)

workflows.thesis.common.savefig(fig, f'workflows/thesis/figures/collective_diffusion_simulation.pdf')

# python run.py --wall=single_wall --phi=0.114 --method=montecarlo_full --zoffset=1.058 --a=1.395 --L=500 --solver=DPStokes --num_is=-1 --kbins=100
# python run.py --wall=single_wall --phi=0.114 --method=montecarlo_full --zoffset=1.058 --a=1.395 --L=400 --num_is=100 --nblobs=162 --solver=NBody --kbins=60 # more kbins wont help at small k

# next to run:
# python run.py --wall=single_wall --phi=0.114 --method=montecarlo_full --zoffset=1.058 --a=1.395 --L=400 --num_is=100 --nblobs=162 --solver=NBody --kbins=60
# possibly you could combine a big one with fewer num_is (30 looks well resolved at L=400)
# and a smaller one with more num_is, for the large k regime