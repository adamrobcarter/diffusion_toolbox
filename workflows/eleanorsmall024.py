import visualisation.Ds_overlapped_mult
import matplotlib.pyplot as plt
import common
import numpy as np

fig, ax = plt.subplots(figsize=(5, 4))

phi = 0.24
sigma = 2.01
z_mult = 1.23

rescale_y = True
# rescale_y = False

z_mult_str = f'{z_mult:.2f}a'
a = sigma/2
z = z_mult * a

visualisation.Ds_overlapped_mult.go(
    (
        dict(
            file='eleanorsmall024short',
            source='timescaleint_nofit_cropped_var',
            # plot_index=np.index_exp[:16],
        ),
        dict(
            file='eleanorsmall024long',
            source='timescaleint_nofit_cropped_var',
            msd = 'eleanorsmall024short',
            # plot_index=np.index_exp[:16],
        ),
        dict(
            # file='eleanorsmall004',
            source='D_of_L_theory',
            msd = common.stokes_einstein_D(2.0),
            label = 'theory, no hydro',
            phi = 0.255,
            sigma = 2.0,
        ),
        dict(
            source='D_of_L_theory_hydro',
            msd = common.stokes_einstein_D(2.0)/2.6, # this should be * wall_correction
            hydro_source_file = 'workflows/data/H_of_k_L300_numkbins60_single_wall_phi0.255_maxk10.0_montecarlo_full_zpos1.23a_zwidth0.0a_repeats1_numis_all_walllub_particlelub.npz',
            phi = 0.255,
            sigma = 2.0,
        )
    ),
    ax = ax,
    plot_against_k=False,
    discrete_colors=True,
    allow_rescale_y=rescale_y,
    legend_fontsize=8,
    allow_rescale_x=True,
    show_twin_k_axis=False,
)
# ax.semilogy()
from matplotlib.ticker import MultipleLocator
ax.yaxis.set_major_locator(MultipleLocator(1))
ax.yaxis.set_minor_locator(MultipleLocator(0.2))
ax.grid(which='minor', linestyle=':', linewidth=0.8, axis='y')
ax.grid(which='major', linestyle='-', linewidth=0.8)

# if not rescale_y:
#     z = a*z_mult
#     import rigiddynamics
#     D_SE = common.stokes_einstein_D(sigma)
#     ax.axhline(D_SE, color='black', linestyle=':', label='stokes-einstein D')
#     D_SE_wall = D_SE * rigiddynamics.theory.Dt_correction_para(a/z)
#     ax.axhline(D_SE_wall, color='gray', linestyle=':', label=f'stokes-einstein D, wall at z={z/a}a')
#     D_SE_wall_particle = D_SE_wall * (1 - 0.85 * phi)
#     ax.axhline(D_SE_wall_particle, color='gray', linestyle='--', label=f'stokes-einstein D , wall at z={z/a}a, particle lub')

# ax.legend(fontsize=7)
ax.set_ylim(0.6, 10)

common.save_fig(fig, 'workflows/figures/eleanorsmall024.pdf', hide_metadata=True)
common.save_fig(fig, 'workflows/figures/eleanorsmall024.png')

# python run.py --wall=single_wall_walllub_particlelub --phi=0.181 --method=montecarlo_full --zoffset=2 --a=1.005 --L=300 --num_is=200