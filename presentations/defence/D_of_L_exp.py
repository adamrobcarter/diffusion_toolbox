import visualisation.Ds_overlapped_mult
import matplotlib.pyplot as plt
import common
import numpy as np
import workflows.thesis.common

fig, ax = plt.subplots(figsize=(2.8, 2.8))

data = common.load('visualisation/data/Ds_from_boxcounting_first_quad_eleanorsmall016short')
D0_firstquad = data['Ds'][15]
print('DDs')
print(data['Ds'])
# raise Exception(f'D0 from first quad: {D0_firstquad}')

phi = 0.181
sigma = 2.01
z_mult = 1.23

rescale_y = True
# rescale_y = False

z_mult_str = f'{z_mult:.2f}a'
a = sigma/2
z = z_mult * a

hydrofile_old               = '/data2/acarter/direct_to_H/' f'data/H_of_k_L300_numkbins60_single_wall_phi0.181_maxk10.0_montecarlo_full_zpos{z_mult_str}_zwidth0.0a_numis200.npz'
# hydrofile_wall          = '/data2/acarter/direct_to_H/' f'data/H_of_k_L300_numkbins60_single_wall_walllub_phi0.181_maxk10.0_montecarlo_full_zpos{z_mult_str}_zwidth0.0a_numis200.npz'
# hydrofile_wall_particle = '/data2/acarter/direct_to_H/' f'data/H_of_k_L300_numkbins60_single_wall_walllub_particlelub_phi0.181_maxk10.0_montecarlo_full_zpos{z_mult_str}_zwidth0.0a_numis200.npz'
hydrofile = 'workflows/thesis/data/H_of_k_L300_numkbins60_single_wall_phi0.181_maxk10.0_montecarlo_full_zpos1.23a_zwidth0.0a_repeats1_numis_all.npz'
# hydrofile_wall_particle = 'workflows/thesis/data/H_of_k_L300_numkbins60_single_wall_phi0.181_maxk10.0_montecarlo_full_zpos1.23a_zwidth0.0a_repeats1_numis_all_walllub_particlelub.npz'
hydrofile_wall_particle  = 'workflows/thesis/data/H_of_k_L100_numkbins60_single_wall_phi0.181_maxk10.0_montecarlo_full_zpos1.23a_zwidth0.0a_repeats1_numis200_nblobs162.npz'
hydrofile_wall_particle2 = 'workflows/thesis/data/H_of_k_L200_numkbins60_single_wall_phi0.181_maxk10.0_montecarlo_full_zpos1.23a_zwidth0.0a_repeats1_numis100_nblobs162.npz'

# ax.semilogy()
from matplotlib.ticker import MultipleLocator
ax.yaxis.set_major_locator(MultipleLocator(1))
ax.yaxis.set_minor_locator(MultipleLocator(0.2))
# ax.grid(which='minor', linestyle='-', linewidth=0.3, axis='y', alpha=0.4)
# ax.grid(which='major', linestyle='-', linewidth=0.8)

ax.legend(fontsize=8, loc='upper left', handlelength=1)

if not rescale_y:
    z = a*z_mult
    import rigiddynamics
    D_SE = common.stokes_einstein_D(sigma)
    ax.axhline(D_SE, color='black', linestyle=':', label='stokes-einstein D')
    D_SE_wall = D_SE * rigiddynamics.theory.Dt_correction_para(a/z)
    ax.axhline(D_SE_wall, color='gray', linestyle=':', label=f'stokes-einstein D, wall at z={z/a}a')
    D_SE_wall_particle = D_SE_wall * (1 - 0.85 * phi)
    ax.axhline(D_SE_wall_particle, color='gray', linestyle='--', label=f'stokes-einstein D , wall at z={z/a}a, particle lub')

visualisation.Ds_overlapped_mult.go(
    (
        dict(
            file='eleanorsmall016short',
            source='timescaleint_nofit_cropped_var',
            plot_index=np.index_exp[:16],
            msd='eleanorsmall016short',
            # msd=D0_firstquad,
            label='experiment',
            color=workflows.thesis.common.COLOR_EXPERIMENT_DIFF,
            marker=workflows.thesis.common.MARKER_EXPERIMENT_DIFF,
        ),
        dict(
            file='eleanorsmall016long',
            source='timescaleint_nofit_cropped_var',
            plot_index=np.index_exp[16:-5],
            msd='eleanorsmall016short',
            label=None,
            color=workflows.thesis.common.COLOR_EXPERIMENT_DIFF,
            marker=workflows.thesis.common.MARKER_EXPERIMENT_DIFF,
        ),
    ),
    ax = ax,
    plot_against_k=False,
    discrete_colors=True,
    allow_rescale_y=rescale_y,
    allow_rescale_x=True,
    show_twin_k_axis=False,
)
ax.set_xlim(1e-1, 4.5e1)
ax.set_ylabel(r'$D(L) / D_\mathrm{self}$')

common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-0.pdf', hide_metadata=True)
common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-0.png', hide_metadata=True)

visualisation.Ds_overlapped_mult.go(
    (
        dict(
            file='eleanorsmall016short',
            source='D_of_L_theory',
            # msd='eleanorsmall016short',
            msd = common.stokes_einstein_D(sigma),
            label = 'theory, no hydrodynamics',
            phi = phi,
            sigma = sigma,
            color=workflows.thesis.common.COLOR_NOHYDRO,
        ),
    ),
    ax = ax,
    plot_against_k=False,
    discrete_colors=True,
    allow_rescale_y=rescale_y,
    allow_rescale_x=True,
    show_twin_k_axis=False,
)
ax.set_xlim(1e-1, 4.5e1)
ax.set_ylabel(r'$D(L) / D_\mathrm{self}$')

common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-1.pdf', hide_metadata=True)
common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-1.png', hide_metadata=True)

visualisation.Ds_overlapped_mult.go(
    (
        dict(
            file='eleanorsmall016short',
            source='D_of_L_theory_hydro',
            # plot_index=np.index_exp[30:-30],
            # msd_file='eleanorsmall016short',
            hydro_source_file=hydrofile,
            label = f'theory, hydro.',
            phi = phi,
            sigma = sigma,
            Lmax = 300,
            color = workflows.thesis.common.COLOR_THEORY,
        ),
    ),
    ax = ax,
    plot_against_k=False,
    discrete_colors=True,
    allow_rescale_y=rescale_y,
    allow_rescale_x=True,
    show_twin_k_axis=False,
)
ax.set_xlim(1e-1, 4.5e1)
ax.set_ylabel(r'$D(L) / D_\mathrm{self}$')

common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-2.pdf', hide_metadata=True)
common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-2.png', hide_metadata=True)

visualisation.Ds_overlapped_mult.go(
    (
        dict(
            file='eleanorsmall016short',
            source='D_of_L_theory_hydro',
            # plot_index=np.index_exp[30:-30],
            # msd_file='eleanorsmall016short',
            hydro_source_file=hydrofile_wall_particle2,
            label = f'theory, hydro., lubrication',
            phi = phi,
            sigma = sigma,
            Lmax = 200,
            color = workflows.thesis.common.COLOR_MONTECARLO_162BLOBS,
        ),
    ),
    ax = ax,
    plot_against_k=False,
    discrete_colors=True,
    allow_rescale_y=rescale_y,
    allow_rescale_x=True,
    show_twin_k_axis=False,
)
ax.set_xlim(1e-1, 4.5e1)
ax.set_ylabel(r'$D(L) / D_\mathrm{self}$')

common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-3.pdf', hide_metadata=True)
common.save_fig(fig, 'presentations/defence/figures/D_of_L_exp-3.png', hide_metadata=True)






# python run.py --wall=single_wall --phi=0.181 --method=montecarlo_full --zoffset=1.23 --a=1.005 --L=300 --num_is=200
# python run.py --wall=single_wall --phi=0.181 --method=montecarlo_full --zoffset=1.23 --a=1.005 --L=100 --num_is=100 --nblobs=162 --solver=NBody