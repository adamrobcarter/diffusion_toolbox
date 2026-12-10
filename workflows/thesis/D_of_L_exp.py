import visualisation.Ds_overlapped_mult
import matplotlib.pyplot as plt
import common
import numpy as np
import workflows.thesis.common

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_halfpage)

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
        # dict(
        #     file='eleanorsmall016short',
        #     source='MSD_first',
        #     msd='eleanorsmall016short',
        #     # msd=D0_firstquad,
        #     label='experiment MSD',
        #     linestyle='-'
        # ),
        dict(
            file='eleanorsmall016long',
            source='timescaleint_nofit_cropped_var',
            plot_index=np.index_exp[16:-5],
            msd='eleanorsmall016short',
            label=None,
            color=workflows.thesis.common.COLOR_EXPERIMENT_DIFF,
            marker=workflows.thesis.common.MARKER_EXPERIMENT_DIFF,
        ),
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
        # dict(
        #     file='eleanorsmall016short',
        #     source='boxcounting_first_quad',
        #     msd=D0_firstquad,
        #     label = 'boxcounnting first quad',
        # ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file='/data2/acarter/direct_to_H/' 'data/H_of_k_L640_numkbins60_single_wall_walllub_phi0.181_maxk10.0_montecarlo_zpos1.05a_zwidth0.0a_numis10.npz',
        #     label = 'theory, hydro + wall lubrication old',
        #     phi = 0.181,
        #     sigma = 2.01,
        # ),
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
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file='/data2/acarter/direct_to_H/' 'data/H_of_k_L100_numkbins60_single_wall_walllub_phi0.181_maxk10.0_montecarlo_full_zpos1.10a_zwidth0.0a_numis10.npz',
        #     label = 'theory, hydro + wall lubrication full L100',
        #     phi = 0.181,
        #     sigma = 2.01,
        # ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file='/data2/acarter/direct_to_H/' 'data/H_of_k_L200_numkbins60_single_wall_walllub_particlelub_phi0.181_maxk10.0_montecarlo_full_zpos1.05a_zwidth0.0a_numis10.npz',
        #     label = 'theory, hydro + wall + particle lubrication $z=1.05a$',
        #     phi = 0.181,
        #     sigma = 2.01,
        # ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file=hydrofile_wall_particle,
        #     label = f'theory, hydro., lubrication',
        #     phi = phi,
        #     sigma = sigma,
        #     Lmax = 100,
        #     color = workflows.thesis.common.COLOR_MONTECARLO_LUBCORR,
        # ),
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
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file='/data2/acarter/direct_to_H/' 'data/H_of_k_L200_numkbins60_nohydro_phi0.181_maxk10.0_montecarlo_full_zpos1.10a_zwidth0.0a_numis10.npz',
        #     label = 'theory, nohydro H',
        #     linestyle='dotted',
        #     phi = 0.181,
        #     sigma = 2.01,
        # ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file='/data2/acarter/direct_to_H/' 'data/H_of_k_L200_numkbins60_nohydro_walllub_phi0.181_maxk10.0_montecarlo_full_zpos1.10a_zwidth0.0a_numis10.npz',
        #     label = 'theory, nohydro + wall lubrication',
        #     phi = 0.181,
        #     sigma = 2.01,
        # ),
        # dict(
        #     file='eleanorsmall016short_bhwindow',
        #     source='f_t1',
        #     plot_index=np.index_exp[5:],
        #     msd='eleanorsmall016short',
        #     # msd=D0_firstquad,
        #     label='experiment',
        # ),
        # dict(
        #     file='eleanorsmall016long_bhwindow',
        #     source='f_t40',
        #     plot_index=np.index_exp[5:],
        #     msd='eleanorsmall016short',
        #     # msd=D0_firstquad,
        #     label='$f(k, t=40)$',
        # ),
        # dict(
        #     file='eleanorsmall016long_bhwindow',
        #     source='f_t160',
        #     plot_index=np.index_exp[5:],
        #     msd='eleanorsmall016short',
        #     # msd=D0_firstquad,
        #     label='$f(k, t=160)$',
        # ),
        # dict(
        #     file='eleanorsmall016long_bhwindow',
        #     source='f_t640',
        #     plot_index=np.index_exp[5:],
        #     msd='eleanorsmall016short',
        #     # msd=D0_firstquad,
        #     label='$f(k, t=640)$',
        # ),
        # dict(
        #     file='eleanorsmall016long_bhwindow',
        #     source='f_t2560',
        #     plot_index=np.index_exp[5:],
        #     msd='eleanorsmall016short',
        #     # msd=D0_firstquad,
        #     label='$f(k, t=2560)$',
        # ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='D0Sk_theory',
        #     # plot_index=np.index_exp[30:-30],
        #     msd='eleanorsmall016short',
        #     label = f'$D(k)$ no hydro, D0 from MSD',
        #     phi = phi,
        #     sigma = sigma,
        # ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='Dk_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     msd='eleanorsmall016short',
        #     # msd = 5,
        #     hydro_source_file=hydrofile_wall_particle,
        #     label = f'$D(k)$ hydro, wall+particle lub, D0 from MSD',
        #     phi = phi,
        #     sigma = sigma,
        #     mult = 1.5
        # ),
    ),
    ax = ax,
    plot_against_k=False,
    discrete_colors=True,
    allow_rescale_y=rescale_y,
    allow_rescale_x=True,
    show_twin_k_axis=False,
)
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

ax.set_xlim(1e-1, 4.5e1)
ax.set_ylabel(r'$D(L) / D_\mathrm{self}$')

common.save_fig(fig, 'workflows/thesis/figures/D_of_L_exp.pdf', hide_metadata=True)
common.save_fig(fig, 'workflows/thesis/figures/D_of_L_exp.png')

# python run.py --wall=single_wall --phi=0.181 --method=montecarlo_full --zoffset=1.23 --a=1.005 --L=300 --num_is=200
# python run.py --wall=single_wall --phi=0.181 --method=montecarlo_full --zoffset=1.23 --a=1.005 --L=100 --num_is=100 --nblobs=162 --solver=NBody