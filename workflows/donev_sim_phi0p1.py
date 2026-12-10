import visualisation.Ds_overlapped_mult
import matplotlib.pyplot as plt
import common
import numpy as np
import rigiddynamics

fig, ax = plt.subplots(figsize=(5, 4))

# raise Exception(f'D0 from first quad: {D0_firstquad}')

phi = 0.1
sigma = 1.395*2
z_mult = 1.06

rescale_y = True
# rescale_y = False

z_mult_str = f'{z_mult:.2f}a'
a = sigma/2
z = z_mult * a

shortfile = 'ld_nbody_flat_0.1_singlewall_L2560_t1h_1s_dt125'
longfile  = 'ld_nbody_flat_0.1_singlewall_L2560_t8h_32s_dt125'
msdfile = 'ld_nbody_flat_0.1_singlewall_L2560_t1h_1s_dt125_2d'

visualisation.Ds_overlapped_mult.go(
    (
        dict(
            file=shortfile,
            source='f_t1',
            # plot_index=np.index_exp[:16],
            msd=msdfile,
            # msd=D0_firstquad,
            # label='experiment',
        ),
        dict(
            file=shortfile,
            source='MSD_first',
            msd=msdfile,
            # msd=D0_firstquad,
            label='MSD',
            linestyle='-'
        ),
        dict(
            file=longfile,
            source='f_t1024',
            # plot_index=np.index_exp[16:-5],
            msd=msdfile,
            # label=None,
            # color='tab:blue'
        ),
        dict(
            file=shortfile,
            source='D0Sk_theory',
            # msd='eleanorsmall016short',
            msd = common.stokes_einstein_D(sigma) * rigiddynamics.theory.Dt_correction_para(a/z),
            label = 'theory, no hydro',
            phi = phi,
            sigma = sigma,
        ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file=hydrofile_wall,
        #     label = f'theory, hydro + wall lubrication z={z_mult_str}',
        #     phi = phi,
        #     sigma = sigma,
        #     Lmax = 500,
        # ),
        # dict(
        #     file='eleanorsmall016short',
        #     source='D_of_L_theory_hydro',
        #     # plot_index=np.index_exp[30:-30],
        #     # msd_file='eleanorsmall016short',
        #     hydro_source_file=hydrofile_wall_particle,
        #     label = f'theory, hydro + wall + particle lubrication $z={z_mult_str}$',
        #     phi = phi,
        #     sigma = sigma,
        #     Lmax = 500,
        # ),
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

if not rescale_y:
    z = a*z_mult
    D_SE = common.stokes_einstein_D(sigma)
    ax.axhline(D_SE, color='black', linestyle=':', label='stokes-einstein D')
    D_SE_wall = D_SE * rigiddynamics.theory.Dt_correction_para(a/z)
    ax.axhline(D_SE_wall, color='gray', linestyle=':', label=f'stokes-einstein D, wall at z={z/a}a')
    D_SE_wall_particle = D_SE_wall * (1 - 0.85 * phi)
    ax.axhline(D_SE_wall_particle, color='gray', linestyle='--', label=f'stokes-einstein D , wall at z={z/a}a, particle lub')

ax.legend(fontsize=7)
ax.set_xlim(1e-1, 2e2)
if rescale_y:
    ax.set_ylim(0.8, 3)
else:
    ax.set_ylim(2.5e-2, 1e-1)


from matplotlib.ticker import MultipleLocator
ax.yaxis.set_major_locator(MultipleLocator(0.5))
ax.yaxis.set_minor_locator(MultipleLocator(0.1))
ax.grid(which='minor', linestyle=':', linewidth=0.8)
ax.grid(which='major', linestyle='-', linewidth=0.8)

common.save_fig(fig, 'workflows/figures/donev_phi0p1.pdf', hide_metadata=True)
common.save_fig(fig, 'workflows/figures/donev_phi0p1.png')

data = common.load(f'particle_detection/data/particles_{shortfile}.npz')
particles = data['particles']
z_short = particles[:, 2]
a = data['particle_diameter']/2
data = common.load(f'particle_detection/data/particles_{longfile}.npz')
particles = data['particles']
a_long = data['particle_diameter']/2
assert a == a_long, f'particle diameter mismatch: {a} vs {a_long}'
z_long = particles[:, 2]
print(f'z mean: {z_short.mean()/a}')
print(f'z mean: {z_long.mean()/a}')