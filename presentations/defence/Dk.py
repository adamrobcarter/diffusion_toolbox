import matplotlib.pyplot as plt
import visualisation.Ds_overlapped_mult
import common
from presentations.paper1 import SIMULATION_SOURCE_002, SIMULATION_SOURCE_011, MERGE_TYPE_TIMESCALEINT, COLOR_PHI002, COLOR_PHI002_THEORY, \
    COLOR_PHI011_alt, COLOR_PHI011_THEORY, MARKER_FKT, LINESTYLE_FKT, PHI_FILE_LABELS, DS_OVERLAPPED_YLIM_FKT_SMALL, \
        DS_OVERLAPPED_XLIM_L_FOR_FKT, COLOR_PHI011, MARKER_COUNTING, LINESTYLE_COUNTING, DS_OVERLAPPED_YLIM, DS_OVERLAPPED_XLIM, ticks_0p5

path = 'presentations/defence/figures'

################## first plot - just sim ##########################
fig, ax = plt.subplots(figsize=(3, 3))

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            source = 'f_first_first',
            file = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
            color = COLOR_PHI011_alt,
            marker = MARKER_FKT,
            linestyle = 'none',
            label = PHI_FILE_LABELS[1] + ', simulation'
        ),
        dict(
            source = 'D0Sk_theory',
            phi = 0.114,
            sigma = 2.97,
            msd = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
            color = COLOR_PHI011_THEORY,
            marker = 'none',
            linestyle = LINESTYLE_FKT,
            label = PHI_FILE_LABELS[1] + ', theory'
        ),
    ],
    ax=ax,
    allow_rescale_x=True,
    plot_against_k=True,
)
ax.set_ylim(*DS_OVERLAPPED_YLIM_FKT_SMALL)
ax.set_xlim(*DS_OVERLAPPED_XLIM_L_FOR_FKT)
# ax_a.yaxis.labelpad = -5
ax.xaxis.labelpad = -5

common.save_fig(fig, f'{path}/Dk_sim.pdf', hide_metadata=True)

ax.annotate(r'$D_\mathrm{self}$', xy=(3, 1), xytext=(0.3, 1),
            arrowprops=dict(arrowstyle='->', linewidth=1),
            annotation_clip=False, va='center', fontsize=12,
            backgroundcolor='white')

common.save_fig(fig, f'{path}/Dk_sim_Dself.pdf', hide_metadata=True)

Dcoll = 1/common.S_k_zero(0.114)
ax.annotate(r'$D_\mathrm{coll}$', xy=(0.7, Dcoll), xytext=(3, Dcoll),
            arrowprops=dict(arrowstyle='->', linewidth=1),
            annotation_clip=False, va='center', fontsize=12)

common.save_fig(fig, f'{path}/Dk_sim_DselfDcoll.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/Dk_sim_DselfDcoll.png')





fig, ax = plt.subplots(figsize=(3, 3))

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            source = 'f_first_first',
            file = 'eleanorlong010',
            color = COLOR_PHI011_alt,
            marker = MARKER_FKT,
            linestyle = 'none',
            label = PHI_FILE_LABELS[1] + ', experiment',
        ),
        dict(
            source = 'D0Sk_theory',
            msd = 'eleanorlong010',
            color = COLOR_PHI011_THEORY,
            marker = 'none',
            linestyle = LINESTYLE_FKT,
            phi = 0.114,
            sigma = 2.97,
            label = PHI_FILE_LABELS[1] + ', theory',
        ),
    ],
    ax=ax,
    allow_rescale_x=True,
    plot_against_k=True,
)
ax.set_ylim(DS_OVERLAPPED_YLIM_FKT_SMALL[0], 5)
ax.set_xlim(*DS_OVERLAPPED_XLIM_L_FOR_FKT)
# ax.yaxis.labelpad = -5
ax.xaxis.labelpad = -5

common.save_fig(fig, f'{path}/Dk_exp.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/Dk_exp.png')



# ############################### final comparison sim ###########################
final_comp_figsize = (3.6, 3.5)
fig, ax_a = plt.subplots(1, 1, figsize=final_comp_figsize)

fig8_props = dict(
    logarithmic_y=False,
    legend_fontsize=9,
    allow_rescale_x=True,
    errorbar_alpha = 0.8,
)

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            file = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
            source = 'f_first_first',
            color = COLOR_PHI011_alt,
            marker = MARKER_FKT,
            linestyle = 'none',
            label = '$f(k, t)$',
            elinewidth = 0.8,
        ),
        dict(
            source = 'D0Sk_theory',
            color = COLOR_PHI011_THEORY,
            marker = 'none',
            linestyle = LINESTYLE_FKT,
            label = '$f(k, t)$ theory',
            sigma = 2.792,
            phi = 0.114,
            msd = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
        ),
    ],
    ax=ax_a,
    **fig8_props
)
ax_a.set_ylim(*DS_OVERLAPPED_YLIM)
ax_a.yaxis.set_major_locator(ticks_0p5)
ax_a.set_xlim(*DS_OVERLAPPED_XLIM)
ax_a.yaxis.labelpad = -1
ax_a.xaxis.labelpad = -1
# ax_a.get_legend().remove()

common.save_fig(fig, f'{path}/DL_comp_sim-partial.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/DL_comp_sim-partial.png', hide_metadata=True)


visualisation.Ds_overlapped_mult.go(
    [
        dict(
            file = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
            source = 'timescaleint_nofit_cropped_var',
            color = COLOR_PHI011,
            marker = MARKER_COUNTING,
            linestyle = 'none',
            label = 'Countoscope',
            elinewidth = 0.8,
        ),
        dict(
            # file = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
            source = 'D_of_L_theory',
            color = COLOR_PHI011_THEORY,
            marker = 'none',
            linestyle = LINESTYLE_COUNTING,
            label = 'Countoscope theory',
            sigma = 2.792,
            phi = 0.114,
            msd = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
        ),
    ],
    ax=ax_a,
    **fig8_props
)

common.save_fig(fig, f'{path}/DL_comp_sim.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/DL_comp_sim.png')


############################## final comparison exp ###########################
fig, ax_b = plt.subplots(1, 1, figsize=final_comp_figsize)

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            file = f'eleanorlong010',
            source = 'f_first_first',
            color = COLOR_PHI011_alt,
            marker = MARKER_FKT,
            linestyle = 'none',
            label = '$f(k, t)$',
            elinewidth = 0.8,
        ),
        dict(
            # file = f'eleanorlong010',
            source = 'D0Sk_theory',
            color = COLOR_PHI011_THEORY,
            marker = 'none',
            linestyle = LINESTYLE_FKT,
            label = '$f(k, t)$ theory',
            sigma = 2.792,
            phi = 0.114,
            msd = 'eleanorlong010',
        ),
    ],
    ax=ax_b,
    **fig8_props
)
ax_b.set_ylim(*DS_OVERLAPPED_YLIM)
ax_b.yaxis.set_major_locator(ticks_0p5)
ax_b.set_xlim(*DS_OVERLAPPED_XLIM)
ax_b.xaxis.labelpad = -1
# ax_b.get_legend().set_bbox_to_anchor((-0.4, 0, 1, 1))


common.save_fig(fig, f'{path}/DL_comp_exp-partial.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/DL_comp_exp-partial.png', hide_metadata=True)


visualisation.Ds_overlapped_mult.go(
    [
        dict(
            file = f'eleanorlong010',
            source = 'timescaleint_nofit_cropped_var',
            color = COLOR_PHI011,
            marker = MARKER_COUNTING,
            linestyle = 'none',
            label = 'Countoscope',
            elinewidth = 0.8,
        ),
        dict(
            # file = f'eleanorlong010',
            source = 'D_of_L_theory',
            color = COLOR_PHI011_THEORY,
            marker = 'none',
            linestyle = LINESTYLE_COUNTING,
            label = 'Countoscope theory',
            sigma = 2.792,
            phi = 0.114,
            msd = 'eleanorlong010',
        ),
    ],
    ax=ax_b,
    **fig8_props
)

common.save_fig(fig, f'{path}/DL_comp_exp.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/DL_comp_exp.png')


####################### D(L) just theory ######################
############################### final comparison sim ###########################
fig, ax_a = plt.subplots(1, 1, figsize=(3, 3))

visualisation.Ds_overlapped_mult.go(
    [
        dict(
            # file = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
            source = 'D_of_L_theory',
            color = COLOR_PHI011_THEORY,
            marker = 'none',
            linestyle = LINESTYLE_COUNTING,
            label = 'Countoscope theory',
            sigma = 2.792,
            phi = 0.114,
            msd = f'{SIMULATION_SOURCE_011}_longer_{MERGE_TYPE_TIMESCALEINT}',
            Lmax = 600,
            Lmin = 0.01,
        ),
    ],
    ax=ax_a,
    logarithmic_y=False,
    legend_fontsize=9,
    allow_rescale_x=True,
)
ax_a.set_ylim(*DS_OVERLAPPED_YLIM)
ax_a.yaxis.set_major_locator(ticks_0p5)
ax_a.set_xlim(0.02, 200)
ax_a.yaxis.labelpad = -1
ax_a.xaxis.labelpad = -1
ax_a.get_legend().remove()

common.save_fig(fig, f'{path}/DL_theory-0.pdf', hide_metadata=True)

ax_a.annotate(r'$D_\mathrm{self}$', xy=(0.1, 1), xytext=(1, 1),
            arrowprops=dict(arrowstyle='->', linewidth=1),
            annotation_clip=False, va='center', fontsize=12,
            backgroundcolor='white')

common.save_fig(fig, f'{path}/DL_theory-1.pdf', hide_metadata=True)

Dcoll = 1/common.S_k_zero(0.114)
ax_a.annotate(r'$D_\mathrm{coll}$', xy=(50, Dcoll), xytext=(2, Dcoll),
            arrowprops=dict(arrowstyle='->', linewidth=1),
            annotation_clip=False, va='center', fontsize=12)

common.save_fig(fig, f'{path}/DL_theory-2.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/DL_theory.png', hide_metadata=True)