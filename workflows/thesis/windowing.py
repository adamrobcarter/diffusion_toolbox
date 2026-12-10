import common
import workflows.thesis.common
import visualisation.Ds_overlapped_mult
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_small)

THEORY_COLOR = 'indigo'
COLOR_WINDOWED = 'tab:blue'
COLOR_NONWINDOWED = 'tab:pink'

visualisation.Ds_overlapped_mult.go(
    # ['eleanorlong001', 'eleanorlong010'],
    [
        dict(
            file='eleanorlong010',
            source='D0Sk_theory',
            label='theory (no hydro)',
            color=THEORY_COLOR,
            sigma=2.79,
            phi=0.114,
            msd='eleanorlong010'
        ),
        dict(
            file='eleanorlong010',
            source='f_first_first',
            label = 'experiment',
            color=COLOR_NONWINDOWED,
            marker='o',
        ),
        dict(
            file='eleanorlong010_bhwindow',
            source='f_first_first',
            label= 'exp., BH window',
            color=COLOR_WINDOWED,
            marker='o',
        ),
        # dict(
        #     file='eleanorlong010',
        #     source='timescaleint_nofit_cropped_var',
        #     label= 'countoscope',
        #     marker='o',
        # ),
    ],
    # labels=['theory', 'exp.', 'exp., BH window'],
    ax=ax,
    # plot_against_k=False,
    allow_rescale_x=True,
    show_twin_k_axis=False,
    # **Ds_ov_mult_props,
    # markers=['none', MARKER_FKT, MARKER_FKT],
    # colors=[COLOR_PHI011_FKT_THEORY, COLOR_PHI011_FKT, 'tab:blue'],
    legend_fontsize=workflows.thesis.common.matplotlib.rcParams['font.size'],
)

ax.set_xlim(0.26, 45)
ax.set_ylim(0.87, 4)

workflows.thesis.common.savefig(fig, 'workflows/thesis/figures/windowing.pdf')