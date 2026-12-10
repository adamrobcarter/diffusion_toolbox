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
        # dict(
        #     file='eleanorsmall016long',
        #     source='D0Sk_theory',
        #     label='theory (no hydro)',
        #     color=THEORY_COLOR,
        #     sigma=2.79,
        #     phi=0.114,
        #     msd='eleanorsmall016long'
        # ),
        dict(
            file='eleanorsmall016short',
            source='f_t1',
            label = 'experiment t1',
        ),
        dict(
            file='eleanorsmall016short',
            source='f_t4',
            label = 'experiment t4',
        ),
        dict(
            file='eleanorsmall016short_bhwindow',
            source='f_t1',
            label = 'experiment t1 bhw',
            marker = '*',
        ),
        dict(
            file='eleanorsmall016short_bhwindow',
            source='f_t4',
            label = 'experiment t4 bhw',
            marker = '*',
        ),
        # dict(
        #     file='eleanorsmall016long',
        #     source='f_t40',
        #     label = 'experiment',
        #     color=COLOR_NONWINDOWED,
        #     marker='o',
        # ),
        # dict(
        #     file='eleanorsmall016long_bhwindow',
        #     source='f_first',
        #     label= 'exp., BH window t0',
        # ),
        # dict(
        #     file='eleanorsmall016long_bhwindow',
        #     source='f_t40',
        #     label= 'exp., BH window t40',
        # ),
        # dict(
        #     file='eleanorsmall016long_bhwindow',
        #     source='f_t160',
        #     label= 'exp., BH window t160',
        # ),
    ],
    # labels=['theory', 'exp.', 'exp., BH window'],
    ax=ax,
    plot_against_k=True,
    allow_rescale_x=True,
    show_twin_k_axis=False,
    # **Ds_ov_mult_props,
    # markers=['none', MARKER_FKT, MARKER_FKT],
    # colors=[COLOR_PHI011_FKT_THEORY, COLOR_PHI011_FKT, 'tab:blue'],
    legend_fontsize=workflows.thesis.common.matplotlib.rcParams['font.size'],
    discrete_colors=True,
)

ax.set_xlim(0.2, 6)
ax.set_ylim(0.87, 10)

workflows.thesis.common.savefig(fig, 'workflows/thesis/figures/windowing_eleanorsmall.pdf')