import workflows.thesis.common
import box_counting.showN1N2
import matplotlib.pyplot as plt

# python -m box_counting.calc_pnv_triangle sim_nohydro_0.1_L320_short_drifted_const_v1
# python -m MSD.calc sim_nohydro_0.1_L320_short_unwrap
# python -m MSD.show sim_nohydro_0.1_L320_short_unwrap

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_halfpage)

box_counting.showN1N2.go('sim_nohydro_001_L320_short_drifted_const_v1_aspect1_triangle', ax)

workflows.thesis.common.savefig(fig, 'workflows/thesis/figures/pnv_triangle_0.01.pdf')

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_halfpage)

box_counting.showN1N2.go('sim_nohydro_0.2_L320_short_drifted_const_v1_aspect1_triangle', ax)

workflows.thesis.common.savefig(fig, 'workflows/thesis/figures/pnv_triangle_0.2.pdf')