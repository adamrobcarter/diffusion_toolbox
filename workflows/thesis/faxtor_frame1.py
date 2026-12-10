import common
import preprocessing.frame1
import matplotlib.pyplot as plt
import numpy as np

basefile = 'faxtor2_0056_0000_0001'

crop_size = 350
crop_x = 350 + np.array((0, crop_size))
crop_y = 850 + np.array((0, crop_size))
figsize = (3, 3)
dpi = 200

fig, ax = plt.subplots(figsize=figsize)
preprocessing.frame1.go(f'{basefile}', ax, annotation_color='white')
common.save_fig(fig, f'workflows/thesis/figures/faxtor_frame1.png', only_plot=True, dpi=dpi)

ax.set_xlim(crop_x)
ax.set_ylim(crop_y)
common.save_fig(fig, f'workflows/thesis/figures/faxtor_frame1_cropped.png', only_plot=True, dpi=dpi)

# fig, ax = plt.subplots(figsize=figsize)
# preprocessing.frame1.go(f'{basefile}_movavrem', ax)
# common.save_fig(fig, f'workflows/thesis/figures/faxtor_frame1_movavrem.png', only_plot=True, dpi=dpi)

# ax.set_xlim(crop_x)
# ax.set_ylim(crop_y)
# common.save_fig(fig, f'workflows/thesis/figures/faxtor_frame1_movavrem_cropped.png', only_plot=True, dpi=dpi)

# fig, ax = plt.subplots(figsize=figsize)
# preprocessing.frame1.go(f'{basefile}_movavrem_rolling5', ax, frame=0)
# common.save_fig(fig, f'workflows/thesis/figures/faxtor_frame1_movavrem_rolling.png', only_plot=True, dpi=dpi)

# ax.set_xlim(crop_x)
# ax.set_ylim(crop_y)
# common.save_fig(fig, f'workflows/thesis/figures/faxtor_frame1_movavrem_rolling_cropped.png', only_plot=True, dpi=dpi)