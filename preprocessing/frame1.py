import numpy as np
import matplotlib.pyplot as plt
import common
import sys
import matplotlib.cm
import matplotlib.patches
import preprocessing.stack_movie

SMALL = False
REMOVE_BACKGROUND = False

ANNOTATE_PACK_FRAC = False
ANNOTATE_PARTICLE_DIAMETER = False

# DIFF_FRAMES = 1
DIFF_FRAMES = False

SLICES = False

SCALE_BAR = False

# THIS SHOULD USE STACK_MOVIE.PY!!

def go(file, ax, frame=0, annotation_color='black'):
    data = common.load(f'preprocessing/data/stack_{file}.npz')
    # data = common.load('data/alice_stack_0.02.npz')
    # data = common.load('data/stack_alice_0.66.npz')
    stack = data['stack']
    pixel_size = data['pixel_size']
    window_size_x = stack.shape[1] * pixel_size
    window_size_y = stack.shape[2] * pixel_size

    frame = stack[frame, :, :]

    
    vmin = np.quantile(frame, 0.01)
    vmax = np.quantile(frame, 0.98)

    preprocessing.stack_movie.show_single_frame(
        file,
        ax, frame, pixel_size, window_size_x, window_size_y,
        # channel=None,
        vmin=vmin, vmax=vmax,
        # hide_scale_bar=False,
        annotation_color=annotation_color
    )
    
    return stack

if __name__ == '__main__':
        for file in common.files_from_argv('preprocessing/data/', 'stack_'):

            fig, ax = plt.subplots(1, 1, figsize=(2.3, 2.3) if SMALL else (3, 3))

            stack = go(file, ax)


            # if SMALL and file.startswith('eleanor0'):
            #     # ax.set_ylim(000, min(500, stack.shape[2]))
            #     # ax.set_xlim(000, min(500, stack.shape[1]))
            #     stack = stack[:, :500, :500]
            # if SMALL and file == 'pierre_exp':
            #     ax.set_ylim(000, 300)
            #     ax.set_xlim(000, 300)
            # if SMALL and file.startswith('marine'):
            #     ax.set_ylim(000, 150)
            #     ax.set_xlim(000, 150)

            # if DIFF_FRAMES:
            #     frame1 = stack[DIFF_FRAMES, :, :] - stack[0, :, :]
            # else:
            #     frame1 = stack[0, :, :]

            # if REMOVE_BACKGROUND:
            #     print('subtracting background!!!')
            #     frame1 = frame1 - stack.mean(axis=0)

            # cmap = matplotlib.cm.Greys
            # if file.startswith('marine'):
            #     cmap = matplotlib.cm.Greys_r

            # # print(frame1.min(), frame1.max(), frame1.mean())
            # # sorted = np.sort(frame1.flatten())
            # ax.imshow(frame1, cmap=cmap, interpolation='none')
            # # plt.imshow(stack.min(axis=0))
            
            # # excess = stack - stack.min(axis=0)
            # # print(stack[:, :, timestep].mean())
            # print(file, frame1.mean()/(frame1.max()-frame1.min()))

            # color = 'white' if frame1.mean()/(frame1.max()-frame1.min()) < 0.2 else 'black'
            # # color = 'black'


            # try:
            #     if ANNOTATE_PARTICLE_DIAMETER:
            #         data2 = common.load(f'particle_detection/data/particles_{file}.npz')
            #         sigma = data2.get('particle_diameter')
            #         if not sigma or np.isnan(sigma):
            #             sigma = data2['particle_diameter_calced']
            #             assert not np.isnan(sigma)
            #         label = fr'$\sigma={sigma:.2f}\mathrm{{\mu m}}$'
            #         ax.text(0.45, 0.05, label, color=color, transform=ax.transAxes,
            #                     horizontalalignment='left', verticalalignment='bottom')
                    
            #     if ANNOTATE_PACK_FRAC:
            #         if pack_frac := data.get('pack_frac_given'):
            #             ax.text(0.45, 0.15, f'$\phi={pack_frac:.2f}$', color=color, transform=ax.transAxes,
            #                         horizontalalignment='left', verticalalignment='bottom')
            # except:
            #     print('failed to find particle diameter / pack frac for annotations')

            # if SCALE_BAR:
            #     common.add_scale_bar(ax, data['pixel_size'], color=color)


            if SLICES:
                for i in range(SLICES):
                    rect = matplotlib.patches.Rectangle(
                        xy=(0, i*stack.shape[2]/SLICES), width=stack.shape[1], height=stack.shape[2]/SLICES,
                        edgecolor='red', facecolor='none'
                    )
                    ax.add_patch(rect)

            filename = f'frame1_{file}'
            if REMOVE_BACKGROUND:
                filename += '_bkgrem'
            if SLICES:
                filename += f'_slices{SLICES}'
            if DIFF_FRAMES:
                filename += f'_diff{DIFF_FRAMES}'

            common.save_fig(fig, f'preprocessing/figures_png/{filename}.png', dpi=600, only_plot=True)
            # common.save_fig(fig, f'/home/acarter/presentations/cmd31/figures/frame1_{file}.png', dpi=300, only_plot=True)