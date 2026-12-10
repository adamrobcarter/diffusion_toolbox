import matplotlib.pyplot as plt
import common
import stepsize.calc
import workflows.thesis.common
import matplotlib.transforms
import matplotlib.gridspec as gridspec
import numpy as np

path = 'presentations/defence/figures'

# fig, axs = plt.subplots(1, 3, figsize=(workflows.thesis.common.textwidth, 2.2))
fig = plt.figure(figsize=(4.8, 2.3))
gs = gridspec.GridSpec(1, 3, figure=fig, bottom=0.32, wspace=0.08)

ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])
ax3 = fig.add_subplot(gs[0, 2])
axs = [ax1, ax2, ax3]

# fig, axs = plt.subplots(1, 3, figsize=(workflows.thesis.common.textwidth, 2.2))
fig_disp = plt.figure(figsize=(workflows.thesis.common.textwidth, 2.2))
gs_disp = gridspec.GridSpec(1, 3, figure=fig_disp, bottom=0.25, wspace=0.3)

ax1_disp = fig_disp.add_subplot(gs_disp[0, 0])
ax2_disp = fig_disp.add_subplot(gs_disp[0, 1])
ax3_disp = fig_disp.add_subplot(gs_disp[0, 2])
axs_disp = [ax1_disp, ax2_disp, ax3_disp]

xs = ['bulk', 'Si90', 'PMMA90', 'Si110', 'Si125', 'PMMA125']
colors = ['tab:blue',
    'tab:orange',
    'tab:green',
    'tab:red',
    'tab:purple',
    'tab:brown'
]
xlabels = ['bulk', r'Silica \SI{90}{\micro\meter}', r'PMMA \SI{90}{\micro\meter}', r'Silica \SI{110}{\micro\meter}', r'Silica \SI{125}{\micro\meter}', r'PMMA \SI{125}{\micro\meter}']
xlabels_bulk = ['bulk', '', '', '', '', '']
diameters = [9.2, 7.75, 4]

files = {
    #2.2.2 PMMA125
    #4.0.1 PMMA125
    #4.0.1 PMMA125
    #7.0.3 PMMA125
    #7.0.4 PMMA125
    #9.0.3 PMMA125
    #9.0.5 PMMA125
    '0013_0000_0002_movavrem': 'bulk', # Si4

    '0023_0000_0002_movavrem': 'bulk',

    '0029_0000_0001_movavrem': 'bulk',

    'PMMA125 Si7': {
        '0004_0000_0001_movavrem': 'PMMA125',
        '0004_0000_0002_movavrem': 'PMMA125',
        # these two look very similar, so merge
        '0007_0000_0003_movavrem': 'PMMA125',
        '0007_0000_0004_movavrem': 'PMMA125',
    },
    'PMMA125 Si9': {
        '0009_0000_0003_movavrem': 'PMMA125',
        '0009_0000_0005_movavrem': 'PMMA125',
    },
    'PMMA90 Si7': {
        '0010_0000_0001_movavrem': 'PMMA90',
        '0010_0000_0002_movavrem': 'PMMA90',
    },
    # 'PMMA90 Si7 - 2': { not done yet
    #     '0047_0000_0003_movavrem': 'PMMA90',
    #     '0047_0000_0004_movavrem': 'PMMA90',
    # },
    'PMMA125 Si4': {
        '0015_0000_0001_movavrem': 'PMMA125',
        '0015_0000_0002_movavrem': 'PMMA125',
        '0015_0000_0003_movavrem': 'PMMA125',
    },
    'PMMA90 Si4 - 2': {
        '0017_0000_0002_movavrem': 'PMMA90',
        '0017_0000_0003_movavrem': 'PMMA90',
    },
    # 'PMMA90 Si4': { # bad
    #     '0020_0000_0005_movavrem': 'PMMA90',
    #     '0020_0000_0006_movavrem': 'PMMA90',
    # },
    'PMMA90 Si4 - 2': {
        '0028_0000_0003_movavrem': 'PMMA90',
        '0028_0000_0004_movavrem': 'PMMA90',
        # '0028_0000_0005_movavrem': 'PMMA90', too big to load on isis
    },
    # '0022_0002_0006_movavrem': 'bulk', wrong

    '0045_0000_0002_movavrem_rolling5': 'Si90',

    
    'Si125 Si9': {
        '0034_0000_0001_movavrem_rolling5': 'Si125',
        # look similar so merge
        '0036_0000_0003_movavrem_rolling5': 'Si125',
        '0036_0000_0004_movavrem_rolling5': 'Si125',
    },
    'Si125 Si7': {
        '0032_0000_0003_movavrem_rolling5': 'Si125',
    },
    'Si125 Si4': {
        '0038_0000_0001_movavrem_rolling5': 'Si125',
        '0038_0000_0002_movavrem_rolling5': 'Si125',
    },

    'Si110 Si4': {
        '0053_0000_0002_movavrem_rolling5': 'Si110',
        '0053_0000_0003_movavrem_rolling5': 'Si110',
        '0053_0000_0004_movavrem_rolling5': 'Si110',
        '0053_0000_0005_movavrem_rolling5': 'Si110',
        '0053_0000_0006_movavrem_rolling5': 'Si110',
    },
    'Si110 Si7': {
        '0054_0000_0001_movavrem_rolling5': 'Si110',
        '0054_0000_0002_movavrem_rolling5': 'Si110',
        '0054_0000_0003_movavrem_rolling5': 'Si110',
    },
    'Si110 Si9': {
        '0056_0000_0001_movavrem_rolling5': 'Si110',
        '0056_0000_0002_movavrem_rolling5': 'Si110',
        '0056_0000_0003_movavrem_rolling5': 'Si110', # bad, not worth it
        '0056_0000_0004_movavrem_rolling5': 'Si110', # kinda bad
        '0056_0000_0005_movavrem_rolling5': 'Si110', # kinda bad
    },
    
    'Si90 Si4': {
        '0043_0000_0001_movavrem_rolling5': 'Si90',
        '0043_0000_0002_movavrem_rolling5': 'Si90',
    },
    'Si90 Si9': {
        '0044_0000_0002_movavrem_rolling5': 'Si90',
        '0044_0000_0004_movavrem_rolling5': 'Si90',
    },
}

for i, ax in enumerate(axs):
    ax.set_xticks(range(len(xs)))
    ax.set_xticklabels(xlabels_bulk, rotation=-45, ha='left')
    offset = matplotlib.transforms.ScaledTranslation(-5/72, 0, ax.figure.dpi_scale_trans)
    for label in ax.get_xticklabels():
        label.set_transform(label.get_transform() + offset)

    ax.set_title(fr'\SI{{{diameters[i]}}}{{\micro\meter}}')
    edge = 0.5
    ax.set_xlim(-edge, len(xs)-1+edge)

# for i, ax in enumerate(axs_disp):
#     ax.set_xticks(range(len(xs)))
#     ax.set_xticklabels(xlabels, rotation=-45, ha='left')
#     offset = matplotlib.transforms.ScaledTranslation(-5/72, 0, ax.figure.dpi_scale_trans)
#     for label in ax.get_xticklabels():
#         label.set_transform(label.get_transform() + offset)

#     ax.set_title(fr'\SI{{{diameters[i]}}}{{\micro\meter}}')


# axs[0].set_ylabel(f'longitudinal velocity ({workflows.thesis.common.micrometer_per_second})')
# axs[0].set_ylabel(r'$v_\text{measured} / v_\text{theory,free space}$', fontsize=15)
axs[0].set_ylabel(r'$\text{velocity}/\text{theoretical bulk velocity}$')
# axs_disp[0].set_ylabel()


def add_points(bulk, diameter):
    bulk_vs = {}

    for filegroup in files:
        vs = []
        v_uncs = []
        ns = []

        xwidth = []

        if type(files[filegroup]) == dict:
            for file in files[filegroup]:
                filename = f'faxtor2_{file}'
            # recalculate
            # stepsize.calc.go(filename)

                data = common.load(f'visualisation/data/velocities_{filename}.npz')
                v = data['y_speed']
                v_unc = data['y_speed_std']
                vs.append(v)
                v_uncs.append(v_unc)
                ns.append(data['num_points'])
                matrix = files[filegroup][file]

            # xwidth.append(data['x_step_std']*2*data['time_step']/2)
                xwidth.append(data['x_step_std'])

            print('ns', ns)
            v = np.average(vs, weights=ns)

            weights = ns / np.sum(ns)
            variances = np.array(v_uncs)**2
            v_var = np.sum(weights*variances) + np.sum(weights*(vs - v)**2)

            xwidth = np.average(xwidth, weights=ns)

        else:
            filename = f'faxtor2_{filegroup}'
            data = common.load(f'visualisation/data/velocities_{filename}.npz')
            v = data['y_speed']
            v_unc = data['y_speed_std']
            matrix = files[filegroup]

        # xwidth = data['x_step_std']*2*data['time_step']/2
            xwidth = data['x_step_std']

        if matrix == 'bulk':
            bulk_vs[float(data['particle_diameter'])] = v
        bulk_v_old = bulk_vs[float(data['particle_diameter'])]

        bulk_v = common.stokes_einstein_v(float(data['particle_diameter']), rho_particle=2648)
        bulk_v_3 = (2648-1000)*(data['particle_diameter']/2*0.000001)**2 * 9.81/(9*1e-3)*1000000
        print('bulk v', bulk_v, bulk_v_old, bulk_v_3, 'diameter', data['particle_diameter'])
        bulk_v = bulk_v_3

        x = xs.index(matrix)
        ax = axs[diameters.index(data['particle_diameter'])]
        ax_disp = axs_disp[diameters.index(data['particle_diameter'])]

        show = ((matrix == 'bulk') == bulk) and diameter==data['particle_diameter']
        if show:
            ax.errorbar(x, v/bulk_v, yerr=v_unc/bulk_v, marker='o',# capsize=4,
                color=colors[x], linestyle='none')
    # ax_disp.errorbar(x, xwidth, marker='o', capsize=4,
    #             color=colors[x], linestyle='none')

        print(matrix, data['particle_diameter'], v/bulk_v)

add_points(bulk=True, diameter=9.2)
add_points(bulk=True, diameter=7.75)
add_points(bulk=True, diameter=4)

ax3.yaxis.tick_right()

for ax in axs:
    ax.set_ylim(bottom=0, top=1.52)
    ax.set_yticks([0, 1], minor=False)
    ax.set_yticks(np.arange(0, 1.5, 0.2), minor=True)
    ax.grid(axis='y', alpha=0.5, which='major')
    ax.grid(axis='y', alpha=0.3, which='minor')

# axs[diameters.index(4)].errorbar(xs.index('PMMA125'), 7.959/bulk_v/6.5, marker='*', capsize=4,
#                 color='black')
# axs[diameters.index(4)].errorbar(xs.index('bulk'), 7.959/bulk_v, yerr=1.44/bulk_v, marker='*', capsize=4,
#                 color='black')

# stepsize.calc.go('faxtor2_0045_0000_0002_movavrem', yax, xax, logy=True, nbins=50)
# # yax.get_yaxis().set_ticks([])
# # xax.get_yaxis().set_ticks([])
# xax.set_xlabel(f'transverse velocity ({workflows.thesis.common.micrometer_per_second})')
# yax.set_xlabel(f'longitudinal velocity ({workflows.thesis.common.micrometer_per_second})')

ax2.tick_params(labelleft=False) 
ax3.tick_params(labelleft=False)
ax1.tick_params(axis='y', which='minor', labelsize='small')
ax3.tick_params(axis='y', which='minor', labelsize='small')
ax1.yaxis.set_minor_formatter(matplotlib.ticker.FormatStrFormatter(r'$%.1f$'))
ax3.yaxis.set_minor_formatter(matplotlib.ticker.FormatStrFormatter(r'$%.1f$'))

fig.tight_layout()

common.save_fig(fig, f'{path}/faxtor_velocities-0.pdf', hide_metadata=True, touch_sizing=False)
common.save_fig(fig, f'{path}/faxtor_velocities-0.png', hide_metadata=True, touch_sizing=False)


ax1.set_xticklabels(xlabels, rotation=-45, ha='left')
offset = matplotlib.transforms.ScaledTranslation(-5/72, 0, ax.figure.dpi_scale_trans)
for label in ax1.get_xticklabels():
    label.set_transform(label.get_transform() + offset)


add_points(bulk=False, diameter=9.2)

# ax2.set_visible(False)
# ax3.set_visible(False)
common.save_fig(fig, f'{path}/faxtor_velocities-1.pdf', hide_metadata=True, touch_sizing=False)
common.save_fig(fig, f'{path}/faxtor_velocities-1.png', hide_metadata=True, touch_sizing=False)

add_points(bulk=False, diameter=7.75)

ax2.set_xticklabels(xlabels, rotation=-45, ha='left')
offset = matplotlib.transforms.ScaledTranslation(-5/72, 0, ax.figure.dpi_scale_trans)
for label in ax2.get_xticklabels():
    label.set_transform(label.get_transform() + offset)
# ax2.set_visible(True)
common.save_fig(fig, f'{path}/faxtor_velocities-2.pdf', hide_metadata=True, touch_sizing=False)
common.save_fig(fig, f'{path}/faxtor_velocities-2.png', hide_metadata=True, touch_sizing=False)

add_points(bulk=False, diameter=4)

ax3.set_xticklabels(xlabels, rotation=-45, ha='left')
offset = matplotlib.transforms.ScaledTranslation(-5/72, 0, ax.figure.dpi_scale_trans)
for label in ax3.get_xticklabels():
    label.set_transform(label.get_transform() + offset)
# ax3.set_visible(True)
common.save_fig(fig, f'{path}/faxtor_velocities-3.png', hide_metadata=True, touch_sizing=False, dpi=200)
common.save_fig(fig, f'{path}/faxtor_velocities-3.pdf', hide_metadata=True, touch_sizing=False)

# common.save_fig(fig_disp, 'visualisation/figures_png/faxtor_disp.png', hide_metadata=True, dpi=200)
# common.save_fig(fig_disp, 'visualisation/figures_png/faxtor_disp.pdf', hide_metadata=True)
