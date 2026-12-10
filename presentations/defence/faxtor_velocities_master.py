import matplotlib.pyplot as plt
import common
import stepsize.calc
import workflows.thesis.common
import matplotlib.transforms
import matplotlib.gridspec as gridspec
import numpy as np

path = 'presentations/defence/figures'

# fig, axs = plt.subplots(1, 3, figsize=(workflows.thesis.common.textwidth, 2.2))
fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_small)

xs = ['bulk', 'Si90', 'PMMA90', 'Si110', 'Si125', 'PMMA125']
colors = ['tab:blue',
    'tab:orange',
    'tab:green',
    'tab:red',
    'tab:purple',
    'tab:brown'
]
xlabels = ['bulk', r'Silica \SI{90}{\micro\meter}', r'PMMA \SI{90}{\micro\meter}', r'Silica \SI{110}{\micro\meter}', r'Silica \SI{125}{\micro\meter}', r'PMMA \SI{125}{\micro\meter}']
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

# for i, ax in enumerate(axs):
#     ax.set_xticks(range(len(xs)))
#     ax.set_xticklabels(xlabels, rotation=-45, ha='left')
#     offset = matplotlib.transforms.ScaledTranslation(-5/72, 0, ax.figure.dpi_scale_trans)
#     for label in ax.get_xticklabels():
#         label.set_transform(label.get_transform() + offset)

#     ax.set_title(fr'\SI{{{diameters[i]}}}{{\micro\meter}}')
#     edge = 0.5
#     ax.set_xlim(-edge, len(xs)-1+edge)

# for i, ax in enumerate(axs_disp):
#     ax.set_xticks(range(len(xs)))
#     ax.set_xticklabels(xlabels, rotation=-45, ha='left')
#     offset = matplotlib.transforms.ScaledTranslation(-5/72, 0, ax.figure.dpi_scale_trans)
#     for label in ax.get_xticklabels():
#         label.set_transform(label.get_transform() + offset)

#     ax.set_title(fr'\SI{{{diameters[i]}}}{{\micro\meter}}')


bulk_vs = {}

for filegroup_i, filegroup in enumerate(files):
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

    particle_diameter = data['particle_diameter']

    if matrix == 'bulk':
        bulk_vs[float(particle_diameter)] = v

    else:
        bulk_v = bulk_vs[float(particle_diameter)]

        matrix_diameter = {
            # 'bulk': float('nan'),
            'Si90':     90,
            'PMMA90':   90,
            'Si110':   110,
            'Si125':   125,
            'PMMA125': 125,
        }[matrix]

        matrix_material = {
            'Si90':    'Silica',
            'PMMA90':  'PMMA',
            'Si110':   'Silica',
            'Si125':   'Silica',
            'PMMA125': 'PMMA',
        }[matrix]

        color = {
            'Silica': 'tab:pink',
            'PMMA':   'tab:cyan',
        }[matrix_material]
        label = {
            'Silica': 'Silica matrix',
            'PMMA':   'PMMA matrix',
        }[matrix_material]

    # x = xs.index(matrix)
    # ax = axs[diameters.index(particle_diameter)]
    # ax_disp = axs_disp[diameters.index(particle_diameter)]

        ax.errorbar(particle_diameter/(matrix_diameter*0.118), v/bulk_v, yerr=v_unc/bulk_v, marker='o',# capsize=4,
                    color=color,
                    linestyle='none', label=label if filegroup_i in [0, 5, 10, 20] else None)
    # ax_disp.errorbar(x, xwidth, marker='o', capsize=4,
    #             color=colors[x], linestyle='none')


# for ax in axs:
#     ax.set_ylim(bottom=0, top=1.52)
#     ax.set_yticks(np.arange(0, 1.5, 0.2))

# bulk_v = bulk_vs[4]
# axs[diameters.index(4)].errorbar(xs.index('PMMA125'), 7.959/bulk_v/6.5, marker='*', capsize=4,
#                 color='black')
# axs[diameters.index(4)].errorbar(xs.index('bulk'), 7.959/bulk_v, yerr=1.44/bulk_v, marker='*', capsize=4,
#                 color='black')

# stepsize.calc.go('faxtor2_0045_0000_0002_movavrem', yax, xax, logy=True, nbins=50)
# # yax.get_yaxis().set_ticks([])
# # xax.get_yaxis().set_ticks([])
# xax.set_xlabel(f'transverse velocity ({workflows.thesis.common.micrometer_per_second})')
# yax.set_xlabel(f'longitudinal velocity ({workflows.thesis.common.micrometer_per_second})')

ax.legend()
ax.set_ylabel(r'$\text{velocity} / \text{velocity in bulk}$')
ax.set_xlabel(r'$\text{colloid diameter} / \text{minimum pore size}$')
ax.set_ylim(top=0.9)
ax.set_xlim(left=0.25)

common.save_fig(fig, 'visualisation/figures_png/faxtor_velocities_master-0.pdf', hide_metadata=True)

# ax.axhline(0.85, color='black', linestyle='--', label='Wan 1995')
ax.annotate('Wan 1995', xy=(0.25, 0.85), xytext=(0.45, 0.85), fontsize=8, color='black', ha='center', va='center', arrowprops=dict(arrowstyle='->', color='black'))

h, l = ax.get_legend_handles_labels()
# ax.legend([h[1], h[2], h[0]], [l[1], l[2], l[0]])

common.save_fig(fig, 'visualisation/figures_png/faxtor_velocities_master.png', hide_metadata=True, dpi=200)
common.save_fig(fig, 'visualisation/figures_png/faxtor_velocities_master.pdf', hide_metadata=True)