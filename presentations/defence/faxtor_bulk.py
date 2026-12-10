import matplotlib.pyplot as plt
import scipy
import common
import stepsize.calc
import numpy as np
import workflows.thesis.common
import stepsize.calc
import matplotlib.gridspec

path = 'presentations/defence/figures'

files = [
    '0013_0000_0002',
    # '0022_0002_0006',
    '0023_0000_0002',
    '0029_0000_0001',
    # '0029_0000_0002',
    # '0029_0000_0003',
    # '0029_0000_0004',
    # '0031_0000_0001',
    # '0033_0000_0006',
    # '0045_0000_0001',
    # '0045_0000_0002',
    # '0045_0000_0003',
    # '0045_0000_0004',
]

# fig, (yax, xax, ax) = plt.subplots(1, 3, figsize=(workflows.thesis.common.textwidth, 2.2),
#                                    gridspec_kw={'width_ratios': [1, 1, 1.7]})

fig = plt.figure(figsize=(workflows.thesis.common.textwidth, 2))
# Outer grid: left group | right plot
outer_gs = matplotlib.gridspec.GridSpec(1, 2, width_ratios=[2, 1.7], figure=fig, wspace=0.3)
# Inner grid: split left cell into two touching panels
inner_gs = matplotlib.gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer_gs[0], wspace=0)
yax = fig.add_subplot(inner_gs[0])
xax = fig.add_subplot(inner_gs[1])
ax  = fig.add_subplot(outer_gs[1])

for file in files:
    filename = f'faxtor2_{file}_movavrem'
    # recalculate
    # stepsize.calc.go(filename)

    data = common.load(f'visualisation/data/velocities_{filename}.npz')
    v = data['y_step']

    ax.errorbar(data['particle_diameter'], v, yerr=data['y_step_std'], label='experiment' if file==files[0] else None, marker='o', capsize=4,
                color='tab:blue', linestyle='none')

diametertheory = np.linspace(*ax.get_xlim())
viscosity = 1e-3
deltadensity = 2648-1000
deltadensity = 2000-1000
vtheory = 2 * deltadensity * (diametertheory/2*1e-6)**2 * scipy.constants.g / (9 * viscosity)  * 1e6
ax.plot(diametertheory, vtheory, linestyle="dotted", color="tab:blue", label="theory")


ax.legend()
ax.set_xlabel(f'particle diameter ({workflows.thesis.common.micrometer})')
ax.set_ylabel(f'longitudinal velocity ({workflows.thesis.common.micrometer_per_second})')


stepsize.calc.go('faxtor2_0023_0000_0002_movavrem', yax, xax, quantile_x=0.0004, logy=True)
yax.get_yaxis().set_ticks([])
xax.get_yaxis().set_ticks([])
xax.set_xlabel(f'transverse velocity\n({workflows.thesis.common.micrometer_per_second})')
yax.set_xlabel(f'longitudinal velocity\n({workflows.thesis.common.micrometer_per_second})')
yax.set_xlim(0, 55)
yax.set_xticks([0, 25, 50])

from presentations.presentations import show_png_on_axis
show_png_on_axis(yax, 'workflows/thesis/figures/radiography-longitudinal.drawio.png',
                 data_coords=False, coords=(0.18, 0.87), size=0.4/3, framecolor='none')
show_png_on_axis(xax, 'workflows/thesis/figures/radiography-transverse.drawio.png',
                 data_coords=False, coords=(0.18, 0.87), size=0.4/3, framecolor='none')

common.save_fig(fig, f'{path}/faxtor_bulk.png', hide_metadata=True, dpi=200)
common.save_fig(fig, f'{path}/faxtor_bulk.pdf', hide_metadata=True, dpi=300)

import matplotlib
print(matplotlib.get_cachedir())
