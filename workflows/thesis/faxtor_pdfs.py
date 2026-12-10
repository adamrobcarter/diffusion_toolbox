import matplotlib.pyplot as plt
import common
import stepsize.calc
import workflows.thesis.common
import stepsize.calc

fig, (yax, xax) = plt.subplots(1, 2, figsize=(4, 2.2), sharey=True)

stepsize.calc.go('faxtor2_0045_0000_0002_movavrem', yax, xax, logy=True, nbins=50)
# yax.get_yaxis().set_ticks([])
# xax.get_yaxis().set_ticks([])
xax.set_xlabel(f'transverse velocity ({workflows.thesis.common.micrometer_per_second})')
yax.set_xlabel(f'longitudinal velocity ({workflows.thesis.common.micrometer_per_second})')

from presentations.presentations import show_png_on_axis
show_png_on_axis(yax, 'workflows/thesis/figures/radiography-longitudinal-bulk.drawio.png',
                 data_coords=False, coords=(0.1, 0.87), size=0.4/3, framecolor='none')
show_png_on_axis(xax, 'workflows/thesis/figures/radiography-transverse-bulk.drawio.png',
                 data_coords=False, coords=(0.1, 0.87), size=0.4/3, framecolor='none')

common.save_fig(fig, 'workflows/thesis/figures/faxtor_pdfs.pdf', hide_metadata=True, dpi=300)
common.save_fig(fig, 'workflows/thesis/figures/faxtor_pdfs.png', hide_metadata=True, dpi=200)
