import van_hove.show_g_mult
import matplotlib.pyplot as plt
import workflows.thesis.common
import common
import van_hove.calc_g

files = ('eleanorlong010', 'eleanorlong034')
colors = [plt.cm.copper(0.8), plt.cm.copper(0.3)]

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_small)

for i, file in enumerate(files):
    # recaculate
    outputfilename = f'van_hove/data/g_{file}'
    num_r_bins = 60 # computation time (probably) linear in this
    max_r = 15 # computation time independent of this - real max r is this over root 2
    # van_hove.calc_g.go(file, num_r_bins, max_r, outputfilename)

    # color = plt.cm.copper(i/(len(files))-0.5)
    van_hove.show_g_mult.go(file, ax, color=colors[i], linestyle='-')

ax.set_xlim(0, 10)

ax.legend()
ax.axhline(1.0, color='gray', linestyle=':')
common.save_fig(fig, f'workflows/thesis/figures/g_of_r.pdf', hide_metadata=True)


import isf.show_S_of_k

files  = list(reversed(files))
colors = list(reversed(colors))

fig, ax = plt.subplots(figsize=workflows.thesis.common.figsize_small)

for i, file in enumerate(files):
    print('len(files)', len(files))
    color = colors[i]
    print(i, i/(len(files)-0.5), 'color', color)
    isf.show_S_of_k.go(file, ax, source='F_first', theory_color='gray', data_color=color, show_fit=True)

# ax.set_xlim(0, 10)
handles, labels = ax.get_legend_handles_labels()

remove_index = 0  # index of element to remove
handles.pop(remove_index)
labels.pop(remove_index)
# remove_index = 1  # index of element to remove
handles.pop(remove_index)
labels.pop(remove_index)

ax.legend(handles, labels)

ax.axhline(1.0, color='gray', linestyle=':')
common.save_fig(fig, f'workflows/thesis/figures/S_of_k.pdf', hide_metadata=True)