import isf.show_Fs_overlayed
import common
import matplotlib.pyplot as plt

path = 'presentations/defence/figures'

fig, ax = plt.subplots(figsize=(2.5, 2.5))
isf.show_Fs_overlayed.go('eleanorlong001_dense', show_fit=True, target_ks=(0.05, 0.1, 0.2, 0.5), ax=ax)

common.save_fig(fig, f'{path}/fkt_decay.pdf', hide_metadata=True)
common.save_fig(fig, f'{path}/fkt_decay.png')