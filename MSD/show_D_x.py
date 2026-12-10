import matplotlib.pyplot as plt
import common
import numpy as np
import scipy.optimize

def moving_average(x, w):
    return np.convolve(x, np.ones(w), 'valid') / w

def go(file, ax, index_exp=np.index_exp[:], color=None, markersize=3):
    data = common.load(f'MSD/data/msd_xyz_{file}.npz')
    msd = data['msd'][0, :]
    msd_unc = data['msd_unc'][0, :]

    t = data['t']
    n = (msd.size-1) / t
    msd_unc = msd_unc / np.sqrt(n)
    # ^^ this is based on thinking about how many independent measurements there are

    # ax.errorbar(t[1:], msd[1:], msd_unc[1:], linestyle='none', marker='none', color='lightskyblue')
    # ax.plot(t[1:], msd[1:]/(4*t[1:]), marker='.', markersize=3, linestyle='none', label=r'$1/4 \cdot \langle r^2 \rangle/t$')
    D = np.gradient(msd, t)/4
    D_unc = D * msd_unc/msd
    ax.plot(t[index_exp], D[index_exp], marker='.', markersize=markersize, linestyle=r'none',
            label=r'$1/4 \cdot \mathrm{d}\langle r^2 \rangle/\mathrm{d}t$',
            color=color)
    # ax.fill_between(t[1:END], D[1:END]-D_unc[1:END], D[1:END]+D_unc[1:END], alpha=0.2)

    D_smooth = moving_average(D, 100)
    # ax.plot(t[100+50:END-49], D_smooth[100:END], marker='.', markersize=3, linestyle=r'none')
    

    fitting_points = common.exponential_indices(t)

    func = lambda t, D: 4*D*t
    popt, pcov = scipy.optimize.curve_fit(func, t[fitting_points], msd[fitting_points])
    t_th = np.logspace(np.log10(t[1]), np.log10(t[-1]))
    # ax.plot(t_th, func(t_th, *popt), color='black', linewidth=1, label='fit')
    # ax.hlines(popt[0], t[1], t[-1], color='black')

    ax.semilogx()
    # ax.semilogy()
    # ax.set_ylim(0.0004, 0.03)
    # ax.set_ylim(msd[1:].min()*0.6, msd.max()/0.8)
    # ax.set_xlim(t[1]*0.8, t[-1]/0.8)

    # ax.set_ylim(0.01, 0.04)
    # ax.set_ylim(np.quantile(D, 0.02), np.quantile(D, 0.98))

    ax.set_ylabel(r'$D_\mathrm{self}$ (\si{\micro\meter\squared / \second})')
    ax.set_xlabel('$t$ (s)')
    ax.set_ylim(0, np.quantile(D[index_exp], 0.98)*1.5)
    # ax.legend()

        
if __name__ == '__main__':
    for file in common.files_from_argv('MSD/data', 'msd_xyz_'):
        fig, ax = plt.subplots(1, 1, figsize=(3.5, 3))

        go(file, ax, index_exp=np.index_exp[:-200])

        # common.save_fig(fig, f'/home/acarter/presentations/cmd31/figures/D_from_msd_{file}.pdf', hide_metadata=True)
        common.save_fig(fig, f'MSD/figures_png/Dx_from_msd_{file}.png')