import numpy as np
import matplotlib.pyplot as plt
import common
import rigiddynamics
import visualisation.Ds_overlapped

fig, ax = plt.subplots(figsize=(5, 4))

a = 2.01/2

if a == 2.01/2:
    phis = [0.045, 0.181]
Ds = [0.133, 0.128]
Ds = [0.142, 0.133] # Eleanor's values

files = ['eleanorsmall004', 'eleanorsmall016short']

# for file in files:
#     D, sigma, phi = visualisation.Ds_overlapped.get_D0(file)
#     phis.append(phi)
#     Ds.append(D)

ax.scatter(phis, Ds)

func = lambda phi, D0 : D0 * (1 - 0.85*phi)
popt, perr = common.curve_fit(func, phis, Ds)
D0 = popt[0]
phi_th = np.linspace(0, 0.25, num=100)

# propagate D0 to height
D_SE = common.stokes_einstein_D(a*2, eta=1e-3)
print(f'D_SE = {D_SE:.3f}')
print(f'D_SE(1.9) = {common.stokes_einstein_D(1.9):.3f}, D_SE(2.1) = {common.stokes_einstein_D(2.1):.3f}')
z_over_a_th = np.linspace(1.01, 10, num=100)
a_over_z_th = 1/z_over_a_th
wall_corr = rigiddynamics.theory.Dt_correction_para(a_over_z_th)
reduction = D0 / D_SE
print(f'reduction = {reduction:.3f}')
print('wall_corr max/min', wall_corr.max(), wall_corr.min())
a_over_z = np.interp(reduction, wall_corr, a_over_z_th)
z_over_a = 1/a_over_z
# dirty error propagation
z_over_a_unc = z_over_a * perr[0]/D0

label = f'fit: $D_0={common.format_val_and_unc(D0, perr[0], sigfigs=3)}$'
label += f'\n$z=({common.format_val_and_unc(z_over_a, z_over_a_unc, sigfigs=3)})a$'
ax.plot(phi_th, func(phi_th, *popt), label=label)

sigmas = [2.01, 2.12]
for sigma in sigmas:
    D_SE = common.stokes_einstein_D(sigma, eta=1e-3)
    ax.scatter([0], [D_SE], label=fr'Stokes-Einstein, $\sigma={sigma:.2f}$')

ax.legend()
ax.set_xlabel(r'$\phi$')
ax.set_ylabel(r'$D_\mathrm{MSD}$')
common.save_fig(fig, 'workflows/figures/eleanorsmall_heights.png')

D0_test = 0.14
a_over_z = np.interp(D0_test/D_SE, wall_corr, a_over_z_th)
print(f'z/a for D={D0_test}: z/a={1/a_over_z:.3f}')