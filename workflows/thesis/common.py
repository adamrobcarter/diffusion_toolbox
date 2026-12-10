
import matplotlib
import numpy as np

# matplotlib.rcParams['axes.prop_cycle'] = matplotlib.cycler(color=["#5BCEFA", "#F5A9B8"]) 
# discrete_colors = ["#00b3fa", "#ff869e", "#736B92", 'tab:red']
# matplotlib.rcParams['axes.prop_cycle'] = matplotlib.cycler(color=discrete_colors)

# https://duetosymmetry.com/code/latex-mpl-fig-tips/
matplotlib.rcParams['text.usetex'] = True
matplotlib.rcParams['text.latex.preamble'] = r'\usepackage{siunitx-v2}\usepackage{ebgaramond}\usepackage{upgreek}\DeclareSIPrefix\micro{\upmu}{-6}' # sisetup detect all
matplotlib.rcParams['font.family'] = 'serif'
# matplotlib.rcParams['font.serif'] = 'EB Garamond'
matplotlib.rcParams['font.size'] = 9 # some plots seem to want this 9 which is annoying faxtor_bulk looks fine with 8
# moving to 9 for D_of_L_exp
matplotlib.rcParams['axes.titlesize'] = 9
# ^ claude says default caption size is one size smaller than default but that seems too small

pt = 1/72 # 72pt = 1in
#textwidth = 345*pt # = 4.79in
textwidth = 433*pt # = 6.01in
figsize_small = np.array((3, 2.7))*1.0 # currently declared as 3in in the latex
figsize_halfpage = (textwidth*0.49, 2.5) # was 2.2 when textwidth was smaller

micrometer = r'\SI{}{\micro\meter}'
micrometer_per_second = r'\SI{}{\micro\meter/\second}'

def savefig(fig, filename, **kwargs):
    kwargs['bbox_inches'] = 'tight' # i moved this outside of the if
    kwargs['pad_inches'] = 0
    fig.tight_layout() # just added
    fig.savefig(filename, **kwargs)
    print('saved', filename)

    
COLOR_THEORY               = 'tab:blue'
COLOR_NOHYDRO              = 'black'
# COLOR_MONTECARLO           = 'tab:orange'
# ^^^ i think this should never be used
COLOR_MONTECARLO_162BLOBS  = 'tab:green'
COLOR_MONTECARLO_LUBCORR   = 'tab:red'
COLOR_SIMULATION           = 'tab:purple'
COLOR_EXPERIMENT           = 'tab:red'
COLOR_EXPERIMENT_DIFF      = 'indianred'
COLOR_EXPERIMENT_SEDI      = 'darkred'
COLOR_THEORY_SEDIMENTATION = 'tab:cyan'
MARKER_EXPERIMENT_DIFF = 'D'
MARKER_EXPERIMENT_SEDI = 's'
MARKER_SIMULATION = '*'