import common
import MSD.show_xyz

if __name__ == '__main__':
    for file in common.files_from_argv('MSD/data', 'msd_xyz_'):
        MSD.show_xyz.go(file, show_errorbars=False, show_fit=False,
                        show_long_fit=True,
                        show_short_fit=False,
                        dimensions_to_plot=[0])
        