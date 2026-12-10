import MSD.show_xyz

params = dict(
    dimensions_to_plot=[0],
    show_short_fit = True,
    show_long_fit=True
)

MSD.show_xyz.go('faxtor2_0013_0000_0002_movavrem', long_start=50, long_end=130, **params)
MSD.show_xyz.go('faxtor2_0053_0000_0006_movavrem_rolling5', long_start=50, long_end=130, **params)