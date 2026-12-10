import matplotlib.image
import matplotlib.offsetbox
import numpy as np
from PIL import Image

def show_png_on_axis(ax, file, coords: tuple[float, float], size: float, framecolor='black', data_coords=True):
    """
    param framecolor: set to 'none' to disable frame
    """
    # Use PIL to load image and preserve alpha channel
    pil_image = Image.open(file).convert("RGBA")
    image = np.array(pil_image)

    imagebox = matplotlib.offsetbox.OffsetImage(image, zoom=size)
    ab = matplotlib.offsetbox.AnnotationBbox(
        imagebox,
        coords,
        xycoords="data" if data_coords else "axes fraction",
        bboxprops=dict(
            edgecolor=framecolor,
            facecolor='none',   # <-- transparent background behind the image
            linewidth=0 if framecolor == 'none' else 1,
        ),
        pad=0,
        frameon=framecolor != 'none',
    )

    ax.add_artist(ab)