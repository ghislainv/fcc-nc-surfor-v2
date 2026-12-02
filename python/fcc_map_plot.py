"""Map of forest cover change (TMF) for the article.

Main map of New Caledonia (UTM 58S) with the legend inside the frame,
latitude/longitude ticks in the margins, and three insets at 30 m
resolution on areas with deforestation.
"""

from pathlib import Path

import numpy as np
import rasterio
from rasterio import features
import geopandas as gpd
from pyproj import Transformer
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap, BoundaryNorm

# Project directory
proj_dir = Path.cwd().parent
fcc_dir = proj_dir / "outputs" / "7_fcc_map_2015_2025"
borders_file = proj_dir / "gisdata" / "ncl_borders" / "borders_NCL.gpkg"

# Zooms on areas with deforestation (20 x 20 km, UTM 58S), for each
# period, with the position of the inset on the main map (lower left
# corner, size) and the corner of the square where its label is placed
# ("ur", "ul", "lr", "ll" for upper/lower right/left), over the sea.
# Zones are the three 20 x 20 km windows with the highest forest loss
# over the period (1 km step).
INSETS = {"top_center": (495000, 7728000, 110000),
          "top_right": (715000, 7728000, 110000),
          "left": (352000, 7545000, 110000)}
ZOOMS = {
    "2015_2025": {
        # A: highest loss (east coast), B: second (south-east of A),
        # C: third (near La Tontouta, shifted 5 km west to center the
        # main hotspot).
        "A": {"box": (573000, 593000, 7622000, 7642000),
              "inset": INSETS["top_center"], "label": "ur"},
        "B": {"box": (613000, 633000, 7592000, 7612000),
              "inset": INSETS["top_right"], "label": "ur"},
        "C": {"box": (622000, 642000, 7550000, 7570000),
              "inset": INSETS["left"], "label": "ll"},
    },
    "2005_2015": {
        # A: highest loss (north-west), B: second (south).
        "A": {"box": (441000, 461000, 7723000, 7743000),
              "inset": INSETS["top_center"], "label": "ur"},
        "B": {"box": (647000, 667000, 7540000, 7560000),
              "inset": INSETS["top_right"], "label": "ll"},
    },
}

# Aggregation factor for the main map (30 m x 5 = 150 m)
FACTOR = 5

# Minimum proportion of 30 m pixels of loss (or gain) for a 150 m cell
# to be displayed as loss (or gain) on the main map
MIN_PROP = 0.25

# Classes: value -> (label, color). Value 10 = non-forest land, 0 = sea.
# Class 0 of the fcc map (stable non-forest) is recoded 10 on land.
CLASSES = {
    10: ("stable non-forest", (215, 215, 215)),
    1: ("stable forest", (34, 139, 34)),
    2: ("forest → deforested", (227, 26, 28)),
    3: ("non-forest → old regrowth", (30, 100, 200)),
    4: ("forest → old regrowth (via deforestation)", (100, 160, 230)),
    5: ("stable old regrowth", (150, 190, 140)),
    6: ("old regrowth → deforested", (255, 140, 0)),
    7: ("stable old afforestation", (155, 89, 182)),
    8: ("old afforestation → deforested", (255, 215, 0)),
    9: ("non-forest → old afforestation", (189, 195, 230)),
}


def aggregate(data, factor, min_prop):
    """Aggregate classes by block.

    A block is classified as loss (classes 2 and 6) or gain (classes 3
    and 4) if the proportion of pixels of loss (or gain) is >= min_prop
    (loss first), using the most frequent class within loss (or gain).
    Otherwise, the block takes the majority class.
    """
    nr = data.shape[0] // factor * factor
    nc = data.shape[1] // factor * factor
    blocks = data[:nr, :nc].reshape(nr // factor, factor, nc // factor, factor)
    counts = np.stack([(blocks == c).sum(axis=(1, 3)) for c in range(11)])
    out = counts.argmax(axis=0).astype(np.uint8)
    nmin = min_prop * factor * factor
    for cl in ([3, 4], [2, 6]):  # gain, then loss (loss has priority)
        sub = counts[cl]
        is_cl = sub.sum(axis=0) >= nmin
        out[is_cl] = np.array(cl)[sub.argmax(axis=0)][is_cl]
    return out


def add_latlon_ticks(ax, crs, step=1):
    """Ticks in degrees of longitude (bottom) and latitude (left)."""
    to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    # Longitude along the bottom edge
    xs = np.linspace(xmin, xmax, 1000)
    lons, _ = to_ll.transform(xs, np.full_like(xs, ymin))
    lon_t = np.arange(np.ceil(lons.min()), np.floor(lons.max()) + 1, step)
    ax.set_xticks(np.interp(lon_t, lons, xs))
    ax.set_xticklabels([f"{v:.0f}°E" for v in lon_t])
    # Latitude along the left edge
    ys = np.linspace(ymin, ymax, 1000)
    _, lats = to_ll.transform(np.full_like(ys, xmin), ys)
    lat_t = np.arange(np.ceil(lats.min()), np.floor(lats.max()) + 1, step)
    ax.set_yticks(np.interp(lat_t, lats, ys))
    ax.set_yticklabels([f"{abs(v):.0f}°S" for v in lat_t])
    ax.tick_params(direction="out", length=4, labelsize=FS_TICKS)
    ax.set_xlabel("")
    ax.set_ylabel("")


# Classes displayed in the legend (visible on the insets). Definitions
# and areas of all classes are given in a supplementary table.
LEGEND_CLASSES = [10, 1, 2, 3]

# Font sizes (the figure is reduced to the text width in the article)
FS_TICKS = 13
FS_LEGEND = 14
FS_ZOOM = 15


def class_areas(data, res, ofile):
    """Area of each class of the fcc map on land (ha), written to csv.

    Class 0 (stable non-forest) is restricted to land (value 10).
    """
    counts = np.bincount(data.ravel(), minlength=11)
    rows = [(0, CLASSES[10][0], counts[10])]
    rows += [(i, CLASSES[i][0], counts[i]) for i in range(1, 10)]
    pix_ha = res * res / 10000
    with open(ofile, "w", encoding="utf-8") as f:
        f.write("category,label,count,area_ha\n")
        for cat, lab, n in rows:
            f.write(f"{cat},{lab},{n},{n * pix_ha:.0f}\n")


def plot_fcc(period, ofile):
    """Plot the forest cover change map for one period."""
    ifile = fcc_dir / f"out_tmf_10yr_{period}" / "fcc_tmf_epsg32758.tif"

    # Read data and add non-forest land (value 10) using the borders
    with rasterio.open(ifile) as src:
        data = src.read(1)
        transform = src.transform
        crs = src.crs
        res = src.res[0]
    borders = gpd.read_file(borders_file).to_crs(crs)
    land = features.rasterize(
        borders.geometry, out_shape=data.shape, transform=transform,
        fill=0, default_value=1, dtype="uint8")
    data[(data == 0) & (land == 1)] = 10
    class_areas(data, res, ifile.parent / "fcc_map_areas_land.csv")

    # Colormap (index = class value, 0 = sea in white)
    colors = [(1, 1, 1)] + [tuple(v / 255 for v in CLASSES[i][1])
                            for i in range(1, 11)]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(-0.5, 11), cmap.N)

    # Main map (aggregated)
    agg = aggregate(data, FACTOR, MIN_PROP)
    left, top = transform.c, transform.f
    extent = (left, left + agg.shape[1] * FACTOR * res,
              top - agg.shape[0] * FACTOR * res, top)

    fig, ax = plt.subplots(figsize=(10, 8.5))
    ax.imshow(agg, cmap=cmap, norm=norm, extent=extent,
              interpolation="nearest")
    borders.boundary.plot(ax=ax, color="black", linewidth=0.5)
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    add_latlon_ticks(ax, crs)

    # Zooms
    for name, z in ZOOMS[period].items():
        xmin, xmax, ymin, ymax = z["box"]
        x0, y0, size = z["inset"]
        # Rectangle and label on the main map
        ax.add_patch(mpatches.Rectangle(
            (xmin, ymin), xmax - xmin, ymax - ymin,
            linewidth=1.2, edgecolor="black", facecolor="none"))
        # Label at the upper right ("ur") or lower left ("ll") corner,
        # outside the square, so that it is over the sea
        right, upper = z["label"][1] == "r", z["label"][0] == "u"
        xt = xmax + 2000 if right else xmin - 2000
        yt = ymax + 2000 if upper else ymin - 2000
        ha = "left" if right else "right"
        va = "bottom" if upper else "top"
        ax.text(xt, yt, name, ha=ha, va=va,
                fontsize=FS_ZOOM, fontweight="bold")
        # Inset at 30 m
        ax_in = ax.inset_axes([x0, y0, size, size], transform=ax.transData)
        col0, row0 = ~transform * (xmin, ymax)
        col1, row1 = ~transform * (xmax, ymin)
        sub = data[round(row0):round(row1), round(col0):round(col1)]
        ax_in.imshow(sub, cmap=cmap, norm=norm,
                     extent=(xmin, xmax, ymin, ymax), interpolation="nearest")
        borders.boundary.plot(ax=ax_in, color="black", linewidth=0.5)
        ax_in.set_xlim(xmin, xmax)
        ax_in.set_ylim(ymin, ymax)
        ax_in.set_xticks([])
        ax_in.set_yticks([])
        ax_in.set_xlabel("")
        ax_in.set_ylabel("")
        for s in ax_in.spines.values():
            s.set_linewidth(1.2)
        ax_in.text(0.03, 0.97, name, transform=ax_in.transAxes,
                   ha="left", va="top", fontsize=FS_ZOOM, fontweight="bold",
                   bbox={"facecolor": "white", "edgecolor": "none",
                         "pad": 1.5})

    # Legend inside the frame (lower left), main classes only
    handles = [mpatches.Patch(facecolor=colors[i], edgecolor="black",
                              linewidth=0.5, label=CLASSES[i][0])
               for i in LEGEND_CLASSES]
    ax.legend(handles=handles, loc="lower left", fontsize=FS_LEGEND,
              frameon=True)

    fig.savefig(ofile, dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    for period in ["2015_2025", "2005_2015"]:
        plot_fcc(period, fcc_dir / f"out_tmf_10yr_{period}"
                 / f"fcc_tmf_{period}_map.png")

# End
