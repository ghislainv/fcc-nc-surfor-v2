"""Get fcc maps (2005--2015 and 2015--2025) with geefcc."""

from pathlib import Path
import time

import ee
import geefcc
import numpy as np
import pandas as pd

# Initialize GEE
ee.Initialize(
    project="deforisk",
    opt_url="https://earthengine-highvolume.googleapis.com")

# Working directory
wd = Path.cwd().parent / "outputs/7_fcc_map_2015_2025/"
min_years = 10


def summarize(res_df, year1, year2, aff=True):
    """Forest areas, gross loss and gain, and annual change rates.

    res_df: areas per fcc class (output of geefcc.stat_fcc_loss_gain).
    aff: if False, the afforestation classes (7, 8, 9) are not
    considered as forest.
    """
    if aff:
        cl_t1, cl_t2 = [1, 2, 4, 5, 6, 7, 8], [1, 3, 4, 5, 7, 9]
        cl_loss, cl_gain = [2, 4, 6, 8], [3, 4, 9]
    else:
        cl_t1, cl_t2 = [1, 2, 4, 5, 6], [1, 3, 4, 5]
        cl_loss, cl_gain = [2, 4, 6], [3, 4]
    forest_t1 = res_df.loc[cl_t1, "area_ha"].sum()
    forest_t2 = res_df.loc[cl_t2, "area_ha"].sum()
    gross_loss = - res_df.loc[cl_loss, "area_ha"].sum()
    gross_gain = res_df.loc[cl_gain, "area_ha"].sum()
    lossgain_df = pd.DataFrame({
        "label": ["forest_t1", "forest_t2", "gross loss", "gross gain",
                  "net change"],
        "area_ha": [forest_t1, forest_t2, gross_loss, gross_gain,
                    gross_gain + gross_loss],
    })
    ntime = year2 - year1
    lossgain_df["annual_change_ha"] = (
        lossgain_df["area_ha"] / ntime).round().astype(int)
    # Compound annual rate: (1 + ratio)^(1/t) - 1, with signed areas
    # (negative for loss). For net change, (1 + ratio) = forest_t2 / forest_t1.
    ratio = lossgain_df["area_ha"] / forest_t1
    lossgain_df["annual_change_perc"] = round(
        100 * (pow((1 + ratio), 1 / ntime) - 1), 2)
    lossgain_df.iloc[:2, 2:4] = np.nan
    return lossgain_df


def fcc_period(out_dir, year1, year2):
    """Download, plot and summarize the fcc map for one period."""
    out_dir.mkdir(parents=True, exist_ok=True)

    # Download data from GEE
    ofile = out_dir / "fcc_tmf.tif"
    start_time = end_time = time.time()
    if not ofile.is_file():
        start_time = time.time()
        geefcc.get_fcc_loss_gain(
            aoi=(163.5, -23, 168.15, -19.51),
            year1=year1,
            year2=year2,
            min_years=min_years,
            tile_size=1,
            crop_to_aoi=True,
            parallel=True,
            output_file=ofile,
        )
        end_time = time.time()
    elapsed_time = (end_time - start_time) / 60
    print('Execution time:', round(elapsed_time, 2), 'minutes')

    # Plot
    vfile = wd / "data" / "borders_NCL.gpkg"
    geefcc.plot_fcc_loss_gain(
        input_file=ofile,
        output_file=out_dir / f"fcc_tmf_{min_years}yr.png",
        title=f"Forest cover change {year1}–{year2}, TMF",
        dpi=200,
        borders=vfile,
        grid=out_dir / "grid.gpkg",
        xlim=(163, 169),
        ylim=(-23.25, -18.75),
    )

    # Stat
    res_df = geefcc.stat_fcc_loss_gain(
        input_file=ofile,
        epsg=32758,
        output_file=out_dir / f"fcc_map_areas_{min_years}yr.csv")

    # Summary
    summarize(res_df, year1, year2).to_csv(
        out_dir / f"fcc_map_rates_{min_years}yr.csv", index=False)

    # Summary removing afforestation
    summarize(res_df, year1, year2, aff=False).to_csv(
        out_dir / f"fcc_map_rates_{min_years}yr_noaff.csv", index=False)

    return res_df


# =======================
# 2015--2025
# =======================

res_2015_2025 = fcc_period(wd / f"out_tmf_{min_years}yr_2015_2025", 2015, 2025)

# =======================
# 2005--2015
# =======================

res_2005_2015 = fcc_period(wd / f"out_tmf_{min_years}yr_2005_2015", 2005, 2015)

# =======================
# Synthesis 2005--2025 (without afforestation)
# =======================

s1 = summarize(res_2005_2015, 2005, 2015, aff=False).set_index("label")
s2 = summarize(res_2015_2025, 2015, 2025, aff=False).set_index("label")

# Consistency check: forest in 2015 from the two maps.
# Both use TMF band Dec2014, but old regrowth and old afforestation
# are separated using the forest history before year1 (2005 or 2015).
print("Forest 2015 (2005--2015 map):", s1.loc["forest_t2", "area_ha"])
print("Forest 2015 (2015--2025 map):", s2.loc["forest_t1", "area_ha"])


def rates(period, forest_t1, forest_t2, loss, gain, ntime):
    """Annual change rates for a period."""
    net = forest_t2 - forest_t1
    return {
        "period": period,
        "forest_t1": forest_t1,
        "forest_t2": forest_t2,
        "gross_loss": loss,
        "gross_gain": gain,
        "net_change": net,
        "annual_loss_ha": round(loss / ntime),
        "annual_gain_ha": round(gain / ntime),
        "annual_net_change_ha": round(net / ntime),
        "annual_loss_perc": round(
            100 * (1 - pow(1 - loss / forest_t1, 1 / ntime)), 2),
        "annual_net_change_perc": round(
            100 * (pow(forest_t2 / forest_t1, 1 / ntime) - 1), 2),
    }


rates_df = pd.DataFrame([
    rates("2005-2015",
          s1.loc["forest_t1", "area_ha"], s1.loc["forest_t2", "area_ha"],
          -s1.loc["gross loss", "area_ha"], s1.loc["gross gain", "area_ha"],
          10),
    rates("2015-2025",
          s2.loc["forest_t1", "area_ha"], s2.loc["forest_t2", "area_ha"],
          -s2.loc["gross loss", "area_ha"], s2.loc["gross gain", "area_ha"],
          10),
    rates("2005-2025",
          s1.loc["forest_t1", "area_ha"], s2.loc["forest_t2", "area_ha"],
          -s1.loc["gross loss", "area_ha"] - s2.loc["gross loss", "area_ha"],
          s1.loc["gross gain", "area_ha"] + s2.loc["gross gain", "area_ha"],
          20),
])
rates_df.to_csv(wd / "fcc_map_rates_2005_2025_noaff.csv", index=False)
print(rates_df.T)

# End
