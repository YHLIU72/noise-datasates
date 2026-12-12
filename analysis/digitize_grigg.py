"""Re-read the full-recirculation foot series from Grigg et al., Fig. 5(b)."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.optimize import least_squares


FIGURE_SHA256 = "0597f69d109c301a73cb10f1c0e258a63b5a396e210ca77cf9f087b7acd66253"
# Locating windows in a 550 x 277 full-figure thumbnail, expressed as (x, y).
MARKERS = [(339, 200), (371, 146), (402, 130), (434, 84),
           (466, 59), (498, 37), (529, 23)]
TICK_ROWS = [8, 35, 62, 89, 116, 143, 170, 197, 224]
FIELDS = ("rpm", "LpA_dB_digitized", "readout_allowance_dB", "pixel_x", "pixel_y",
          "figure", "vent", "recirculation", "mic", "source_doi", "data_type")


def read_points(png):
    if hashlib.sha256(png.read_bytes()).hexdigest() != FIGURE_SHA256:
        raise ValueError("Use the original publication PNG, applsci-11-09811-g005.png")
    with Image.open(png) as im:
        rgb = np.asarray(im.convert("RGB"), dtype=int)
    height, width = rgb.shape[:2]
    red, green, blue = rgb.transpose(2, 0, 1)
    cyan = (green-red > 90) & (blue-red > 90) & (abs(green-blue) < 45)
    grid_rows = []
    for thumb_y in TICK_ROWS:
        row = round(thumb_y*height/277)
        lo, hi = row-9, row+11
        # Grid lines on the right panel, clear of data and legend.
        weight = 255.0 - np.median(red[lo:hi, 2620:2690], axis=1)
        weight[weight < 10] = 0
        grid_rows.append(np.average(np.arange(lo, hi), weights=weight))
    slope, intercept = np.polyfit(grid_rows, np.arange(70, 29, -5), 1)
    for rpm, (thumb_x, thumb_y) in zip(range(1000, 4001, 500), MARKERS):
        x, y = round(thumb_x*width/550), round(thumb_y*height/277)
        ys, xs = np.where(cyan[y-42:y+43, x-32:x+33])
        xs, ys = xs+x-32, ys+y-42
        xc, yc = (xs.min()+xs.max())/2, ys.max()-15.5
        # Fit the ring with a robust loss to reduce the influence of its connecting line.
        ring = abs(np.hypot(xs-xc, ys-yc)-14.8) < 3
        def residual(q):
            return np.hypot(xs[ring]-q[0], ys[ring]-q[1])-q[2]
        px, py, _ = least_squares(residual, (xc, yc, 14.8), loss="soft_l1").x
        yield (rpm, round(slope*py+intercept, 1), 0.3, round(px, 1), round(py, 1),
               "5b", "foot", "full", "rear 1 m array", "10.3390/app11219811",
               "digitized_measurement")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("publication_png", type=Path)
    cli.add_argument("output_csv", type=Path)
    args = cli.parse_args()
    rows = list(read_points(args.publication_png))
    with args.output_csv.open("x", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(FIELDS)
        writer.writerows(rows)
