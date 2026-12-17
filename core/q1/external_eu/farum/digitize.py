"""Optional verification of published marker centroids, not needed for offline rebuilds.

Usage: python digitize.py /path/to/LEVY2022.pdf --out CHECK.csv
Input DOI 10.1029/2022WR032218; the referenced author-accessible PDF is NOT bundled.
Requires PyMuPDF, Pillow, NumPy, SciPy. No raster or journal page is written.
"""
import argparse
import csv
import io
from hashlib import sha256
from pathlib import Path

import numpy as np
import pymupdf
from PIL import Image
from scipy import ndimage as ndi


def points(pdf, page, shape, box, area, groups):
    """Get centroids in the original image's integer-centred pixel coordinates."""
    ids = [x[0] for x in pdf[page-1].get_images() if x[2:4] == shape]
    if len(ids) != 1:
        raise ValueError("Expected the published full-resolution raster.")
    raster = pdf.extract_image(ids[0])["image"]
    print(f"PDF page {page} full image {shape}, SHA256 {sha256(raster).hexdigest()}")
    x0, y0, x1, y1 = box
    im = Image.open(io.BytesIO(raster)).convert("RGB")
    rgb = np.asarray(im)[y0:y1, x0:x1]
    red, green, blue = (rgb[:, :, j] for j in range(3))
    black_lim, red_lim = (70, 80) if page == 3 else (75, 90)
    masks = {"E": rgb.max(axis=-1) < black_lim,
             "F1": (red >= (170 if page == 3 else 171)) & (green < red_lim) & (blue < red_lim),
             "F2": (red > 90) & (green > 155) & (blue < 75)}
    for part, rows in groups.items():
        binary = masks[part]
        # Remove roads, linework and labels, using a fixed square opening.
        labels, k = ndi.label(ndi.binary_opening(binary, structure=np.ones((7, 7))))
        areas = ndi.sum_labels(binary.astype(int), labels, list(range(1, k + 1)))
        centers = []
        for j, size in enumerate(areas, 1):
            if area[0] <= size <= area[1]:
                y, x = ndi.center_of_mass(binary, labels, j)
                centers.append((x + x0, y + y0))
        if len(centers) != sum(rows):
            raise ValueError(f"Unexpected marker count for {part}: {len(centers)}")
        # Rows are visually distinct in each panel; label from west to east within row.
        centers.sort(key=lambda p: p[1])
        by_row, i = [], 0
        for count in rows:
            by_row.append(sorted(centers[i:i+count]))
            i += count
        if part == "E":
            by_row.reverse()  # E1-E4 in DS, E5 in middle, E6-E9 in TZ.
        for idx, (x, y) in enumerate((p for row in by_row for p in row), start=1):
            yield part, idx, f"{x:.8f}", f"{y:.8f}"


def digitize(path, out):
    print("PDF SHA256", sha256(path.read_bytes()).hexdigest())
    with pymupdf.open(path) as pdf, out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("figure group index px py".split())
        for row in points(pdf, 3, (1774, 1566), (918, 1110, 1270, 1453), (180, 320),
                          {"E": [4, 1, 4], "F1": [4, 3]}):
            w.writerow(["1d", *row])
        for row in points(pdf, 12, (1776, 2444), (1270, 1090, 1690, 1503), (120, 450),
                          {"E": [4, 1, 4], "F1": [4, 3], "F2": [5, 4, 5]}):
            w.writerow(["5", *row])
    print("Marker table:", out.resolve())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paper", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    digitize(args.paper, args.out)

