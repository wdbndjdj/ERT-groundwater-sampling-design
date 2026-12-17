# Cape Cod R3 depth-order check

**Run offline.** Obtain the unchanged `geometry.zip`, `ER_data_files.zip` and `R3_inversions.zip` from K. Singha (2019), HydroShare, DOI `10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1` (CC BY-NC 4.0). Put them in one directory. With Python 3.10 or later, run:

    python -IB check_r3_depth.py ZIP_DIRECTORY

Replace `ZIP_DIRECTORY` with that directory. The standalone script verifies all three SHA-256 hashes and prints six CSV rows. It uses only the standard library. Its read-only workbook parser is specific to these archives. No raw data are supplied or extracted to disk.

**Comparison.** Match the two background images by date and the first July 20 image by date and serial. Use electrode positions in `elecposi.txt` and signed transfer resistances from the workbooks. In each of two holes require a 1 m interval between current and potential contacts, with equal midpoint depth across holes. For each reading compute apparent resistivity R/G, where G is the signed unit-resistivity half-space response including surface images. Average repeats and reciprocals first, then the six hole pairs equally at each of eight depths (7.5 to 28.5 m in 3 m steps).

Interpret each positive array as resistivity, with x slowest and depth fastest (50 × 42 × 71 cells). Compare increasing depth with reversal of all 71 layers. At each depth average the eight touching cells per hole, then the four holes equally. No rescaling is fitted.

**Expected median across depths of |ln(image mean / apparent mean)|.** Each entry shows increasing / reversed order.

| Image | Eight depths | Excluding 7.5 m |
|---|---:|---:|
| 020627 | 0.0577 / 0.1586 | 0.0496 / 0.1340 |
| 020715 | 0.0479 / 0.1691 | 0.0420 / 0.1548 |
| 020720_1 | 0.0445 / 0.1432 | 0.0434 / 0.1396 |

Apparent resistivity is nonlocal; nearby cell averages are a proxy, not a forward solution. The images may derive from the same measurements. This comparison supports increasing depth under the stated layout, not independent validation, unique file decoding or confirmed survey provenance.
