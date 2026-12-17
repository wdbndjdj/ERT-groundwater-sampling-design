# Field locations and hydrogeological setting

## Figure caption

**Fig. 1** Hydrogeological settings in *a* the northeastern USA and *b* Denmark. *Circles* mark approximate study areas. The panels use different scales and show WGS 84 latitude and longitude. Base layers from Natural Earth at 1:10 million. Site descriptions follow Singha and Gorelick (2005), Thompson et al. (2025) and Lévy et al. (2022a).

## Setting for the main text

At Cape Cod, Massachusetts, glacial outwash consists chiefly of stratified sand and gravel (Singha and Gorelick 2005). Near Princess Anne, Maryland, a thin gravel layer lies within the fine sandy aquifer (Thompson et al. 2025). At Hvedemarken in Farum, Denmark, the monitored interval spans sandy till overlying glaciofluvial sand (Lévy et al. 2022a).

## Alternative text

Two regional maps locate the sites. Cape Cod lies on the Atlantic coast of Massachusetts, northeast of the Princess Anne field near Chesapeake Bay in Maryland. Farum lies on Zealand in eastern Denmark. The field materials are stratified outwash at Cape Cod, fine sand with a gravel layer near Princess Anne, and sandy till over meltwater sand at Farum.

## Sources and uncertainty

The circles identify general areas to one decimal degree. A separate study-area figure can describe the geometry in local metres. No absolute well positions, surveyed bearings or aquifer extents are implied by these circles.

- Cape Cod, 41.7° N, 70.5° W. The [HydroShare record](https://doi.org/10.4211/hs.d2481d34e4414494a24a0be0f14bd3a1) gives a WGS 84 coverage box at 41.6312–41.6839° N and 70.5948–70.4928° W. Its midpoint was rounded to 0.1°. The F626 experiment and stratified outwash are described by [Singha and Gorelick (2005)](https://doi.org/10.1029/2004WR003460), paragraphs 7–8. The archive is CC BY-NC 4.0. Only the general locality is shown. No measurements or published graphic have been reproduced.
- Princess Anne, 38.2° N, 75.7° W. The [Ag Data Commons record](https://doi.org/10.15482/USDA.ADC/28849928.v1), CC0, identifies the University of Maryland Eastern Shore Research and Teaching Farm. The field grid interpreted as UTM 18N on WGS 84 gives the same general area. The source datum remains unconfirmed. See [Thompson et al. (2025)](https://doi.org/10.1016/j.jhydrol.2024.132313) and the [USDA research summary](https://ars.usda.gov/research/publications/publication?seqNo115=416145) for the fine sand and gravel layer.
- Farum, 55.8° N, 12.4° E. The [DTU report](https://orbit.dtu.dk/en/publications/677f6ba1-4c0f-45e6-a847-a939e0dce7e1) locates the pilot study at Hvedemarken, Farum. The [TX2 archive](https://doi.org/10.5281/zenodo.7014792), Lévy et al. (2022b), CC BY 4.0, gives grid values around 711332 m E and 6191135 m N. Interpreting them provisionally as ETRS89 / UTM 32N gives the Farum area. Datum and zone remain assumptions. [Lévy et al. (2022a)](https://doi.org/10.1029/2022WR032218), Sect. 2.1 and Fig. 1, describe the sandy till and meltwater sand between 10 and 20 m below the surface.
- The [9 June 2026 author instructions](https://media.springer.com/full/springer-instructions-for-authors-assets/pdf/10040_HJ%20Instructions%20for%20Authors_09June_2026.pdf), pp. 9–11, describe the two map roles. [UN M49](https://unstats.un.org/unsd/methodology/m49/) provides the country names and code USA. [UN general maps](https://www.un.org/geospatial/en/mapsgeo/generalmaps) provide a reference for country borders. This figure uses a separate [Natural Earth public-domain base](https://www.naturalearthdata.com/about/terms-of-use/) and reproduces no UN map. Its internal land boundaries exclude offshore segments. Each panel uses an equirectangular projection with the midpoint latitude as the standard parallel.

## Reproduce

Using Python 3.13 with the versions in requirements.txt, run python draw.py followed by python check.py in the extracted directory. Rendering uses only the bundled coasts.json.gz. The optional python prepare.py downloads four pinned public-domain Natural Earth ZIP files and regenerates the clipped geometry. Its SHA-256 checks stop processing if upstream files change. Script and source hashes are listed in SHA256SUMS.txt. PDF output is vector at 166 × 110 mm. PNG output is 600 dpi. The generated figure contains no basemap tiles, institutional logos, field photos or raw geophysical observations.
