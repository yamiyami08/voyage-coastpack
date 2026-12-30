# voyage-coastpack

Builds a world coastal raster tile pack (MBTiles, zoom 11-14, about 10 m) in 43 parts with GitHub Actions.

- `run.json` says which parts to build; push a change to it (or run the workflow by hand). Parts already in the
  releases are skipped, so a run that stops half way can simply be started again.
- Results: releases `coast-z14`, `coast-z13`, `coast-z12` (three detail levels of the same parts).
- Parts 20-23 were built earlier and are not in these releases (`skip` in `run.json`).
- `units.json` lists the zoom-11 tiles to build (coastline, ports, canals), derived from Natural Earth and the
  NGA World Port Index (both public domain).

## Imagery

Copernicus Sentinel-2 Level-3 quarterly cloudless mosaics, read from the Source Cooperative mirror
`tge-labs/sentinel-2-quarterly-cloudless-mosaics`. The tiles are **modified Copernicus Sentinel data (2025 Q3)**:
re-projected, contrast-stretched and compressed to JPEG.

For route planning overview only. Not for navigation.

## Patch (units redone)

`patch_units.json` lists units that the first build left empty or partly black because the ground near a UTM
zone line is published under the neighbouring zone's name. With `"patch": true` in `run.json` the workflow
builds them as `coast-patch000..002-z*.mbtiles` into the same releases. Put those files in the same folder as
the parts; the program lays them over the parts.

## Fill (cloud holes)

`fill_units.json` lists units with more than 2 % black pixels or no tile at all: the Q3 mosaic has no data
under persistent cloud. With `{"fill": true, "first": 100, "count": 6}` in `run.json` the workflow redoes
them, filling only the pixels Q3 lacks from 2025 Q1, then Q4, then Q2, as `coast-patch100..105-z*.mbtiles`.
The filled pixels may differ in colour (another season).
