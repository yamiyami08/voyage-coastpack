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

## Further units (rivers, lakes, bays)

`river_units.json` lists units the first list left out: rivers that lead to ports, the large rivers, the shores of the
Great Lakes, ports away from the coast and bays and islands that only the detailed OpenStreetMap coastline shows. With
`{"more": true, "first": 200, "count": 7}` in `run.json` they are built like the fill files, as
`coast-patch200..206-z*.mbtiles`.

## Other packs

- `coast-mid` (zoom 7-10 and the layer over the edges of the coast pack): `tools/build_mid.py`. Modified Copernicus
  Sentinel data (2025)
- `blue-hd` (Blue Earth at zoom 7-8): `tools/build_bluehd.py`. GEBCO 2026 Grid; NASA Blue Marble
- `ports-vector` (streets, quays, buildings): `tools/build_ports.py`. © OpenStreetMap contributors (ODbL), from the
  Protomaps basemap
- `elev` (heights along the coast): `tools/build_elev.py`. Produced using Copernicus WorldDEM-90 © DLR e.V. 2010-2014
  and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights
  reserved. The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability
  for any use of the Copernicus WorldDEM-90. Far inland at zoom 0-9: Terrain Tiles (AWS Open Data)
- `marks` (buoys, beacons, lights with their characters, rocks, wrecks, anchorages, breakwaters, piers, names and numbers
  of berths; vector, zoom 5-14): `tools/build_marks.py`, workflow `marks.yml`. © OpenStreetMap contributors (ODbL).
  Drawn by volunteers and not kept up with notices to mariners: not for navigation
- `air-*` (aerial photographs of ports, zoom 14-17, 512-pixel WebP): `tools/build_air.py`, workflow `air.yml`. Only from
  countries that allow redistribution; address, licence and credit of each are in `data/air_sources.json`. Queensland is
  CC BY-NC 4.0 (not for commercial use)
- `raw-noaa`, `raw-gebco`, `raw-osm`: public source data, kept for later steps. `raw-osm` holds the sea marks and harbour
  structures (`osm-marine.osm.pbf`) and reefs, sandbanks and tidal flats (`osm-reef.osm.pbf`) taken out of the planet file

## Aerial photographs: who made them, and the terms

| Area | Licence | Credit to show |
|---|---|---|
| Australia: Queensland | CC BY-NC 4.0 | © State of Queensland 2026 (CC BY-NC 4.0) |
| Belgium: Flanders | Modellicentie gratis hergebruik Vlaanderen 1.0 | © Digitaal Vlaanderen - Orthofotomozaïek Vlaanderen (gratis hergebruik) |
| Canada: Quebec | CC BY 4.0 | © Gouvernement du Québec (CC BY 4.0) |
| Croatia | Otvorena dozvola (open licence, data.gov.hr) | Državna geodetska uprava, geoportal.dgu.hr (Otvorena dozvola) |
| Estonia | Estonian Land and Spatial Development Board open data licence | Orthophoto: Republic of Estonia Land and Spatial Development Board 2026 |
| France | Licence Ouverte / Etalab 2.0 | © IGN BD ORTHO (Licence Ouverte 2.0) |
| Germany: Lower Saxony | CC BY 4.0 | © GeoBasis-DE/LGLN 2026 (CC BY 4.0) |
| Germany: Mecklenburg-Vorpommern | CC BY 4.0 | © GeoBasis-DE/M-V 2026 (CC BY 4.0) |
| Japan | 国土地理院コンテンツ利用規約 (source to be named) | 国土地理院 地理院タイル（全国最新写真） https://maps.gsi.go.jp/development/ichiran.html |
| Netherlands | CC BY 4.0 | © Beeldmateriaal Nederland, PDOK (CC BY 4.0) |
| Portugal | CC BY 4.0 | © Direção-Geral do Território, Ortofotos 2018 (CC BY 4.0) |
| Slovenia | CC BY 4.0 | Geodetska uprava Republike Slovenije, DOF025 (CC BY 4.0) |
| Spain | CC BY 4.0 | PNOA cedido por © Instituto Geográfico Nacional, scne.es (CC BY 4.0) |
| United States | Public domain | USDA NAIP, USGS The National Map (public domain) |
| Uruguay | Licencia de Datos Abiertos - Uruguay | © IDEuy, Ortoimágenes 2017-2018 (Licencia de Datos Abiertos - Uruguay) |

Queensland is for non-commercial use only. The United States pack covers the conterminous states (NAIP). Places left out because the server could not be reached or a key is needed are marked `off` in `data/air_sources.json`.
