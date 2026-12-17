# ECOSTRESS request for the 73 upland tower sites

Purpose: test whether weak-source-sites have more wet, cool, high-ET patches inside their footprints than weak-sink-sites.

Contents
- tower_buffers_1100m.geojson — 1.1 km radius circles around each tower (73 sites, property SITE_ID)
- appeears_request_ecostress.json — AppEEARS area request: ECO_L2T_LSTE.002 (LST, LST_err, QC, cloud, water), ECO_L3T_JET.002 (ETdaily, PT-JPL-SM inst/canopy/soil, cloud, water), ECO_L4T_ESI.002 (ESI, PET); 15 Jul 2018 – 31 Oct 2026; GeoTIFF, native 70 m projection

Option A (web): AppEEARS (https://appeears.earthdatacloud.nasa.gov) → Extract → Area → upload appeears_request_ecostress.json (or the GeoJSON and choose the same layers). When the request finishes, download the bundle into this folder under ./appeears_output/.

Option B (API): in your Earthdata profile, generate a user token and save it as a single line in ./.earthdata_token in this folder (do not paste it in chat). Claude can then submit, monitor and download the request itself.
