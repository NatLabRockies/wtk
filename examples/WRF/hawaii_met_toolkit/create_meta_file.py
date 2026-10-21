# -*- coding: utf-8 -*-
"""
Build the reV-style meta table (one row per WRF grid cell) required by
``wtk convert-to-h5 ... wtk_to_h5`` from the lat/lon/elevation file written
by ``wtk extract-lat-lons``.

The meta table carries, for every grid cell: latitude, longitude, elevation,
timezone, country, state, county, an ``offshore`` flag and a boolean ``mask``
of the cells that are actually written to the .h5 file (land + EEZ for the
Hawaii MET Toolkit).

Inputs (edit the configuration block):

- ``coords_nc``: output of
  ``wtk extract-lat-lons -wrf <any wrfout/met_em file> -out <coords_nc>``
- a county polygon file (e.g. US Census TIGER/Line ``tl_YYYY_us_county.zip``)
  used to label onshore cells with state/county
- an EEZ / study-area polygon (GML, shapefile, GeoPackage...) used to define
  the processing mask

Requires geopandas + shapely in addition to wtk.
"""
import numpy as np
import xarray as xr
import pandas as pd
import geopandas as gpd

# --- Configuration ---------------------------------------------------------
coords_nc = 'hawaii_d02_coords.nc'
meta_csv = 'wtk_hawaii_h5_Meta_F.csv'
counties_file = 'tl_2025_us_county.zip'   # US Census TIGER/Line counties
boundary_file = 'hawaii_boundary.gml'     # EEZ / study area polygon
state_name = 'Hawaii'
timezone = -10                            # UTC offset of the region
# ---------------------------------------------------------------------------

# --- 1. Load WRF coordinates ---
ds = xr.open_dataset(coords_nc)
# Flatten with Fortran order for reV compliance (must match flatten_order='F'
# used in wtk_to_h5)
lats = ds['XLAT'].values[0].flatten(order='F')
lons = ds['XLONG'].values[0].flatten(order='F')
elev = ds['HGT'].values[0].flatten(order='F')

df = pd.DataFrame({
    'latitude': lats,
    'longitude': lons,
    'elevation': elev,
    'timezone': timezone,
    'country': 'United States',
    'state': 'None',   # Placeholder
    'county': 'None',  # Placeholder
    'offshore': 1      # Default to offshore
})

# --- 2. Geospatial processing ---
gdf = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.longitude,
                                                       df.latitude),
                       crs="EPSG:4326")

counties = gpd.read_file(counties_file).to_crs("EPSG:4326")
boundary = gpd.read_file(boundary_file).to_crs("EPSG:4326")

# A. Onshore cells: inside a county polygon
joined = gpd.sjoin(gdf, counties[['NAME', 'geometry']], how='left',
                   predicate='within')
onshore_mask = joined['index_right'].notnull()

df.loc[onshore_mask, 'offshore'] = 0
df.loc[onshore_mask, 'state'] = state_name
df.loc[onshore_mask, 'county'] = joined.loc[onshore_mask, 'NAME']

# B. Processing mask: land + anything inside the boundary polygon
bnd_joined = gpd.sjoin(gdf, boundary, how='left', predicate='within')
df['mask'] = bnd_joined['index_right'].notnull() | onshore_mask

# --- 3. Types expected by wtk / rex ---
df['latitude'] = df['latitude'].astype(np.float32)
df['longitude'] = df['longitude'].astype(np.float32)
df['elevation'] = df['elevation'].astype(np.float32)
df['offshore'] = df['offshore'].astype(np.int32)
df['mask'] = df['mask'].astype(bool)
for col in ['country', 'state', 'county']:
    df[col] = df[col].fillna('None').astype(str)

# --- 4. Save ---
df.to_csv(meta_csv, index=False)

print("-" * 30)
print(f"Meta table saved: {meta_csv}")
print(f"Onshore points: {(df['offshore'] == 0).sum()}")
print(f"Offshore points: {(df['offshore'] == 1).sum()}")
print(f"Total masked points: {df['mask'].sum()}")
print(f"Counties found: {df.county.unique()}")
