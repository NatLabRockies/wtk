# -*- coding: utf-8 -*-
"""
Quick-look plots of the meta table built by create_meta_file.py:
mask categories (onshore / offshore-inside-boundary / outside) and elevation.
"""
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np

# 1. Load the meta table
meta_path = 'wtk_hawaii_h5_Meta_F.csv'
df = pd.read_csv(meta_path)

# Ensure 'mask' is interpreted as boolean
df['mask'] = df['mask'].astype(bool)

# 2. Create GeoDataFrame
gdf = gpd.GeoDataFrame(
    df, geometry=gpd.points_from_xy(df.longitude, df.latitude), crs="EPSG:4326"
)

# 3. Categorize for the Mask Plot
# Use .get() or check existence to avoid empty subset errors
gdf['plot_cat'] = 'Outside EEZ'
gdf.loc[gdf['mask'] & (gdf['offshore'] == 1),
        'plot_cat'] = 'Offshore (Inside EEZ)'
gdf.loc[gdf['mask'] & (gdf['offshore'] == 0), 'plot_cat'] = 'Onshore'

# 4. Setup Two-Panel Plot
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 8))
stride = 10  # Use 10 or 20 for a faster plot
plot_df = gdf.iloc[::stride]

# --- Panel 1: Masking Categories ---
colors = {'Outside EEZ': 'lightgrey',
          'Offshore (Inside EEZ)': 'tab:blue',
          'Onshore': 'tab:green'}

for cat, color in colors.items():
    subset = plot_df[plot_df['plot_cat'] == cat]
    if not subset.empty:
        # FORCE aspect='equal' to prevent the ValueError
        subset.plot(ax=ax1, color=color, label=cat, markersize=1,
                    alpha=0.7, aspect='equal')

ax1.set_title("Spatial Masking & EEZ Verification", fontsize=14)
ax1.legend(markerscale=10, loc='lower left')

# --- Panel 2: Elevation (HGT) ---
elev_plot = ax2.scatter(plot_df['longitude'], plot_df['latitude'],
                        c=plot_df['elevation'], cmap='terrain',
                        s=1, alpha=0.8)
plt.colorbar(elev_plot, ax=ax2, label='Elevation (m)')
ax2.set_aspect('equal')  # Match the aspect ratio
ax2.set_title("WRF Terrain Elevation (HGT)", fontsize=14)

# Formatting
for ax in [ax1, ax2]:
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.grid(True, linestyle='--', alpha=0.4)

plt.tight_layout()
plt.savefig('hawaii_meta_verification_elevation.png', dpi=300)
plt.show()
