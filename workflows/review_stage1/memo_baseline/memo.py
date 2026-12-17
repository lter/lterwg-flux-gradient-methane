import pandas as pd,numpy as np
M=pd.read_csv('/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/METHANE/OUTPUT/process_model_upland_CH4_uptake_values.csv').set_index('ecosystem_class')
def memo_class(eco,mat,map_,tundra):
    if tundra: return 'Tundra'
    if eco=='Forest':
        if mat<2: return 'Boreal evergreen forest'
        if mat>20: return 'Tropical evergreen forest' if map_>=1500 else 'Tropical deciduous forest'
        return 'Temperate deciduous forest'
    if eco=='Grassland': return 'Savanna' if mat>20 else 'Grassland/steppe'
    if eco=='Shrubland': return 'Open shrubland'
    return 'Tundra' if eco=='Tundra' else 'Grassland/steppe'
def memo(eco,mat,map_,tundra):
    c=memo_class(eco,mat,map_,tundra); return c,M.loc[c,'daily_mgC_m2_day'],M.loc[c,'daily_sd_mgC_m2_day']
