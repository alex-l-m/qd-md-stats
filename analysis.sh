uv run thin_xyz.py Cd68Se55_binning.xyz Cd68Se55_binning_10fs.xyz 10
uv run thin_xyz.py Cd68Se55_no_binning.xyz Cd68Se55_no_binning_10fs.xyz 10
uv run extract_cdse_angles.py Cd68Se55_binning_10fs.xyz Cd68Se55_binning_10fs_angles.csv
uv run extract_cdse_angles.py Cd68Se55_no_binning_10fs.xyz Cd68Se55_no_binning_10fs_angles.csv
Rscript angle_histograms.R
