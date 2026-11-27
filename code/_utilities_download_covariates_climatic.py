"""Download Nordic climate data from the Copernicus Climate Data Store.

The request selects precipitation and temperature variables for the Nordic
region for 2008–2023. The output directory is supplied by the caller.

Input: CDS API credentials configured for ``cdsapi``.
Output: the requested directory.
"""

import argparse
import cdsapi
from pathlib import Path

# This script downloads climatic covariates from the Copernicus Climate Data Store (CDS)
# for the Nordic region, specifically for the years 2008 to 2023.
dataset = "insitu-gridded-observations-nordic"
request = {
    "variable": [
        "precipitation",
        "mean_temperature",
        "maximum_temperature",
        "minimum_temperature"
    ],
    "product_type": ["consolidated"],
    "spatial_interpolation_method": ["type_1"],
    "year": [
        "2008", "2009", "2010",
        "2011", "2012", "2013",
        "2014", "2015", "2016",
        "2017", "2018", "2019",
        "2020", "2021", 
        "2022", "2023"
    ],
    "month": [
        "05", "06", "07",
        "08"
    ],
    "day": [
        "01", "02", "03",
        "04", "05", "06",
        "07", "08", "09",
        "10", "11", "12",
        "13", "14", "15",
        "16", "17", "18",
        "19", "20", "21",
        "22", "23", "24",
        "25", "26", "27",
        "28", "29", "30",
        "31"
    ],
    "version": ["25_03"]
}


parser = argparse.ArgumentParser(description="Download Nordic climate data.")
parser.add_argument(
    "--output-dir",
    required=True,
    type=Path,
    help="Directory where the downloaded climate archive will be saved.",
)
output_directory = parser.parse_args().output_dir
output_directory.mkdir(parents=True, exist_ok=True)
output_filename = "may_to_aug_2008-2023.zip"
full_path = output_directory / output_filename

client = cdsapi.Client()
client.retrieve(dataset, request, str(full_path))
