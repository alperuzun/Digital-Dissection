import os

# R Plumber API location
R_URL = os.environ.get("R_URL", "http://r-api:8000")

# Shared job directory
WEBTOOL_JOB_DIR = os.environ["WEBTOOL_JOB_DIR"]
