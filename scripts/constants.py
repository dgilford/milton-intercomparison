"""Unit conversions and constants shared by the scripts."""
from __future__ import annotations

import datetime as dt

KTS_TO_MS = 0.514444
MPH_TO_MS = 0.44704
KMH_TO_MS = 1.0 / 3.6

# Times (UTC) at which the methods are compared (docs/CONVENTIONS.md): the 6-hourly best-track lifetime maximum
# intensity (150 kt) and the last 6-hourly time before landfall (105 kt). The SLP-based analog samples landfall as
# the 10 Oct daily mean instead.
LMI_TIME_UTC = dt.datetime(2024, 10, 7, 18)
LANDFALL_TIME_UTC = dt.datetime(2024, 10, 10, 0)

# Warming (°C, 2024 relative to pre-industrial) at which damage and percentage changes are reported
ASSUMED_GMT_WARMING_C = 1.3

# Half-width, in standard deviations, of the 95 % interval of a Normal: every per-method interval is y_m ± Z95 s_m.
# The synthesis intervals use Student's t quantiles instead (scripts/meta_analysis_gmt_scaled.py).
Z95 = 1.96
