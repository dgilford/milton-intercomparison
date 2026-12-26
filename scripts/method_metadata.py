"""The methods: their ids in the data files, display names, colors and order (most to least tied to the observed storm)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Final


SLP_BASED_METHOD: Final = "SLP-based analog"
# The four track catalogs: supplement only (Fig. S12), never a method input or beside the SLP-based analog.
CLIMAMETER_CATALOG_VARIANTS: Final = ["IBTrACS", "CHAZ", "MIT-Open", "SEAS5-20C"]
# Track-based analog (Bourdin et al. 2025, "B25"): equal-weight Gaussian mixture of the two
# statistical track generators, CHAZ and MIT-Open. IBTrACS and SEAS5-20C appear only in a standalone supplement figure.
TRACK_BASED_METHOD: Final = "Track-based analog"
TRACK_BASED_COMPONENTS: Final = ["CHAZ", "MIT-Open"]
CSI_TCS_METHOD: Final = "CSI: TCs"
IRIS_METHOD: Final = "IRIS"
WRF_METHOD: Final = "WRF"

# The k = 5 pooled methods, ordered from most to least conditioned
# (hybrid pseudo-global warming–storyline | hybrid probabilistic–storyline | analogs).
PRIMARY_METHODS: Final = [WRF_METHOD, CSI_TCS_METHOD, IRIS_METHOD, TRACK_BASED_METHOD, SLP_BASED_METHOD]
# Conditioning taxonomy, inspired by Thompson, Ermis & Athanase (2026, their Fig. 2) and interpreted for this study:
# group name (as printed in Fig. 2, Fig. S2 and Table 1) → member methods, in PRIMARY_METHODS order.
METHOD_GROUPS: Final = {
    "Hybrid pseudo-global warming–storyline": [WRF_METHOD],
    "Hybrid probabilistic–storyline": [CSI_TCS_METHOD, IRIS_METHOD],
    "Analogs": [TRACK_BASED_METHOD, SLP_BASED_METHOD],
}


@dataclass(frozen=True)
class MethodStyle:
    label: str
    color: str
    marker: str = "o"


METHOD_STYLES: Final[dict[str, MethodStyle]] = {
    SLP_BASED_METHOD: MethodStyle("SLP-based analog", "darkred", "s"),
    TRACK_BASED_METHOD: MethodStyle("Track-based analog", "indianred", "D"),
    "IBTrACS": MethodStyle("IBTrACS", "#A64B4B"),
    "CHAZ": MethodStyle("CHAZ", "#C27676"),
    "MIT-Open": MethodStyle("MIT-Open", "#D59A9A"),
    "SEAS5-20C": MethodStyle("SEAS5-20C", "#7A2A2A"),
    CSI_TCS_METHOD: MethodStyle("CSI: TCs", "#074F92"),
    IRIS_METHOD: MethodStyle("IRIS", "slategrey"),
    WRF_METHOD: MethodStyle("WRF", "blueviolet"),
}


def method_style(method: str) -> MethodStyle:
    return METHOD_STYLES.get(method, MethodStyle(method, "0.35"))


def method_label(method: str) -> str:
    return method_style(method).label


def method_color(method: str) -> str:
    return method_style(method).color


def method_marker(method: str) -> str:
    return method_style(method).marker


def per_c(value: float | None, delta_gmt: float | None) -> float | None:
    if value is None or delta_gmt in (None, 0):
        return None
    return float(value) / float(delta_gmt)
