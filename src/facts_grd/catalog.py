"""The 44 FACTS2 sources supplied by Ashley Bellas-Manley.

Budget term is the text before the first underscore in a case name; the
source_region key is the entire remaining suffix, including underscores.
The two GTN-G North Asia polygons share one source. Glacier region 20 has
no Rounce load and is deliberately absent.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class FingerprintCase:
    budget_term: str
    source_region: str
    load_stem: str

    @property
    def case_name(self):
        return self.budget_term + "_" + self.source_region

    @property
    def totals_filename(self):
        return "totals." + self.case_name

    @property
    def load_filename(self):
        return "surfaceload_mice_1mmGMSL_" + self.load_stem + "_xyt.npz"

    @property
    def fingerprint_filename(self):
        return "fprint_" + self.case_name + ".nc"


AIS_SOURCES = (
    "A-Ap",
    "Ap-B",
    "B-C",
    "C-Cp",
    "Cp-D",
    "D-Dp",
    "Dp-E",
    "E-Ep",
    "Ep-F",
    "F-G",
    "G-H",
    "H-Hp",
    "Hp-I",
    "I-Ipp",
    "Ipp-J",
    "J-Jpp",
    "Jpp-K",
    "K-A",
)
GRIS_SOURCES = ("NO", "NW", "NE", "CW", "CE", "SW", "SE")
GLACIER_SOURCES = (
    "01_alaska",
    "02_western_canada_usa",
    "03_arctic_canada_north",
    "04_arctic_canada_south",
    "05_greenland_periphery",
    "06_iceland",
    "07_svalbard_jan_mayen",
    "08_scandinavia",
    "09_russian_arctic",
    "10_north_asia",
    "11_central_europe",
    "12_caucasus_middle_east",
    "13_central_asia",
    "14_south_asia_west",
    "15_south_asia_east",
    "16_low_latitudes",
    "17_southern_andes",
    "18_new_zealand",
    "19_subantarctic_antarctic_islands",
)

CASES = tuple(
    [
        FingerprintCase("ais", key, f"Uniform_ais_basin_{i:02d}_{key}")
        for i, key in enumerate(AIS_SOURCES, 1)
    ]
    + [
        FingerprintCase("gris", key, f"Uniform_gris_basin_{i:02d}_{key}")
        for i, key in enumerate(GRIS_SOURCES, 1)
    ]
    + [
        FingerprintCase("glaciers", key, "UniformSmooth_Rounce_glaciers_" + key)
        for key in GLACIER_SOURCES
    ]
)
CASES_BY_NAME = {case.case_name: case for case in CASES}


def fingerprint_map():
    mapping = {budget: {} for budget in ("ais", "gris", "glaciers")}
    for case in CASES:
        mapping[case.budget_term][case.source_region] = {
            "fingerprint": "FPRINT/" + case.fingerprint_filename
        }
    return mapping
