import pytest
import pandas as pd
from pyiohat.parsers.ident.sage_0_14_7_parser import Sage_0_14_7_Parser


def test_engine_parsers_sage_init():
    input_file = pytest._test_path / "data" / "BSA1_sage.tsv"
    parser = Sage_0_14_7_Parser(
        input_file,
        params={
            "cpus": 2,
            "enzyme": "(?<=[KR])(?![P])",
            "terminal_cleavage_site_integrity": "any",
            "validation_score_field": {"Sage_0_14_7": "sage:hyperscore"},
            "bigger_scores_better": {"Sage_0_14_7": True},
            "modifications": [
                {
                    "aa": "M",
                    "type": "opt",
                    "position": "any",
                    "name": "Oxidation",
                },
                {
                    "aa": "C",
                    "type": "fix",
                    "position": "any",
                    "name": "Carbamidomethyl",
                },
                {
                    "aa": "*",
                    "type": "opt",
                    "position": "Prot-N-term",
                    "name": "Acetyl",
                },
            ],
        },
    )


def test_engine_parsers_sage_metadata():
    input_file = pytest._test_path / "data" / "BSA1_sage.tsv"
    parser = Sage_0_14_7_Parser(
        input_file,
        params={
            "cpus": 2,
            "enzyme": "(?<=[KR])(?![P])",
            "terminal_cleavage_site_integrity": "any",
            "validation_score_field": {"Sage_0_14_7": "sage:hyperscore"},
            "bigger_scores_better": {"Sage_0_14_7": True},
            "modifications": [
                {
                    "aa": "M",
                    "type": "opt",
                    "position": "any",
                    "name": "Oxidation",
                },
                {
                    "aa": "C",
                    "type": "fix",
                    "position": "any",
                    "name": "Carbamidomethyl",
                },
                {
                    "aa": "*",
                    "type": "opt",
                    "position": "Prot-N-term",
                    "name": "Acetyl",
                },
            ],
        },
    )
    assert parser.metadata


def test_engine_parsers_sage_check_parser_compatibility():
    input_file = pytest._test_path / "data" / "BSA1_sage.tsv"
    assert Sage_0_14_7_Parser.check_parser_compatibility(input_file) is True


def test_engine_parsers_sage_check_dataframe_integrity():
    input_file = pytest._test_path / "data" / "BSA1_sage.tsv"
    rt_lookup_path = pytest._test_path / "data" / "BSA1_ursgal_lookup.csv"
    db_path = pytest._test_path / "data" / "BSA.fasta"

    parser = Sage_0_14_7_Parser(
        input_file,
        params={
            "cpus": 2,
            "rt_pickle_name": rt_lookup_path,
            "database": db_path,
            "enzyme": "(?<=[KR])(?![P])",
            "terminal_cleavage_site_integrity": "any",
            "validation_score_field": {"Sage_0_14_7": "sage:hyperscore"},
            "bigger_scores_better": {"Sage_0_14_7": True},
            "modifications": [
                {
                    "aa": "M",
                    "type": "opt",
                    "position": "any",
                    "name": "Oxidation",
                },
                {
                    "aa": "C",
                    "type": "fix",
                    "position": "any",
                    "name": "Carbamidomethyl",
                },
                {
                    "aa": "*",
                    "type": "opt",
                    "position": "Prot-N-term",
                    "name": "Acetyl",
                },
            ],
            "15N": False,
        },
    )
    df = parser.unify()
    assert len(df) == 103
    assert pytest.approx(df["ucalc_mz"].mean()) == 500.2998
    assert pytest.approx(df["exp_mz"].mean()) == 500.35198

    assert df["modifications"].str.contains("Acetyl:0").sum() == 0
    assert df["modifications"].str.contains("Oxidation:").sum() == 0
    assert (
        df["modifications"].str.count("Carbamidomethyl:")
        == df["sequence"].str.count("C")
    ).all()
    assert df["modifications"].str.count(":").sum() == 79
    assert (df["raw_data_location"] == "path/for/glory.mzML").all()


def test_map_mod_translation_sage():
    input_file = pytest._test_path / "data" / "BSA1_sage.tsv"

    parser = Sage_0_14_7_Parser(
        input_file,
        params={
            "cpus": 2,
            "enzyme": "(?<=[KR])(?![P])",
            "terminal_cleavage_site_integrity": "any",
            "validation_score_field": {"Sage_0_14_7": "sage:hyperscore"},
            "bigger_scores_better": {"Sage_0_14_7": True},
            "modifications": [
                {
                    "aa": "M",
                    "type": "opt",
                    "position": "any",
                    "name": "Oxidation",
                },
                {
                    "aa": "C",
                    "type": "fix",
                    "position": "any",
                    "name": "Carbamidomethyl",
                },
                {
                    "aa": "*",
                    "type": "opt",
                    "position": "Prot-N-term",
                    "name": "Acetyl",
                },
            ],
            "15N": False,
        },
    )
    parser.df = pd.DataFrame(
        {"sequence": ["PEM[+15.9949]TIDEALNSGVHM[+15.9949]QRC[+57.0215]K"]}
    )
    parser.parse_sequence_modifications()
    assert parser.df["sequence"][0] == "PEMTIDEALNSGVHMQRCK"
    assert (
        parser.df["modifications"][0] == "Oxidation:3;Oxidation:15;Carbamidomethyl:18"
    )


# Tests for n-term and digits
def test_c_terminal_tmt():
    input_file = pytest._test_path / "data" / "test_position_sage.tsv"

    parser = Sage_0_14_7_Parser(
        input_file,
        params={
            "cpus": 2,
            "enzyme": "(?<=[KR])(?![P])",
            "terminal_cleavage_site_integrity": "any",
            "modifications": [
                {
                    "aa": "M",
                    "type": "opt",
                    "position": "any",
                    "name": "Oxidation",
                },
                {
                    "aa": "*",
                    "type": "opt",
                    "position": "Prot-N-term",
                    "name": "Acetyl",
                },
                {
                    "aa": "*",
                    "type": "opt",
                    "position": "N-term",
                    "name": "TMT6plex",
                },
                {
                    "aa": "C",
                    "type": "fix",
                    "position": "any",
                    "name": "Carbamidomethyl",
                },
                {
                    "aa": "K",
                    "type": "fix",
                    "position": "any",
                    "name": "TMT6plex",
                },
            ],
            "15N": False,
        },
    )
    parser.parse_sequence_modifications()
    converted = parser.df["modifications"].tolist()
    assert converted[0] == "TMT6plex:0;Carbamidomethyl:9;Carbamidomethyl:10;TMT6plex:12"
    assert converted[1] == "TMT6plex:0"


# def test_sage_open_search():
#     input_file = pytest._test_path / "data" / "BSA1_sage.tsv"
#     rt_lookup_path = pytest._test_path / "data" / "BSA1_ursgal_lookup.csv" #??
#     db_path = pytest._test_path / "data" / "BSA.fasta"

#     parser = Sage_0_14_7_Parser(
#         input_file,
#         params={
#             "cpus": 2,
#             "rt_pickle_name": rt_lookup_path,
#             "database": db_path,
#             "enzyme": "(?<=[KR])(?![P])",
#             "terminal_cleavage_site_integrity": "any",
#             "validation_score_field": {"Sage_0_14_7": "sage:hyperscore"},
#             "bigger_scores_better": {"Sage_0_14_7": True},
#             "modifications": [],
#             "15N": False,
#         },
#     )
#     df = parser.unify()
#     assert df["mass_delta"].mean() == pytest.approx(458.901, abs=1e-6)
