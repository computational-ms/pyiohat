"""Engine parser."""

import itertools

import pandas as pd
import regex as re
from loguru import logger

from pyiohat.parsers.ident_base_parser import IdentBaseParser
from pprint import pprint
from itertools import combinations
from chemical_composition import chemical_composition_kb


class Sage_0_14_7_Parser(IdentBaseParser):
    """File parser for Sage"""

    def __init__(self, *args, **kwargs):
        """Initialize parser.

        Reads in data file and provides mappings.
        """
        super().__init__(*args, **kwargs)
        self.style = "sage_style_1"
        # 15N handling missing for now
        if self.params.get("label", "") == "15N":
            raise NotImplementedError

        self.df = pd.read_csv(self.input_file, delimiter="\t")
        self.df.dropna(axis=1, how="all", inplace=True)
        # pprint(f"direct file read from msf out")
        # pprint(self.df)
        self.mapping_dict = {
            "rank": "rank",
            "proteins": "protein_id",
            "expmass": "exp_mass",
            "calcmass": "sage:calcmass",
            "missed_cleavages": "missed_cleavages",
            "charge": "charge",
            "filename": "raw_data_location",
            "scannr": "spectrum_id",
            "precursor_ppm": "accuracy_ppm",
            "hyperscore": "sage:hyperscore",
            "delta_next": "sage:delta_next",
            "delta_best": "sage:delta_best",
            "posterior_error": "sage:posterior_error",
            "matched_peaks": "sage:matched_peaks",
            "peptide": "sequence",
            "label": "is_decoy",
            "num_proteins": "sage:num_proteins",
            "peptide_len": "sage:peptide_len",
            "semi_enzymatic": "sage:semi_enzymatic",
            "isotope_error": "sage:isotope_error",
            "fragment_ppm": "sage:fragment_ppm",
            "rt": "retention_time_seconds",
            "aligned_rt": "sage:aligned_rt",
            "predicted_rt": "sage:predicted_rt",
            "delta_rt_model": "sage:delta_rt_model",
            "ion_mobility": "sage:ion_mobility",
            "predicted_mobility": "sage:predicted_mobility",
            "delta_mobility": "sage:delta_mobility",
            "longest_b": "sage:longest_b",
            "longest_y": "sage:longest_y",
            "longest_y_pct": "sage:longest_y_pct",
            "matched_intensity_pct": "sage:matched_intensity_pct",
            "scored_candidates": "sage:scored_candidates",
            "poisson": "sage:poisson",
            "sage_discriminant_score": "sage:sage_discriminant_score",
            "spectrum_q": "sage:spectrum_q",
            "peptide_q": "sage:peptide_q",
            "protein_q": "sage:protein_q",
            "ms2_intensity": "sage:ms2_intensity",
        }
        # pprint(f"mapping dict")
        # pprint(self.mapping_dict)
        self.df.rename(columns=self.mapping_dict, inplace=True)
        # pprint(f"renamed df")
        # pprint(self.df)
        self.df.columns = self.df.columns.str.lstrip(" ")

        if not "modifications" in self.df.columns:
            self.df["modifications"] = ""
        self.reference_dict.update({k: None for k in self.mapping_dict.values()})
        self.metadata = {
            "File Origin": "Sage",
            "Version": ["v0.14.7"],
            "bigger_scores_better": True,
            "validation_score_field": "sage:hyperscore",
            "Parser": "pyiohat/parsers/ident/sage_parser.py",
        }

    @classmethod
    def check_parser_compatibility(cls, file):
        """Assert compatibility between file and parser.

        Args:
            file (str): path to input file

        Returns:
            bool: True if parser and file are compatible

        """
        is_tsv = file.as_posix().endswith(".tsv")
        with open(file.as_posix()) as f:
            try:
                head = "".join([next(f) for _ in range(1)])
            except StopIteration:
                head = ""
        head = set(head.rstrip("\n").split("\t"))
        ref_columns = {
            "rank",
            "proteins",
            "expmass",
            "calcmass",
            "missed_cleavages",
            "charge",
            "filename",
            "scannr",
            "precursor_ppm",
            "hyperscore",
            "delta_next",
            "delta_best",
            "peptide",
            "label",
            "num_proteins",
            "peptide_len",
            "semi_enzymatic",
            "isotope_error",
            "fragment_ppm",
            "rt",
            "aligned_rt",
            "predicted_rt",
            "delta_rt_model",
            "ion_mobility",
            "predicted_mobility",
            "delta_mobility",
            "matched_peaks",
            "longest_b",
            "longest_y",
            "longest_y_pct",
            "matched_intensity_pct",
            "scored_candidates",
            "poisson",
            "posterior_error",
            "sage_discriminant_score",
            "spectrum_q",
            "peptide_q",
            "protein_q",
            "ms2_intensity",
        }
        columns_match = len(ref_columns.difference(head)) == 0
        return is_tsv and columns_match

    def parse_sequence_modifications(self):
        """
        Parse sequence column to extract mass difference and modifications.
        """
        seq_col = "sequence"
        mods_config = self.params.get("modifications", [])
        mod_pattern = re.compile(r"\[([+-]?\d+(?:\.\d+)?)\]")
        # Initialize modifications and mass difference column if it does not exist
        if seq_col not in self.df.columns:
            raise KeyError(
                f"Column '{seq_col}' not found in DataFrame. Available columns: {list(self.df.columns)}"
            )

        seq_col_index = self.df.columns.get_loc(seq_col)

        if "modifications" not in self.df.columns:
            self.df["modifications"] = None

        def allowed(name, residue, position, seq_len):
            """Checking base and name at position"""
            for m in mods_config:
                if m["name"] != name:
                    continue
                if m["aa"] not in ("*", residue):
                    continue
                pos = m.get("position", "any")
                if pos == "any":
                    return True
                if pos in ("Prot-N-term", "N-term") and position == 0:
                    return True
                if pos in ("Prot-C-term", "C-term") and position == seq_len + 1:
                    return True
            return False

        # Initialize lists for new data
        modifications_list = []
        cleaned_sequences = []

        for idx in range(len(self.df)):
            seq = self.df.iloc[idx, seq_col_index]
            seq = str(seq)

            # Extract all modifications like [+57.0216] // ProForma format
            full_clean = mod_pattern.sub("", seq).strip("-")
            modifications = []

            for match in mod_pattern.finditer(seq):
                mass = float(match.group(1))

                prefix_clean = mod_pattern.sub("", seq[: match.start()]).strip("-")

                position = len(prefix_clean)
                # N-terminal mod [mass]-PEPTIDE
                if match.start() == 0:
                    position = 0
                # C-terminal mod PEPTIDE-[mass]
                elif (
                    match.end() == len(seq)
                    and seq[match.start() - 1 : match.start()] == "-"
                ):
                    position = len(prefix_clean) + 1

                residue = (
                    None
                    if position in (0, len(full_clean) + 1)
                    else full_clean[position - 1]
                )
                # Look up unimod modifications by mass
                # Try to resolve  as a unimod ID to get canonical name(s)
                try:
                    matched_names = self.mod_mapper.mass_to_names(mass, decimals=4)

                    # matched_names = self.mod_mapper.id_to_name(unimod_id_str)
                except Exception as e:
                    logger.info(f"DEBUG: Exception during mod lookup for '{mass}': {e}")
                    matched_names = []
                candidates = [
                    n
                    for n in matched_names
                    # Split necessary if format is Oxidation (M), else remove
                    if allowed(n.split(" (")[0], residue, position, len(full_clean))
                ]
                if not candidates:
                    raise KeyError(
                        f"Modification {mass:+} at position {position} residue {residue}"
                        f"match no configured modifications. Modifications returned were {matched_names}."
                    )

                if len(candidates) == 1:
                    label = candidates[0]
                else:
                    label = f"{mass:+.4f}"
                    logger.info(
                        f"Unable to map modification '{mass}' at position {position}: "
                        f"(cadidates: {candidates}); using '{label}'."
                    )

                modifications.append(f"{label}:{position}")

            if modifications:
                modifications_list.append(";".join(modifications))
            else:
                modifications_list.append(None)

            # Remove all modification brackets from sequence
            cleaned_sequences.append(full_clean)

        # Update modifications and sequence columns
        self.df["modifications"] = modifications_list
        self.df[seq_col] = cleaned_sequences

    def unify(self):
        """
        Primary method to read and unify engine output.

        Returns:
            self.df (pd.DataFrame): unified dataframe
        """
        self.df["search_engine"] = "sage"
        self.df["retention_time_seconds"] *= 60.0
        self.df["spectrum_id"] = (
            self.df["spectrum_id"]
            .astype(str)
            .str.extract(r"(\d+)\s*$", expand=False)
            .astype(int)
        )
        self.df["exp_mz"] = self._calc_mz(
            mass=self.df["exp_mass"],
            charge=self.df["charge"],
        )
        self.parse_sequence_modifications()

        self.process_unify_style()
        return self.df
