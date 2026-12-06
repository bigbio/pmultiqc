from __future__ import annotations

import os
from datetime import datetime
from pathlib import Path
from typing import Any

from lxml import etree as ET
import pandas as pd

from pmultiqc.modules.common.file_utils import file_prefix
from pmultiqc.modules.common.logging import get_logger
from pmultiqc.modules.common.ms.base import BaseParser


SEARCH_ENGINE_SCORE_NAMES: frozenset[str] = frozenset(
    {
        "SEQUEST:xcorr",
        "Mascot:score",
        "PEAKS:peptideScore",
        "xi:score",
        "Andromeda:score",
        "Proteome Discoverer Delta Score",
        "MS-GF:SpecEValue",
    }
)


def _local_tag(tag: str) -> str:
    """Return XML local tag name without namespace prefix."""
    idx = tag.rfind("}")
    return tag[idx + 1 :] if idx != -1 else tag


def _parse_float(value: str | None) -> float | None:
    """Parse an optional XML numeric attribute as float."""
    if value is None:
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _parse_int(value: str | None) -> int | None:
    """Parse an optional XML integer attribute as int."""
    if value is None:
        return None
    try:
        return int(value)
    except ValueError:
        return None


def _clear_element(elem: ET._Element) -> None:
    """Clear element contents and drop consumed preceding siblings to bound memory."""
    elem.clear()
    parent = elem.getparent()
    if parent is not None:
        while elem.getprevious() is not None:
            del parent[0]


def _parse_peptide_modifications(
    peptide_elem: ET._Element,
) -> tuple[str | None, list[dict[str, Any]] | None]:
    """Extract sequence and pyteomics-compatible modification dicts from a <Peptide>."""
    seq: str | None = None
    mods: list[dict[str, Any]] = []

    for child in peptide_elem:
        ctag = _local_tag(child.tag)
        if ctag == "PeptideSequence":
            seq = child.text
        elif ctag == "Modification":
            mod_dict: dict[str, Any] = {}
            loc = child.attrib.get("location")
            if loc is not None:
                parsed_loc = _parse_int(loc)
                mod_dict["location"] = parsed_loc if parsed_loc is not None else loc
            for param in child:
                ptag = _local_tag(param.tag)
                if ptag not in ("cvParam", "userParam"):
                    continue
                name = param.attrib.get("name")
                if not name:
                    continue
                if name == "cross-link receiver":
                    mod_dict["cross-link receiver"] = param.attrib.get("value", "")
                elif "value" not in param.attrib or param.attrib.get("value") == "":
                    if "name" not in mod_dict:
                        mod_dict["name"] = name
                else:
                    mod_dict[name] = param.attrib["value"]
            mods.append(mod_dict)

    return seq, mods if mods else None


def _extract_enzyme_name(enzyme_elem: ET._Element) -> str | None:
    """Extract the first enzyme CV/userParam name from an <Enzyme> element."""
    for child in enzyme_elem:
        if _local_tag(child.tag) == "EnzymeName":
            for param in child:
                if _local_tag(param.tag) in ("cvParam", "userParam"):
                    name = param.attrib.get("name")
                    if name:
                        return name
    return None


def extract_first_enzyme(file_path: str | Path) -> str | None:
    """Stream-scan an mzIdentML file until the first <Enzyme> element is found."""
    context = ET.iterparse(
        str(file_path),
        events=("end",),
        resolve_entities=False,
        no_network=True,
        load_dtd=False,
    )
    for _, elem in context:
        tag = _local_tag(elem.tag)
        if tag == "Enzyme":
            name = _extract_enzyme_name(elem)
            _clear_element(elem)
            if name:
                return name
        elif tag == "DataCollection":
            break
        elif tag in ("DBSequence", "Peptide", "PeptideEvidence", "SpectraData"):
            _clear_element(elem)
    return None


class MzidReader(BaseParser):
    def __init__(
        self,
        file_paths: list[str | Path],
    ) -> None:
        super().__init__(file_paths)

        # Outputs populated by parse()
        self.filtered_mzid_df: pd.DataFrame = pd.DataFrame()
        self.enzymes: list[str] = []

        self.log = get_logger("pmultiqc.modules.common.ms.mzid")

    def parse(self, **_kwargs) -> None:
        """Parse MzIdentML files in a single streaming pass and populate filtered_mzid_df."""
        rows, has_score, has_location, has_rt, has_modification = self._extract_mzid_data()
        if not rows:
            self.filtered_mzid_df = pd.DataFrame()
            return

        self.filtered_mzid_df = self._build_dataframe(
            rows=rows,
            has_score=has_score,
            has_location=has_location,
            has_rt=has_rt,
            has_modification=has_modification,
        )

    def _extract_mzid_data(
        self,
    ) -> tuple[list[dict[str, Any]], bool, bool, bool, bool]:
        """Stream-parse MzIdentML files without random byte-offset seeking."""
        rows: list[dict[str, Any]] = []
        self.enzymes = []
        has_score = False
        has_location = False
        has_rt = False
        has_modification = False

        for file_path in self.file_paths:
            self._log_parsing_start(file_path)
            file_prefix_name = file_prefix(file_path)

            db_seqs: dict[str, str | None] = {}
            peptides: dict[str, tuple[str | None, list[dict[str, Any]] | None, str | None]] = {}
            peptide_evidences: dict[str, tuple[str | None, str | None, bool]] = {}
            spectra_data: dict[str, tuple[str | None, str]] = {}
            file_enzyme: str | None = None
            sir_count = 0

            context = ET.iterparse(
                str(file_path),
                events=("end",),
                resolve_entities=False,
                no_network=True,
                load_dtd=False,
            )

            for _, elem in context:
                tag = _local_tag(elem.tag)

                if tag == "DBSequence":
                    seq_id = elem.attrib.get("id")
                    if seq_id is not None:
                        db_seqs[seq_id] = elem.attrib.get("accession")
                    _clear_element(elem)

                elif tag == "Peptide":
                    pep_id = elem.attrib.get("id")
                    if pep_id is not None:
                        seq, mods = _parse_peptide_modifications(elem)
                        mods_str = self.process_modification(mods) if mods is not None else None
                        peptides[pep_id] = (seq, mods, mods_str)
                    _clear_element(elem)

                elif tag == "PeptideEvidence":
                    pe_id = elem.attrib.get("id")
                    if pe_id is not None:
                        attrs = elem.attrib
                        peptide_evidences[pe_id] = (
                            attrs.get("dBSequence_ref"),
                            attrs.get("peptide_ref"),
                            attrs.get("isDecoy", "false").lower() == "true",
                        )
                    _clear_element(elem)

                elif tag == "Enzyme":
                    if file_enzyme is None:
                        file_enzyme = _extract_enzyme_name(elem)
                    _clear_element(elem)

                elif tag == "SpectraData":
                    sd_id = elem.attrib.get("id")
                    if sd_id is not None:
                        raw_loc = elem.attrib.get("location")
                        if raw_loc is not None:
                            parsed_loc = self.parse_location(raw_loc)
                            spectra_data[sd_id] = (parsed_loc, file_prefix(parsed_loc))
                        else:
                            spectra_data[sd_id] = (None, file_prefix_name)
                    _clear_element(elem)

                elif tag == "SpectrumIdentificationResult":
                    if sir_count == 0:
                        self._log_parsing_complete(file_path)
                        self._log_aggregation_start(file_prefix_name)
                    sir_count += 1

                    sir_rows, r_score, r_loc, r_rt, r_mod = self._process_sir_element(
                        sir_elem=elem,
                        file_prefix_name=file_prefix_name,
                        db_seqs=db_seqs,
                        peptides=peptides,
                        peptide_evidences=peptide_evidences,
                        spectra_data=spectra_data,
                    )
                    if sir_rows:
                        rows.extend(sir_rows)
                        has_score = has_score or r_score
                        has_location = has_location or r_loc
                        has_rt = has_rt or r_rt
                        has_modification = has_modification or r_mod
                    _clear_element(elem)

            if sir_count == 0:
                raise ValueError(f"Please check your MzIdentML: {file_path}")

            self.enzymes.append(file_enzyme or "Trypsin")
            self._log_aggregation_complete(file_prefix_name)

        return rows, has_score, has_location, has_rt, has_modification

    def _process_sir_element(
        self,
        sir_elem: ET._Element,
        file_prefix_name: str,
        db_seqs: dict[str, str | None],
        peptides: dict[str, tuple[str | None, list[dict[str, Any]] | None, str | None]],
        peptide_evidences: dict[str, tuple[str | None, str | None, bool]],
        spectra_data: dict[str, tuple[str | None, str]],
    ) -> tuple[list[dict[str, Any]], bool, bool, bool, bool]:
        """Extract filtered rank-1 PSM rows from a <SpectrumIdentificationResult> element."""
        spec_id = sir_elem.attrib.get("spectrumID")
        sd_ref = sir_elem.attrib.get("spectraData_ref")
        sd_loc, fname = spectra_data.get(sd_ref, (None, file_prefix_name))

        sir_rt: float | None = None
        sii_elems: list[ET._Element] = []
        for child in sir_elem:
            ctag = _local_tag(child.tag)
            if ctag == "SpectrumIdentificationItem":
                sii_elems.append(child)
            elif ctag in ("cvParam", "userParam") and child.attrib.get("name") == "retention time":
                sir_rt = _parse_float(child.attrib.get("value"))

        sir_rows: list[dict[str, Any]] = []
        has_score = False
        has_location = False
        has_rt = False
        has_modification = False

        for sii in sii_elems:
            attrs = sii.attrib
            if _parse_int(attrs.get("rank")) != 1:
                continue
            if attrs.get("passThreshold", "false").lower() != "true":
                continue

            peptide_passes = True
            score: float | None = None
            sii_rt = sir_rt
            pe_refs: list[str] = []

            for child in sii:
                ctag = _local_tag(child.tag)
                if ctag == "PeptideEvidenceRef":
                    pe_ref = child.attrib.get("peptideEvidence_ref")
                    if pe_ref is not None:
                        pe_refs.append(pe_ref)
                elif ctag in ("cvParam", "userParam"):
                    name = child.attrib.get("name")
                    if name == "peptide passes threshold":
                        peptide_passes = child.attrib.get("value", "true") == "true"
                    elif name in SEARCH_ENGINE_SCORE_NAMES:
                        parsed_score = _parse_float(child.attrib.get("value"))
                        if parsed_score is not None:
                            score = parsed_score
                    elif name == "retention time":
                        parsed_rt = _parse_float(child.attrib.get("value"))
                        if parsed_rt is not None:
                            sii_rt = parsed_rt

            if not peptide_passes or not pe_refs:
                continue

            sii_pep_ref = attrs.get("peptide_ref")
            charge = _parse_int(attrs.get("chargeState"))
            exp_mz = _parse_float(attrs.get("experimentalMassToCharge"))
            calc_mz = _parse_float(attrs.get("calculatedMassToCharge"))

            for pe_ref in pe_refs:
                db_ref, pe_pep_ref, is_decoy = peptide_evidences.get(pe_ref, (None, None, False))
                accession = db_seqs.get(db_ref) if db_ref is not None else None
                pep_ref = sii_pep_ref if sii_pep_ref is not None else pe_pep_ref
                seq, mods, mods_str = peptides.get(pep_ref, (None, None, None))

                row: dict[str, Any] = {
                    "spectrumID": spec_id,
                    "PeptideSequence": seq,
                    "chargeState": charge,
                    "accession": accession,
                    "Modification": mods,
                    "Modifications": mods_str,
                    "experimentalMassToCharge": exp_mz,
                    "calculatedMassToCharge": calc_mz,
                    "isDecoy": is_decoy,
                    "mzid_file_name": file_prefix_name,
                    "filename": fname,
                }
                if score is not None:
                    row["search_engine_score"] = score
                    has_score = True
                if sd_loc is not None:
                    row["location"] = sd_loc
                    has_location = True
                if sii_rt is not None:
                    row["retention_time"] = sii_rt
                    has_rt = True
                if mods is not None:
                    has_modification = True

                sir_rows.append(row)

        return sir_rows, has_score, has_location, has_rt, has_modification

    def _build_dataframe(
        self,
        rows: list[dict[str, Any]],
        has_score: bool,
        has_location: bool,
        has_rt: bool,
        has_modification: bool,
    ) -> pd.DataFrame:
        """Validate required fields, filter contaminants, and compute accession groups."""
        required_present = {
            "spectrumID": any(r["spectrumID"] is not None for r in rows),
            "PeptideSequence": any(r["PeptideSequence"] is not None for r in rows),
            "chargeState": any(r["chargeState"] is not None for r in rows),
            "accession": any(r["accession"] is not None for r in rows),
            "experimentalMassToCharge": any(
                r["experimentalMassToCharge"] is not None for r in rows
            ),
            "calculatedMassToCharge": any(
                r["calculatedMassToCharge"] is not None for r in rows
            ),
        }
        missing_cols = [col for col, present in required_present.items() if not present]
        if missing_cols:
            self.log.warning(f"MzIdentML file is missing required fields: {missing_cols}")
            return pd.DataFrame()

        if not has_score:
            self.log.warning(
                "Please check the 'search_engine_score' field in the mzIdentML file."
            )

        filtered_rows: list[dict[str, Any]] = []
        acc_groups: dict[tuple[Any, Any], dict[str, None]] = {}
        for row in rows:
            acc = row["accession"]
            if str(acc).lower().startswith("cont"):
                continue
            key = (row["spectrumID"], row["PeptideSequence"])
            group = acc_groups.setdefault(key, {})
            group[acc] = None
            filtered_rows.append(row)

        if not filtered_rows:
            return pd.DataFrame()

        group_str = {key: ";".join(str(a) for a in accs) for key, accs in acc_groups.items()}
        for row in filtered_rows:
            row["accession_group"] = group_str[(row["spectrumID"], row["PeptideSequence"])]
            if not has_location:
                row.pop("location", None)
            if not has_rt:
                row.pop("retention_time", None)
            if not has_score:
                row.pop("search_engine_score", None)
            if not has_modification:
                row["Modification"] = None
                row["Modifications"] = None

        return pd.DataFrame(filtered_rows)

    def _log_parsing_start(self, file_path):
        """Log the start of parsing."""
        self.log.info(
            "{}: Parsing MzIdentML file {}...".format(
                datetime.now().strftime("%H:%M:%S"), file_path
            )
        )

    def _log_parsing_complete(self, file_path):
        """Log the completion of parsing."""
        self.log.info(
            "{}: Done parsing MzIdentML file {}.".format(
                datetime.now().strftime("%H:%M:%S"), file_path
            )
        )

    def _log_aggregation_start(self, file_prefix_name):
        """Log the start of aggregation."""
        self.log.info(
            "{}: Aggregating MzIdentML file {}...".format(
                datetime.now().strftime("%H:%M:%S"), file_prefix_name
            )
        )

    def _log_aggregation_complete(self, file_prefix_name):
        """Log the completion of aggregation."""
        self.log.info(
            "{}: Done aggregating MzIdentML file {}...".format(
                datetime.now().strftime("%H:%M:%S"), file_prefix_name
            )
        )

    @staticmethod
    def parse_location(location):
        if "\\" in location:
            location = location.replace("\\", "/")
        return os.path.basename(location)

    @staticmethod
    def process_modification(modification):
        if not isinstance(modification, list):
            modifications = None
        else:
            modifi_list = list()
            for i in modification:
                if i.get("name", None) is not None:
                    modifi_list.append(str(i.get("location")) + "-" + i.get("name", None))
                elif i.get("cross-link receiver", None) is not None:
                    modifi_list.append(str(i.get("location")) + "-CrossLinkReceiver")
            modifications = ";".join(modifi_list)
        return modifications
