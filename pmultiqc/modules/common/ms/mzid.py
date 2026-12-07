from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime
import os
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

_REFERENCE_TAGS: frozenset[str] = frozenset(
    {
        "DBSequence",
        "Peptide",
        "PeptideEvidence",
        "Enzyme",
        "SpectraData",
    }
)

_STREAM_TAGS: frozenset[str] = _REFERENCE_TAGS | frozenset(
    {
        "SpectrumIdentificationResult",
        "ProteinAmbiguityGroup",
    }
)

_REQUIRED_FIELDS: tuple[str, ...] = (
    "spectrumID",
    "PeptideSequence",
    "chargeState",
    "accession",
    "experimentalMassToCharge",
    "calculatedMassToCharge",
)


@dataclass(slots=True)
class _ColumnFlags:
    has_score: bool = False
    has_location: bool = False
    has_rt: bool = False
    has_modification: bool = False


@dataclass(slots=True)
class _MzidFileContext:
    file_prefix_name: str
    db_seqs: dict[str, str | None] = field(default_factory=dict)
    peptides: dict[str, tuple[str | None, list[dict[str, Any]] | None, str | None]] = field(
        default_factory=dict
    )
    peptide_evidences: dict[str, tuple[str | None, str | None, bool]] = field(default_factory=dict)
    spectra_data: dict[str, tuple[str | None, str]] = field(default_factory=dict)
    enzyme: str | None = None
    sir_count: int = 0


def _local_tag(tag: Any) -> str:
    """Return XML local tag name without namespace prefix, or '' for non-element nodes."""
    if not isinstance(tag, str):
        return ""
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


def _parse_xml_bool(value: str | None, default: bool = False) -> bool:
    """Parse an xsd:boolean lexical value ('true'/'1' -> True, 'false'/'0' -> False)."""
    if value is None:
        return default
    return value.strip().lower() in ("true", "1")


def _clear_element(elem: ET._Element) -> None:
    """Clear element contents and drop consumed preceding siblings to bound memory."""
    elem.clear()
    parent = elem.getparent()
    if parent is not None:
        while elem.getprevious() is not None:
            del parent[0]


def _parse_modification_element(mod_elem: ET._Element) -> dict[str, Any]:
    """Extract a pyteomics-compatible modification dict from a <Modification> element."""
    mod_dict: dict[str, Any] = {}
    loc = mod_elem.attrib.get("location")
    if loc is not None:
        parsed_loc = _parse_int(loc)
        mod_dict["location"] = parsed_loc if parsed_loc is not None else loc

    for param in mod_elem:
        if _local_tag(param.tag) not in ("cvParam", "userParam"):
            continue
        name = param.attrib.get("name")
        if not name:
            continue
        value = param.attrib.get("value")
        if name == "cross-link receiver":
            mod_dict["cross-link receiver"] = value if value is not None else ""
        elif not value:
            mod_dict.setdefault("name", name)
        else:
            mod_dict[name] = value

    return mod_dict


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
            mods.append(_parse_modification_element(child))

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


def _parse_sii_children(
    sii_elem: ET._Element,
    default_rt: float | None,
) -> tuple[bool, float | None, float | None, list[str]]:
    """Extract threshold status, score, RT, and PeptideEvidenceRef IDs from an SII."""
    peptide_passes = True
    score: float | None = None
    sii_rt = default_rt
    pe_refs: list[str] = []

    for child in sii_elem:
        ctag = _local_tag(child.tag)
        if ctag == "PeptideEvidenceRef":
            pe_ref = child.attrib.get("peptideEvidence_ref")
            if pe_ref is not None:
                pe_refs.append(pe_ref)
        elif ctag in ("cvParam", "userParam"):
            name = child.attrib.get("name")
            if name == "peptide passes threshold":
                peptide_passes = _parse_xml_bool(child.attrib.get("value"), default=True)
            elif name in SEARCH_ENGINE_SCORE_NAMES:
                parsed_score = _parse_float(child.attrib.get("value"))
                if parsed_score is not None:
                    score = parsed_score
            elif name == "retention time":
                parsed_rt = _parse_float(child.attrib.get("value"))
                if parsed_rt is not None:
                    sii_rt = parsed_rt

    return peptide_passes, score, sii_rt, pe_refs


def _build_evidence_row(
    base_row: dict[str, Any],
    pe_ref: str,
    sii_pep_ref: str | None,
    file_ctx: _MzidFileContext,
) -> dict[str, Any]:
    """Combine SII-level fields with per-PeptideEvidence accession and peptide metadata."""
    db_ref, pe_pep_ref, is_decoy = file_ctx.peptide_evidences.get(pe_ref, (None, None, False))
    accession = file_ctx.db_seqs.get(db_ref) if db_ref is not None else None
    pep_ref = sii_pep_ref if sii_pep_ref is not None else pe_pep_ref
    seq, mods, mods_str = file_ctx.peptides.get(pep_ref, (None, None, None))
    return {
        **base_row,
        "PeptideSequence": seq,
        "accession": accession,
        "Modification": mods,
        "Modifications": mods_str,
        "isDecoy": is_decoy,
    }


def _find_missing_required_fields(rows: list[dict[str, Any]]) -> list[str]:
    """Return required column names that are absent (all None) across extracted rows."""
    return [col for col in _REQUIRED_FIELDS if not any(r[col] is not None for r in rows)]


def _normalize_optional_fields(row: dict[str, Any], flags: _ColumnFlags) -> None:
    """Ensure optional DataFrame columns are consistently present or omitted."""
    for col, present in (
        ("location", flags.has_location),
        ("retention_time", flags.has_rt),
        ("search_engine_score", flags.has_score),
    ):
        if present:
            row.setdefault(col, None)
        else:
            row.pop(col, None)
    if not flags.has_modification:
        row["Modification"] = None
        row["Modifications"] = None


def extract_first_enzyme(file_path: str | Path) -> str | None:
    """Stream-scan an mzIdentML file until the first <Enzyme> element is found."""
    context = ET.iterparse(
        str(file_path),
        events=("end",),
        remove_comments=True,
        remove_pis=True,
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
        rows, flags = self._extract_mzid_data()
        if not rows:
            self.filtered_mzid_df = pd.DataFrame()
            return

        self.filtered_mzid_df = self._build_dataframe(rows=rows, flags=flags)

    def _extract_mzid_data(self) -> tuple[list[dict[str, Any]], _ColumnFlags]:
        """Stream-parse MzIdentML files without random byte-offset seeking."""
        rows: list[dict[str, Any]] = []
        flags = _ColumnFlags()
        self.enzymes = []

        for file_path in self.file_paths:
            self._parse_single_file(file_path, rows, flags)

        return rows, flags

    def _parse_single_file(
        self,
        file_path: str | Path,
        rows: list[dict[str, Any]],
        flags: _ColumnFlags,
    ) -> None:
        """Stream-parse one MzIdentML file and append filtered PSM rows."""
        self._log_parsing_start(file_path)
        file_ctx = _MzidFileContext(file_prefix_name=file_prefix(file_path))

        context = ET.iterparse(
            str(file_path),
            events=("end",),
            remove_comments=True,
            remove_pis=True,
            resolve_entities=False,
            no_network=True,
            load_dtd=False,
        )

        for _, elem in context:
            tag = _local_tag(elem.tag)
            if tag not in _STREAM_TAGS:
                continue
            if tag == "SpectrumIdentificationResult":
                if file_ctx.sir_count == 0:
                    self._log_parsing_complete(file_path)
                    self._log_aggregation_start(file_ctx.file_prefix_name)
                file_ctx.sir_count += 1
                self._process_sir_element(elem, file_ctx, flags, rows)
                _clear_element(elem)
            elif tag == "ProteinAmbiguityGroup":
                _clear_element(elem)
            else:
                self._record_reference_element(tag, elem, file_ctx)
                _clear_element(elem)

        if file_ctx.sir_count == 0:
            raise ValueError(f"Please check your MzIdentML: {file_path}")

        self.enzymes.append(file_ctx.enzyme or "Trypsin")
        self._log_aggregation_complete(file_ctx.file_prefix_name)

    def _record_reference_element(
        self,
        tag: str,
        elem: ET._Element,
        file_ctx: _MzidFileContext,
    ) -> None:
        """Index lookup elements (<DBSequence>, <Peptide>, <PeptideEvidence>, etc.)."""
        attrs = elem.attrib
        elem_id = attrs.get("id")

        if tag == "DBSequence" and elem_id is not None:
            file_ctx.db_seqs[elem_id] = attrs.get("accession")
        elif tag == "Peptide" and elem_id is not None:
            seq, mods = _parse_peptide_modifications(elem)
            mods_str = self.process_modification(mods) if mods is not None else None
            file_ctx.peptides[elem_id] = (seq, mods, mods_str)
        elif tag == "PeptideEvidence" and elem_id is not None:
            file_ctx.peptide_evidences[elem_id] = (
                attrs.get("dBSequence_ref"),
                attrs.get("peptide_ref"),
                _parse_xml_bool(attrs.get("isDecoy"), default=False),
            )
        elif tag == "Enzyme" and file_ctx.enzyme is None:
            file_ctx.enzyme = _extract_enzyme_name(elem)
        elif tag == "SpectraData" and elem_id is not None:
            raw_loc = attrs.get("location")
            if raw_loc is not None:
                parsed_loc = self.parse_location(raw_loc)
                file_ctx.spectra_data[elem_id] = (parsed_loc, file_prefix(parsed_loc))
            else:
                file_ctx.spectra_data[elem_id] = (None, file_ctx.file_prefix_name)

    def _process_sir_element(
        self,
        sir_elem: ET._Element,
        file_ctx: _MzidFileContext,
        flags: _ColumnFlags,
        rows: list[dict[str, Any]],
    ) -> None:
        """Extract filtered rank-1 PSM rows from a <SpectrumIdentificationResult> element."""
        spec_id = sir_elem.attrib.get("spectrumID")
        sd_ref = sir_elem.attrib.get("spectraData_ref")
        sd_loc, fname = file_ctx.spectra_data.get(sd_ref, (None, file_ctx.file_prefix_name))

        sir_rt: float | None = None
        sii_elems: list[ET._Element] = []
        for child in sir_elem:
            ctag = _local_tag(child.tag)
            if ctag == "SpectrumIdentificationItem":
                sii_elems.append(child)
            elif ctag in ("cvParam", "userParam") and child.attrib.get("name") == "retention time":
                sir_rt = _parse_float(child.attrib.get("value"))

        sir_meta = (spec_id, sd_loc, fname, sir_rt)
        for sii in sii_elems:
            self._append_sii_rows(sii, sir_meta, file_ctx, flags, rows)

    @staticmethod
    def _append_sii_rows(
        sii_elem: ET._Element,
        sir_meta: tuple[str | None, str | None, str, float | None],
        file_ctx: _MzidFileContext,
        flags: _ColumnFlags,
        rows: list[dict[str, Any]],
    ) -> None:
        """Append one row per PeptideEvidenceRef for a passing rank-1 SII."""
        attrs = sii_elem.attrib
        if _parse_int(attrs.get("rank")) != 1:
            return
        if not _parse_xml_bool(attrs.get("passThreshold"), default=False):
            return

        peptide_passes, score, sii_rt, pe_refs = _parse_sii_children(sii_elem, sir_meta[3])
        if not peptide_passes or not pe_refs:
            return

        base_row: dict[str, Any] = {
            "spectrumID": sir_meta[0],
            "chargeState": _parse_int(attrs.get("chargeState")),
            "experimentalMassToCharge": _parse_float(attrs.get("experimentalMassToCharge")),
            "calculatedMassToCharge": _parse_float(attrs.get("calculatedMassToCharge")),
            "mzid_file_name": file_ctx.file_prefix_name,
            "filename": sir_meta[2],
        }
        if score is not None:
            base_row["search_engine_score"] = score
            flags.has_score = True
        if sir_meta[1] is not None:
            base_row["location"] = sir_meta[1]
            flags.has_location = True
        if sii_rt is not None:
            base_row["retention_time"] = sii_rt
            flags.has_rt = True

        sii_pep_ref = attrs.get("peptide_ref")
        for pe_ref in pe_refs:
            row = _build_evidence_row(base_row, pe_ref, sii_pep_ref, file_ctx)
            if row["Modification"] is not None:
                flags.has_modification = True
            rows.append(row)

    def _build_dataframe(
        self,
        rows: list[dict[str, Any]],
        flags: _ColumnFlags,
    ) -> pd.DataFrame:
        """Validate required fields, filter contaminants, and compute accession groups."""
        missing_cols = _find_missing_required_fields(rows)
        if missing_cols:
            self.log.warning("MzIdentML file is missing required fields: %s", missing_cols)
            return pd.DataFrame()

        if not flags.has_score:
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
            acc_groups.setdefault(key, {})[acc] = None
            filtered_rows.append(row)

        if not filtered_rows:
            return pd.DataFrame()

        group_str = {key: ";".join(str(a) for a in accs) for key, accs in acc_groups.items()}
        for row in filtered_rows:
            row["accession_group"] = group_str[(row["spectrumID"], row["PeptideSequence"])]
            _normalize_optional_fields(row, flags)

        return pd.DataFrame(filtered_rows)

    def _log_parsing_start(self, file_path):
        """Log the start of parsing."""
        self.log.info(
            "%s: Parsing MzIdentML file %s...",
            datetime.now().strftime("%H:%M:%S"),
            file_path,
        )

    def _log_parsing_complete(self, file_path):
        """Log the completion of parsing."""
        self.log.info(
            "%s: Done parsing MzIdentML file %s.",
            datetime.now().strftime("%H:%M:%S"),
            file_path,
        )

    def _log_aggregation_start(self, file_prefix_name):
        """Log the start of aggregation."""
        self.log.info(
            "%s: Aggregating MzIdentML file %s...",
            datetime.now().strftime("%H:%M:%S"),
            file_prefix_name,
        )

    def _log_aggregation_complete(self, file_prefix_name):
        """Log the completion of aggregation."""
        self.log.info(
            "%s: Done aggregating MzIdentML file %s...",
            datetime.now().strftime("%H:%M:%S"),
            file_prefix_name,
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
            modifi_list = []
            for i in modification:
                if i.get("name", None) is not None:
                    modifi_list.append(str(i.get("location")) + "-" + i.get("name", None))
                elif i.get("cross-link receiver", None) is not None:
                    modifi_list.append(str(i.get("location")) + "-CrossLinkReceiver")
            modifications = ";".join(modifi_list)
        return modifications
