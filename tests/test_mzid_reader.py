from __future__ import annotations

from pathlib import Path
from textwrap import dedent

from lxml import etree as ET
from multiqc import config
import pytest

from pmultiqc.modules.common.histogram import Histogram
from pmultiqc.modules.common.ms.mzid import MzidReader, _local_tag, extract_first_enzyme
from pmultiqc.modules.mzidentml.mzidentml import MzIdentMLModule


SAMPLE_MZID_12 = dedent(
    """\
    <?xml version="1.0" encoding="UTF-8"?>
    <MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.2" id="report" version="1.2.0">
      <SequenceCollection>
        <DBSequence id="DB_1" accession="sp|P0A6F5|CH60_ECOLI" />
        <DBSequence id="DB_2" accession="sp|P0A6F6|CH60_ALT" />
        <DBSequence id="DB_CONT" accession="CONT_P04264" />
        <DBSequence id="DB_DEC" accession="DECOY_P00001" />
        <Peptide id="PEP_1">
          <PeptideSequence>DGVSVAR</PeptideSequence>
        </Peptide>
        <Peptide id="PEP_2">
          <PeptideSequence>ACDMK</PeptideSequence>
          <Modification location="2" monoisotopicMassDelta="57.02146">
            <cvParam accession="UNIMOD:4" cvRef="UNIMOD" name="Carbamidomethyl" />
          </Modification>
          <Modification location="4" monoisotopicMassDelta="15.99491">
            <cvParam accession="UNIMOD:35" cvRef="UNIMOD" name="Oxidation" />
          </Modification>
        </Peptide>
        <Peptide id="PEP_XL">
          <PeptideSequence>KPEPTIDE</PeptideSequence>
          <Modification location="1">
            <cvParam accession="MS:1002510" cvRef="PSI-MS" name="cross-link receiver" value="xl1" />
          </Modification>
        </Peptide>
        <PeptideEvidence id="PE_1" dBSequence_ref="DB_1" peptide_ref="PEP_1" isDecoy="false" />
        <PeptideEvidence id="PE_1B" dBSequence_ref="DB_2" peptide_ref="PEP_1" isDecoy="false" />
        <PeptideEvidence id="PE_2" dBSequence_ref="DB_2" peptide_ref="PEP_2" isDecoy="false" />
        <PeptideEvidence id="PE_CONT" dBSequence_ref="DB_CONT" peptide_ref="PEP_1" isDecoy="false" />
        <PeptideEvidence id="PE_DEC" dBSequence_ref="DB_DEC" peptide_ref="PEP_XL" isDecoy="true" />
      </SequenceCollection>
      <AnalysisProtocolCollection>
        <SpectrumIdentificationProtocol id="SIP_1">
          <Enzymes>
            <Enzyme id="ENZ_1">
              <EnzymeName>
                <cvParam accession="MS:1001303" cvRef="PSI-MS" name="Arg-C" />
              </EnzymeName>
            </Enzyme>
          </Enzymes>
        </SpectrumIdentificationProtocol>
      </AnalysisProtocolCollection>
      <DataCollection>
        <Inputs>
          <SpectraData id="SD_1" location="C:\\data\\raw\\run_one.mgf" />
        </Inputs>
        <AnalysisData>
          <SpectrumIdentificationList id="SIL_1">
            <SpectrumIdentificationResult id="SIR_1" spectrumID="index=0" spectraData_ref="SD_1">
              <SpectrumIdentificationItem id="SII_1_1" rank="1" passThreshold="true"
                  chargeState="2" experimentalMassToCharge="352.189" calculatedMassToCharge="352.190"
                  peptide_ref="PEP_1">
                <PeptideEvidenceRef peptideEvidence_ref="PE_1" />
                <PeptideEvidenceRef peptideEvidence_ref="PE_1B" />
                <PeptideEvidenceRef peptideEvidence_ref="PE_CONT" />
                <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="28.65" />
                <cvParam accession="MS:1002500" cvRef="PSI-MS" name="peptide passes threshold" value="true" />
              </SpectrumIdentificationItem>
              <SpectrumIdentificationItem id="SII_1_2" rank="2" passThreshold="true"
                  chargeState="2" experimentalMassToCharge="352.189" calculatedMassToCharge="352.190"
                  peptide_ref="PEP_2">
                <PeptideEvidenceRef peptideEvidence_ref="PE_2" />
                <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="10.0" />
              </SpectrumIdentificationItem>
              <cvParam accession="MS:1000894" cvRef="PSI-MS" name="retention time" value="123.4" />
            </SpectrumIdentificationResult>
            <SpectrumIdentificationResult id="SIR_2" spectrumID="index=1" spectraData_ref="SD_1">
              <SpectrumIdentificationItem id="SII_2_1" rank="1" passThreshold="true"
                  chargeState="3" experimentalMassToCharge="500.25" calculatedMassToCharge="500.24"
                  peptide_ref="PEP_2">
                <PeptideEvidenceRef peptideEvidence_ref="PE_2" />
                <cvParam accession="MS:1002052" cvRef="PSI-MS" name="MS-GF:SpecEValue" value="1.5E-10" />
              </SpectrumIdentificationItem>
              <SpectrumIdentificationItem id="SII_2_2" rank="1" passThreshold="false"
                  chargeState="2" experimentalMassToCharge="501.0" calculatedMassToCharge="501.0"
                  peptide_ref="PEP_1">
                <PeptideEvidenceRef peptideEvidence_ref="PE_1" />
              </SpectrumIdentificationItem>
              <SpectrumIdentificationItem id="SII_2_3" rank="1" passThreshold="true"
                  chargeState="2" experimentalMassToCharge="502.0" calculatedMassToCharge="502.0"
                  peptide_ref="PEP_1">
                <PeptideEvidenceRef peptideEvidence_ref="PE_1" />
                <cvParam accession="MS:1002500" cvRef="PSI-MS" name="peptide passes threshold" value="false" />
              </SpectrumIdentificationItem>
            </SpectrumIdentificationResult>
            <SpectrumIdentificationResult id="SIR_3" spectrumID="index=2" spectraData_ref="SD_1">
              <SpectrumIdentificationItem id="SII_3_1" rank="1" passThreshold="true"
                  chargeState="2" experimentalMassToCharge="450.2" calculatedMassToCharge="450.2"
                  peptide_ref="PEP_XL">
                <PeptideEvidenceRef peptideEvidence_ref="PE_DEC" />
                <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="19.5" />
              </SpectrumIdentificationItem>
            </SpectrumIdentificationResult>
          </SpectrumIdentificationList>
        </AnalysisData>
      </DataCollection>
    </MzIdentML>
    """
)


def test_mzid_reader_streaming_parses_identifications_mods_groups_and_enzyme(tmp_path: Path):
    mzid_path = tmp_path / "sample.mzid"
    mzid_path.write_text(SAMPLE_MZID_12, encoding="utf-8")

    reader = MzidReader([mzid_path])
    reader.parse()

    df = reader.filtered_mzid_df
    assert reader.enzymes == ["Arg-C"]
    assert extract_first_enzyme(mzid_path) == "Arg-C"

    # 2 non-contaminant PE refs on SIR_1 + 1 on SIR_2 + 1 decoy on SIR_3
    assert len(df) == 4
    assert not df["accession"].str.lower().str.startswith("cont").any()
    assert df["location"].unique().tolist() == ["run_one.mgf"]
    assert df["filename"].unique().tolist() == ["run_one"]

    sir1 = df[df["spectrumID"] == "index=0"]
    assert len(sir1) == 2
    assert sir1["accession_group"].unique().tolist() == [
        "sp|P0A6F5|CH60_ECOLI;sp|P0A6F6|CH60_ALT"
    ]
    assert sir1["search_engine_score"].iloc[0] == pytest.approx(28.65)
    assert sir1["retention_time"].iloc[0] == pytest.approx(123.4)
    assert sir1["Modifications"].isna().all()

    sir2 = df[df["spectrumID"] == "index=1"]
    assert len(sir2) == 1
    assert sir2["Modifications"].iloc[0] == "2-Carbamidomethyl;4-Oxidation"
    assert sir2["search_engine_score"].iloc[0] == pytest.approx(1.5e-10)

    sir3 = df[df["spectrumID"] == "index=2"]
    assert len(sir3) == 1
    assert bool(sir3["isDecoy"].iloc[0]) is True
    assert sir3["Modifications"].iloc[0] == "1-CrossLinkReceiver"


def test_mzid_reader_raises_on_empty_identification_list(tmp_path: Path):
    mzid_path = tmp_path / "empty.mzid"
    mzid_path.write_text(
        '<MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.2"><DataCollection /></MzIdentML>',
        encoding="utf-8",
    )

    reader = MzidReader([mzid_path])
    with pytest.raises(ValueError, match="Please check your MzIdentML"):
        reader.parse()


def test_mzid_reader_handles_missing_location_and_unmodified_peptides(tmp_path: Path):
    mzid_path = tmp_path / "no_loc.mzid"
    mzid_path.write_text(
        dedent(
            """\
            <?xml version="1.0" encoding="UTF-8"?>
            <MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.1" version="1.1.0">
              <SequenceCollection>
                <DBSequence id="DB_1" accession="P12345" />
                <Peptide id="P_1"><PeptideSequence>PEPTIDE</PeptideSequence></Peptide>
                <PeptideEvidence id="PE_1" dBSequence_ref="DB_1" peptide_ref="P_1" />
              </SequenceCollection>
              <DataCollection>
                <AnalysisData>
                  <SpectrumIdentificationList id="SIL_1">
                    <SpectrumIdentificationResult id="SIR_1" spectrumID="scan=1">
                      <SpectrumIdentificationItem id="SII_1" rank="1" passThreshold="true"
                          chargeState="2" experimentalMassToCharge="400.0"
                          calculatedMassToCharge="400.0" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_1" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="42.0" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                  </SpectrumIdentificationList>
                </AnalysisData>
              </DataCollection>
            </MzIdentML>
            """
        ),
        encoding="utf-8",
    )

    reader = MzidReader([mzid_path])
    reader.parse()

    assert reader.enzymes == ["Trypsin"]
    df = reader.filtered_mzid_df
    assert len(df) == 1
    assert "location" not in df.columns
    assert df["filename"].iloc[0] == "no_loc"
    assert bool(df["isDecoy"].iloc[0]) is False
    assert df["Modifications"].isna().iloc[0]


def test_parse_out_mgf_set_lookup_and_unmatched_run_set(tmp_path: Path):
    mgf_matched = tmp_path / "run_a.mgf"
    mgf_matched.write_text(
        dedent(
            """\
            BEGIN IONS
            TITLE=spec1
            RTINSECONDS=10.5
            PEPMASS=400.2
            CHARGE=2+
            100.0 50.0
            200.0 500.0
            END IONS
            BEGIN IONS
            TITLE=spec2
            RTINSECONDS=20.0
            PEPMASS=500.3
            CHARGE=3+
            150.0 200.0
            END IONS
            """
        ),
        encoding="utf-8",
    )
    mgf_unmatched = tmp_path / "run_b.mgf"
    mgf_unmatched.write_text(
        dedent(
            """\
            BEGIN IONS
            TITLE=spec3
            RTINSECONDS=30.0
            PEPMASS=600.4
            CHARGE=2+
            120.0 300.0
            END IONS
            """
        ),
        encoding="utf-8",
    )

    sub_sections = {k: [] for k in ["summary", "identification", "ms1", "ms2", "rt_qc"]}
    module = MzIdentMLModule(lambda *a, **k: [], sub_sections, [])
    module.mgf_paths = [str(mgf_matched), str(mgf_unmatched)]
    module.ms_with_psm = ["run_a"]
    module.identified_spectrum = {"run_a": ["index=0"]}
    module.ms_without_psm = set()

    module.parse_out_mgf()

    assert module.total_ms2_spectra == 3
    assert "run_b" in module.ms_without_psm
    assert module.ms_info["charge_distribution"]["identified_spectra"] == {"2": 1}
    assert module.ms_info["charge_distribution"]["unidentified_spectra"] == {"3": 1}
    assert len(module.mgf_rtinseconds) == 3


def test_mzid_reader_ignores_xml_comments_and_processing_instructions(tmp_path: Path):
    assert _local_tag(ET.Comment("comment").tag) == ""
    assert _local_tag(ET.ProcessingInstruction("pi", "data").tag) == ""

    mzid_path = tmp_path / "comments_and_pis.mzid"
    mzid_path.write_text(
        dedent(
            """\
            <?xml version="1.0" encoding="UTF-8"?>
            <?tool version="1.0"?>
            <MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.2" version="1.2.0">
              <!-- top-level comment -->
              <SequenceCollection>
                <DBSequence id="DB_1" accession="P12345" />
                <Peptide id="P_1">
                  <!-- comment inside Peptide -->
                  <?pi inside-peptide?>
                  <PeptideSequence>ACDMK</PeptideSequence>
                  <Modification location="2">
                    <!-- comment inside Modification -->
                    <?pi inside-mod?>
                    <cvParam accession="UNIMOD:4" cvRef="UNIMOD" name="Carbamidomethyl" />
                  </Modification>
                </Peptide>
                <PeptideEvidence id="PE_1" dBSequence_ref="DB_1" peptide_ref="P_1" isDecoy="false" />
              </SequenceCollection>
              <AnalysisProtocolCollection>
                <SpectrumIdentificationProtocol id="SIP_1">
                  <Enzymes>
                    <Enzyme id="ENZ_1">
                      <!-- comment inside Enzyme -->
                      <EnzymeName>
                        <?pi inside-enzyme-name?>
                        <cvParam accession="MS:1001251" cvRef="PSI-MS" name="Trypsin" />
                      </EnzymeName>
                    </Enzyme>
                  </Enzymes>
                </SpectrumIdentificationProtocol>
              </AnalysisProtocolCollection>
              <DataCollection>
                <AnalysisData>
                  <SpectrumIdentificationList id="SIL_1">
                    <SpectrumIdentificationResult id="SIR_1" spectrumID="index=0">
                      <!-- comment inside SIR -->
                      <SpectrumIdentificationItem id="SII_1" rank="1" passThreshold="true"
                          chargeState="2" experimentalMassToCharge="400.0"
                          calculatedMassToCharge="400.0" peptide_ref="P_1">
                        <!-- comment inside SII -->
                        <?pi inside-sii?>
                        <PeptideEvidenceRef peptideEvidence_ref="PE_1" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="31.5" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                  </SpectrumIdentificationList>
                </AnalysisData>
              </DataCollection>
            </MzIdentML>
            """
        ),
        encoding="utf-8",
    )

    assert extract_first_enzyme(mzid_path) == "Trypsin"

    reader = MzidReader([mzid_path])
    reader.parse()
    df = reader.filtered_mzid_df
    assert reader.enzymes == ["Trypsin"]
    assert len(df) == 1
    assert df["Modifications"].iloc[0] == "2-Carbamidomethyl"
    assert df["search_engine_score"].iloc[0] == pytest.approx(31.5)


def test_mzid_reader_parses_xsd_numeric_booleans_and_protein_detection_list(tmp_path: Path):
    mzid_path = tmp_path / "xsd_booleans.mzid"
    mzid_path.write_text(
        dedent(
            """\
            <?xml version="1.0" encoding="UTF-8"?>
            <MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.2" version="1.2.0">
              <SequenceCollection>
                <DBSequence id="DB_T" accession="P00001" />
                <DBSequence id="DB_D" accession="DECOY_P00002" />
                <Peptide id="P_1"><PeptideSequence>PEPTIDE</PeptideSequence></Peptide>
                <PeptideEvidence id="PE_T0" dBSequence_ref="DB_T" peptide_ref="P_1" isDecoy="0" />
                <PeptideEvidence id="PE_D1" dBSequence_ref="DB_D" peptide_ref="P_1" isDecoy="1" />
              </SequenceCollection>
              <DataCollection>
                <AnalysisData>
                  <SpectrumIdentificationList id="SIL_1">
                    <SpectrumIdentificationResult id="SIR_1" spectrumID="index=0">
                      <SpectrumIdentificationItem id="SII_1" rank="1" passThreshold="1"
                          chargeState="2" experimentalMassToCharge="400.0"
                          calculatedMassToCharge="400.0" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_T0" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="40.0" />
                        <cvParam accession="MS:1002500" cvRef="PSI-MS" name="peptide passes threshold" value="1" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                    <SpectrumIdentificationResult id="SIR_2" spectrumID="index=1">
                      <SpectrumIdentificationItem id="SII_2" rank="1" passThreshold="0"
                          chargeState="2" experimentalMassToCharge="400.0"
                          calculatedMassToCharge="400.0" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_T0" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="10.0" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                    <SpectrumIdentificationResult id="SIR_3" spectrumID="index=2">
                      <SpectrumIdentificationItem id="SII_3" rank="1" passThreshold="1"
                          chargeState="2" experimentalMassToCharge="400.0"
                          calculatedMassToCharge="400.0" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_D1" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="25.0" />
                        <cvParam accession="MS:1002500" cvRef="PSI-MS" name="peptide passes threshold" value="true" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                    <SpectrumIdentificationResult id="SIR_4" spectrumID="index=3">
                      <SpectrumIdentificationItem id="SII_4" rank="1" passThreshold="true"
                          chargeState="2" experimentalMassToCharge="400.0"
                          calculatedMassToCharge="400.0" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_T0" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="15.0" />
                        <cvParam accession="MS:1002500" cvRef="PSI-MS" name="peptide passes threshold" value="0" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                  </SpectrumIdentificationList>
                  <ProteinDetectionList id="PDL_1">
                    <ProteinAmbiguityGroup id="PAG_1">
                      <ProteinDetectionHypothesis id="PDH_1" dBSequence_ref="DB_T" passThreshold="true" />
                    </ProteinAmbiguityGroup>
                    <ProteinAmbiguityGroup id="PAG_2">
                      <ProteinDetectionHypothesis id="PDH_2" dBSequence_ref="DB_D" passThreshold="false" />
                    </ProteinAmbiguityGroup>
                  </ProteinDetectionList>
                </AnalysisData>
              </DataCollection>
            </MzIdentML>
            """
        ),
        encoding="utf-8",
    )

    reader = MzidReader([mzid_path])
    reader.parse()
    df = reader.filtered_mzid_df

    assert df["spectrumID"].tolist() == ["index=0", "index=2"]
    assert df["isDecoy"].tolist() == [False, True]


def test_mzid_reader_preserves_score_column_when_only_contaminant_has_score(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    mzid_path = tmp_path / "contam_score.mzid"
    mzid_path.write_text(
        dedent(
            """\
            <?xml version="1.0" encoding="UTF-8"?>
            <MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.2" version="1.2.0">
              <SequenceCollection>
                <DBSequence id="DB_CONT" accession="CONT_P04264" />
                <DBSequence id="DB_TGT" accession="P12345" />
                <Peptide id="P_1"><PeptideSequence>PEPTIDE</PeptideSequence></Peptide>
                <PeptideEvidence id="PE_CONT" dBSequence_ref="DB_CONT" peptide_ref="P_1" isDecoy="false" />
                <PeptideEvidence id="PE_TGT" dBSequence_ref="DB_TGT" peptide_ref="P_1" isDecoy="false" />
              </SequenceCollection>
              <DataCollection>
                <AnalysisData>
                  <SpectrumIdentificationList id="SIL_1">
                    <SpectrumIdentificationResult id="SIR_1" spectrumID="index=0">
                      <SpectrumIdentificationItem id="SII_1" rank="1" passThreshold="true"
                          chargeState="2" experimentalMassToCharge="400.0"
                          calculatedMassToCharge="400.0" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_CONT" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="50.0" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                    <SpectrumIdentificationResult id="SIR_2" spectrumID="index=1">
                      <SpectrumIdentificationItem id="SII_2" rank="1" passThreshold="true"
                          chargeState="2" experimentalMassToCharge="401.0"
                          calculatedMassToCharge="401.0" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_TGT" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                  </SpectrumIdentificationList>
                </AnalysisData>
              </DataCollection>
            </MzIdentML>
            """
        ),
        encoding="utf-8",
    )

    reader = MzidReader([mzid_path])
    reader.parse()
    df = reader.filtered_mzid_df
    assert len(df) == 1
    assert "search_engine_score" in df.columns
    assert df["search_engine_score"].isna().all()

    monkeypatch.setitem(config.kwargs, "remove_decoy", False)
    sub_sections = {k: [] for k in ["summary", "identification", "ms1", "ms2", "rt_qc"]}
    module = MzIdentMLModule(lambda *a, **k: [], sub_sections, [])
    module.mzid_paths = [str(mzid_path)]
    module.mzid_peptide_map = {}
    module.ms_without_psm = set()
    psm = module.parse_out_mzid()
    assert len(psm) == 1
    assert "search_engine_score" in psm.columns


def test_parse_out_mzid_decoy_only_run_removed_before_heatmap(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    mzid_path = tmp_path / "decoy_run.mzid"
    mzid_path.write_text(
        dedent(
            """\
            <?xml version="1.0" encoding="UTF-8"?>
            <MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.2" version="1.2.0">
              <SequenceCollection>
                <DBSequence id="DB_T" accession="P00001" />
                <DBSequence id="DB_D" accession="DECOY_P00002" />
                <Peptide id="P_1"><PeptideSequence>DGVSVAR</PeptideSequence></Peptide>
                <PeptideEvidence id="PE_T" dBSequence_ref="DB_T" peptide_ref="P_1" isDecoy="0" />
                <PeptideEvidence id="PE_D" dBSequence_ref="DB_D" peptide_ref="P_1" isDecoy="1" />
              </SequenceCollection>
              <DataCollection>
                <Inputs>
                  <SpectraData id="SD_T" location="run_target.mgf" />
                  <SpectraData id="SD_D" location="run_decoy.mgf" />
                </Inputs>
                <AnalysisData>
                  <SpectrumIdentificationList id="SIL_1">
                    <SpectrumIdentificationResult id="SIR_T" spectrumID="index=0" spectraData_ref="SD_T">
                      <SpectrumIdentificationItem id="SII_T" rank="1" passThreshold="true"
                          chargeState="2" experimentalMassToCharge="352.2"
                          calculatedMassToCharge="352.2" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_T" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="35.0" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                    <SpectrumIdentificationResult id="SIR_D" spectrumID="index=0" spectraData_ref="SD_D">
                      <SpectrumIdentificationItem id="SII_D" rank="1" passThreshold="true"
                          chargeState="2" experimentalMassToCharge="352.2"
                          calculatedMassToCharge="352.2" peptide_ref="P_1">
                        <PeptideEvidenceRef peptideEvidence_ref="PE_D" />
                        <cvParam accession="MS:1001171" cvRef="PSI-MS" name="Mascot:score" value="20.0" />
                      </SpectrumIdentificationItem>
                    </SpectrumIdentificationResult>
                  </SpectrumIdentificationList>
                </AnalysisData>
              </DataCollection>
            </MzIdentML>
            """
        ),
        encoding="utf-8",
    )

    mgf_body = dedent(
        """\
        BEGIN IONS
        TITLE=spec1
        RTINSECONDS=10.0
        PEPMASS=352.2
        CHARGE=2+
        100.0 50.0
        END IONS
        BEGIN IONS
        TITLE=spec2
        RTINSECONDS=20.0
        PEPMASS=400.0
        CHARGE=3+
        150.0 200.0
        END IONS
        """
    )
    mgf_target = tmp_path / "run_target.mgf"
    mgf_decoy = tmp_path / "run_decoy.mgf"
    mgf_target.write_text(mgf_body, encoding="utf-8")
    mgf_decoy.write_text(mgf_body, encoding="utf-8")

    monkeypatch.setitem(config.kwargs, "remove_decoy", True)
    sub_sections = {k: [] for k in ["summary", "identification", "ms1", "ms2", "rt_qc"]}
    module = MzIdentMLModule(lambda *a, **k: [], sub_sections, [])
    module.mzid_paths = [str(mzid_path)]
    module.mgf_paths = [str(mgf_target), str(mgf_decoy)]
    module.mzid_peptide_map = {}
    module.ms_without_psm = set()

    psm = module.parse_out_mzid()
    assert module.ms_with_psm == ["run_target"]
    assert "run_decoy" in module.ms_without_psm
    assert "run_decoy" not in module.identified_spectrum
    assert module.cal_num_table_data["ms_runs"]["run_decoy"]["peptide_num"] == 0

    module.parse_out_mgf()
    module.mzid_cal_heat_map_score(psm)
    scores, _, ynames = module.calculate_heatmap()
    assert ynames == ["run_target"]
    assert len(scores) == 1


def test_histogram_range_threshold_latch_and_cutoff_equality():
    # add_value latches out_threshold=True even if a subsequent value equals the threshold
    h_single = Histogram("#Peaks", plot_category="range", breaks=list(range(0, 1001, 100)))
    h_single.add_value(1001)
    h_single.add_value(1000)
    h_single.to_dict()
    assert ">= 1000" in h_single.dict["data"]
    assert h_single.dict["data"][">= 1000"] == 2

    # add_values_batch matches add_value when max value equals the threshold
    h_eq_batch = Histogram("#Peaks", plot_category="range", breaks=list(range(0, 1001, 100)))
    h_eq_batch.add_values_batch([500, 1000])
    h_eq_batch.to_dict()
    assert "= 1000" in h_eq_batch.dict["data"]
    assert ">= 1000" not in h_eq_batch.dict["data"]
    assert h_eq_batch.dict["data"]["= 1000"] == 1

    # add_values_batch sets out_threshold when any value strictly exceeds the threshold
    h_gt_batch = Histogram(
        "Peak Intensity",
        plot_category="range",
        breaks=[0, 10, 100, 300, 500, 700, 900, 1000, 3000, 6000, 10000],
    )
    h_gt_batch.add_values_batch([10000.0, 10001.0])
    h_gt_batch.to_dict()
    assert ">= 10000" in h_gt_batch.dict["data"]
    assert h_gt_batch.dict["data"][">= 10000"] == 2


def _make_mgf_spectrum(title: str, rt: float, num_peaks: int, max_intensity: float) -> str:
    peaks = [f"{100.0 + idx * 0.1:.1f} {1.0 if idx < num_peaks - 1 else max_intensity:.1f}" for idx in range(num_peaks)]
    return "\n".join(
        [
            "BEGIN IONS",
            f"TITLE={title}",
            f"RTINSECONDS={rt}",
            "PEPMASS=500.0",
            "CHARGE=2+",
            *peaks,
            "END IONS",
        ]
    )


@pytest.mark.parametrize(
    ("id_peaks", "id_bpi", "unid_peaks", "unid_bpi", "expected_peaks_key", "expected_bpi_key"),
    [
        (1000, 10000.0, 1001, 10001.0, ">= 1000", ">= 10000"),
        (1001, 10001.0, 1000, 10000.0, ">= 1000", ">= 10000"),
        (1000, 10000.0, 1000, 10000.0, "= 1000", "= 10000"),
    ],
)
def test_parse_out_mgf_aligns_paired_range_histogram_upper_bins(
    tmp_path: Path,
    id_peaks: int,
    id_bpi: float,
    unid_peaks: int,
    unid_bpi: float,
    expected_peaks_key: str,
    expected_bpi_key: str,
):
    mgf_path = tmp_path / "cutoff_run.mgf"
    mgf_path.write_text(
        "\n".join(
            [
                _make_mgf_spectrum("id_spec", 10.0, id_peaks, id_bpi),
                _make_mgf_spectrum("unid_spec", 20.0, unid_peaks, unid_bpi),
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    sub_sections = {k: [] for k in ["summary", "identification", "ms1", "ms2", "rt_qc"]}
    module = MzIdentMLModule(lambda *a, **k: [], sub_sections, [])
    module.mgf_paths = [str(mgf_path)]
    module.ms_with_psm = ["cutoff_run"]
    module.identified_spectrum = {"cutoff_run": ["index=0"]}
    module.ms_without_psm = set()

    module.parse_out_mgf()

    peaks_info = module.ms_info["peaks_per_ms2"]
    assert list(peaks_info["identified_spectra"].keys()) == list(
        peaks_info["unidentified_spectra"].keys()
    )
    assert list(module.mgf_peaks_ms2_plot.dict["cats"].keys()) == list(
        peaks_info["identified_spectra"].keys()
    )
    assert peaks_info["identified_spectra"][expected_peaks_key] == 1
    assert peaks_info["unidentified_spectra"][expected_peaks_key] == 1

    bpi_info = module.ms_info["peak_distribution"]
    assert list(bpi_info["identified_spectra"].keys()) == list(
        bpi_info["unidentified_spectra"].keys()
    )
    assert list(module.mgf_peak_distribution_plot.dict["cats"].keys()) == list(
        bpi_info["identified_spectra"].keys()
    )
    assert bpi_info["identified_spectra"][expected_bpi_key] == 1
    assert bpi_info["unidentified_spectra"][expected_bpi_key] == 1
