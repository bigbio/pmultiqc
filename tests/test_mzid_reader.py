from __future__ import annotations

from pathlib import Path
from textwrap import dedent

import pytest

from pmultiqc.modules.common.ms.mzid import MzidReader, extract_first_enzyme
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
