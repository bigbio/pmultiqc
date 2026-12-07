from collections import OrderedDict

import pandas as pd
import pytest

pytest.importorskip("pyopenms")

from pyopenms import MSExperiment, MSSpectrum, MzMLFile, Precursor

from pmultiqc.modules.common.histogram import Histogram
from pmultiqc.modules.common.ms.mzml import MzMLReader
from pmultiqc.modules.common.ms_io import get_ms_qc_info
from pmultiqc.modules.common.plots.ms import (
    draw_peak_intensity_distribution,
    draw_peaks_per_ms2,
)
from pmultiqc.modules.mzidentml.mzidentml import MzIdentMLModule


def test_get_ms_qc_info_ms1_empty_returns_five_nones():
    ms2_only = pd.DataFrame(
        [
            {
                "scan_id": "scan=1",
                "ms_level": 2,
                "summed_peak_intensities": 1000.0,
                "rt": 10.0,
                "num_peaks": 5,
                "acquisition_datetime": "2026-01-01T00:00:00",
                "precursor_intensity": 500.0,
            }
        ]
    )

    tic, bpc, peaks, stats, current_sum = get_ms_qc_info(ms2_only)
    assert (tic, bpc, peaks, stats, current_sum) == (None, None, None, None, None)

    empty_result = get_ms_qc_info(pd.DataFrame())
    assert empty_result == (None, None, None, None, None)


def test_mzml_reader_handles_ms1_less_mzml(tmp_path):
    mzml_path = tmp_path / "ms2_only.mzML"
    exp = MSExperiment()
    spec = MSSpectrum()
    spec.setMSLevel(2)
    spec.setRT(120.0)
    spec.setNativeID("scan=1")
    precursor = Precursor()
    precursor.setCharge(2)
    precursor.setIntensity(1000.0)
    spec.setPrecursors([precursor])
    spec.set_peaks(([100.0, 200.0], [500.0, 1500.0]))
    exp.addSpectrum(spec)
    MzMLFile().store(str(mzml_path), exp)

    reader = MzMLReader(
        file_paths=[str(mzml_path)],
        ms_with_psm=["ms2_only"],
        identified_spectrum={"ms2_only": ["scan=1"]},
        mzml_charge_plot=Histogram("Precursor Charge", plot_category="frequency"),
        mzml_peak_distribution_plot=Histogram(
            "Peak Intensity", plot_category="range", breaks=[0, 100, 1000, 10000]
        ),
        mzml_peaks_ms2_plot=Histogram(
            "#Peaks per MS/MS spectrum", plot_category="range", breaks=[0, 100, 200]
        ),
        mzml_charge_plot_1=Histogram("Precursor Charge", plot_category="frequency"),
        mzml_peak_distribution_plot_1=Histogram(
            "Peak Intensity", plot_category="range", breaks=[0, 100, 1000, 10000]
        ),
        mzml_peaks_ms2_plot_1=Histogram(
            "#Peaks per MS/MS spectrum", plot_category="range", breaks=[0, 100, 200]
        ),
        ms_without_psm=[],
        enable_dia=False,
        enable_mzid=True,
    )
    reader.parse()

    assert reader.total_ms2_spectra == 1
    assert reader.mzml_table == {"ms2_only": {"MS1_Num": 0, "MS2_Num": 1}}
    assert reader.ms1_tic == {}
    assert reader.ms1_bpc == {}
    assert reader.ms1_peaks == {}
    assert reader.ms1_general_stats == {}
    assert reader.current_sum_by_run == {}


def test_mzidentml_draw_plots_without_spectra_files(monkeypatch):
    sub_sections = {
        k: []
        for k in [
            "experiment",
            "summary",
            "identification",
            "search_engine",
            "contaminants",
            "quantification",
            "ms1",
            "ms2",
            "mass_error",
            "rt_qc",
        ]
    }
    module = MzIdentMLModule(lambda *a, **k: [], sub_sections, [])
    module.mgf_paths = []
    module.ms_paths = []
    module.cal_num_table_data = {
        "ms_runs": {
            "run1": {
                "protein_num": 1,
                "peptide_num": 1,
                "unique_peptide_num": 1,
                "modified_peptide_num": 0,
            }
        }
    }
    module.pep_plot = Histogram("Number of peptides per proteins", plot_category="frequency")
    module.pep_plot.add_value(1)
    cats = OrderedDict(
        {
            "Frequency": {
                "name": "Frequency",
                "description": "Number of identified peptides per protein.",
            }
        }
    )
    module.pep_plot.to_dict(percentage=True, cats=cats)

    module.oversampling_plot = Histogram(
        "MS/MS counts per 3D-peak", plot_category="frequency", breaks=[1, 2, 3]
    )
    module.oversampling_plot.add_value(1)
    module.oversampling_plot.to_dict()
    module.oversampling = {"run1": module.oversampling_plot.dict["data"]}

    monkeypatch.setattr(
        "pmultiqc.modules.mzidentml.mzidentml.add_group_modules", lambda *a, **k: None
    )

    module.draw_plots()

    assert len(module.sub_sections["summary"]) >= 2
    assert len(module.sub_sections["identification"]) == 1
    assert len(module.sub_sections["ms2"]) == 1


def test_draw_ms2_plots_skip_when_plot_is_none():
    sub_sections = []
    ms_info = {"peaks_per_ms2": {}, "peak_distribution": {}}
    draw_peaks_per_ms2(sub_sections, None, ms_info)
    draw_peak_intensity_distribution(sub_sections, None, ms_info)
    assert sub_sections == []
