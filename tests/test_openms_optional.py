"""pyopenms is the optional ``openms`` extra: only the OpenMS readers and quantms need it.

Each check runs in a fresh interpreter with pyopenms hidden, so these tests pass with and
without pyopenms installed.
"""

import subprocess
import sys

import pytest

HIDE_PYOPENMS = "import sys; sys.modules['pyopenms'] = None\n"


def run_without_pyopenms(code):
    return subprocess.run(
        [sys.executable, "-c", HIDE_PYOPENMS + code], capture_output=True, text=True
    )


@pytest.mark.parametrize(
    "module_name, class_name",
    [
        ("proteobench", "ProteoBenchModule"),
        ("maxquant", "MaxQuantModule"),
        ("fragpipe", "FragPipeModule"),
        ("diann", "DiannModule"),
        ("mzidentml", "MzIdentMLModule"),
        ("qpx", "QpxModule"),
        ("mhcquant", "MhcquantModule"),
    ],
)
def test_plugin_loads_without_pyopenms(module_name, class_name):
    result = run_without_pyopenms(
        "from pmultiqc.modules.core.core import get_module\n"
        f"get_module({module_name!r}, {class_name!r})\n"
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize(
    "module, message",
    [
        ("pmultiqc.modules.quantms", "The quantms module needs pyopenms"),
        ("pmultiqc.modules.common.ms.mzml", "Reading mzML files needs pyopenms"),
        ("pmultiqc.modules.common.ms.idxml", "Reading idXML files needs pyopenms"),
    ],
)
def test_openms_readers_name_the_extra_when_pyopenms_is_missing(module, message):
    result = run_without_pyopenms(f"import {module}\n")
    assert result.returncode != 0
    assert message in result.stderr
    assert 'pip install "pmultiqc[openms]"' in result.stderr
