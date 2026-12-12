import argparse
import gzip
import json
import os
import secrets
import shutil
import subprocess
import time
import zipfile
from ftplib import FTP
from pathlib import Path
from urllib.parse import urlparse

import requests
from tqdm import tqdm

from pmultiqc.modules.common.file_utils import extract_files


def _validate_downloaded_file(filepath: str, expected_name: str | None = None) -> None:
    """Verify non-empty file and archive integrity for .zip / .gz downloads."""
    if not os.path.isfile(filepath) or os.path.getsize(filepath) == 0:
        raise IOError(f"Downloaded file is empty or missing: {filepath}")
    check_name = expected_name or filepath
    if check_name.endswith(".zip"):
        with zipfile.ZipFile(filepath, "r") as zf:
            bad_member = zf.testzip()
            if bad_member is not None:
                raise zipfile.BadZipFile(f"Corrupt ZIP member: {bad_member}")
    elif check_name.endswith(".gz"):
        with gzip.open(filepath, "rb") as gz:
            while gz.read(1024 * 1024):
                pass


def _retry_sleep(attempt: int, backoff_factor: float) -> None:
    """Sleep with capped exponential backoff plus jitter."""
    jitter = secrets.randbelow(2000) / 1000.0
    sleep_time = min(30.0, 1.5 * (backoff_factor ** (attempt - 1))) + jitter
    print(f"Retrying in {sleep_time:.1f} seconds...")
    time.sleep(sleep_time)


def _stream_https_to_file(
    url: str,
    part_path: str,
    filename: str,
    timeout: int = 60,
    verify_ssl: bool = True,
) -> None:
    """Stream an HTTPS resource with explicit timeouts and Content-Length verification."""
    with requests.get(
        url,
        headers={"User-Agent": "pmultiqc-ci/1.0"},
        stream=True,
        timeout=(30, timeout),
        verify=verify_ssl,
    ) as resp:
        resp.raise_for_status()
        total_header = resp.headers.get("Content-Length")
        total_size = int(total_header) if total_header and total_header.isdigit() else None
        received = 0
        with open(part_path, "wb") as out_f, tqdm(
            total=total_size, unit="B", unit_scale=True, desc=filename
        ) as pbar:
            for chunk in resp.iter_content(chunk_size=65536):
                if not chunk:
                    continue
                out_f.write(chunk)
                received += len(chunk)
                pbar.update(len(chunk))
        if total_size is not None and received < total_size:
            raise IOError(
                f"Incomplete download from {url}: received {received} of {total_size} bytes"
            )


def _stream_ftp_to_file(ftp_host: str, ftp_path: str, part_path: str, filename: str) -> None:
    """Stream an FTP resource to a temporary file and check advertised size when present."""
    with FTP(ftp_host, timeout=60) as ftp:
        ftp.login()
        total_size = ftp.size(ftp_path)
        received = 0
        with open(part_path, "wb") as out_f, tqdm(
            total=total_size, unit="B", unit_scale=True, desc=filename
        ) as pbar:
            def _write_chunk(data: bytes) -> None:
                nonlocal received
                out_f.write(data)
                received += len(data)
                pbar.update(len(data))

            ftp.retrbinary(f"RETR {ftp_path}", _write_chunk)
        if total_size is not None and received < total_size:
            raise IOError(
                f"Incomplete FTP download for {filename}: "
                f"received {received} of {total_size} bytes"
            )


def _download_https_with_retries(
    url: str,
    local_filepath: str,
    max_retries: int,
    backoff_factor: float,
) -> Exception | None:
    """Attempt HTTPS download with retries and integrity checks; returns None on success."""
    filename = os.path.basename(local_filepath)
    part_filepath = f"{local_filepath}.part"
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            print(f"[Attempt {attempt}/{max_retries}] Trying HTTPS download: {url}")
            try:
                _stream_https_to_file(url, part_filepath, filename, verify_ssl=True)
            except requests.exceptions.SSLError:
                print(
                    "⚠️ SSL certificate verification failed; "
                    "retrying with unverified SSL for this request..."
                )
                _stream_https_to_file(url, part_filepath, filename, verify_ssl=False)

            _validate_downloaded_file(part_filepath, expected_name=filename)
            os.replace(part_filepath, local_filepath)
            print(f"✅ HTTPS download complete: {filename}")
            return None
        except (requests.RequestException, OSError, zipfile.BadZipFile) as http_err:
            last_err = http_err
            if os.path.exists(part_filepath):
                os.remove(part_filepath)
            print(f"⚠️ HTTPS attempt {attempt} failed: {http_err}")
            if attempt < max_retries:
                _retry_sleep(attempt, backoff_factor)
    return last_err


def _download_ftp_with_retries(
    ftp_host: str,
    ftp_path: str,
    local_filepath: str,
    max_retries: int,
    backoff_factor: float,
) -> Exception | None:
    """Attempt FTP fallback download with retries and integrity checks; returns None on success."""
    filename = os.path.basename(local_filepath)
    part_filepath = f"{local_filepath}.part"
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            print(f"[Attempt {attempt}/{max_retries}] Trying FTP download: {ftp_host}{ftp_path}")
            _stream_ftp_to_file(ftp_host, ftp_path, part_filepath, filename)
            _validate_downloaded_file(part_filepath, expected_name=filename)
            os.replace(part_filepath, local_filepath)
            print(f"✅ FTP download complete: {filename}")
            return None
        except (OSError, zipfile.BadZipFile, EOFError) as ftp_err:
            last_err = ftp_err
            if os.path.exists(part_filepath):
                os.remove(part_filepath)
            print(f"⚠️ FTP attempt {attempt} failed: {ftp_err}")
            if attempt < max_retries:
                _retry_sleep(attempt, backoff_factor)
    return last_err


def download_file(url, save_path, max_retries=8, backoff_factor=1.8, cache_dir=None):
    parsed_url = urlparse(url)
    if parsed_url.scheme not in ("http", "https"):
        raise ValueError(f"Unsupported URL scheme: {parsed_url.scheme!r}")
    filename = os.path.basename(parsed_url.path)
    local_filepath = os.path.join(save_path, filename)
    Path(save_path).mkdir(parents=True, exist_ok=True)

    # Reuse a pre-fetched file from --cache-dir when available and valid.
    if cache_dir:
        cached_file = os.path.join(cache_dir, filename)
        if os.path.isfile(cached_file):
            try:
                _validate_downloaded_file(cached_file, expected_name=filename)
                shutil.copy2(cached_file, local_filepath)
                print(f"✅ Restored from cache: {filename}")
                return
            except (OSError, zipfile.BadZipFile) as cache_err:
                print(
                    f"⚠️ Cached file {cached_file} failed validation ({cache_err}); "
                    "re-downloading..."
                )

    last_err = _download_https_with_retries(url, local_filepath, max_retries, backoff_factor)
    if last_err is None:
        return

    ftp_host = parsed_url.hostname
    if ftp_host and ftp_host.startswith("ftp."):
        print("HTTPS download failed after maximum retries. Trying FTP fallback...")
        last_err = _download_ftp_with_retries(
            ftp_host, parsed_url.path, local_filepath, max_retries, backoff_factor
        )
        if last_err is None:
            return

    print("❌ All download attempts failed.")
    raise last_err


def delete_old_examples(folder_path):
    for filename in os.listdir(folder_path):
        file_path = os.path.join(folder_path, filename)

        if os.path.isfile(file_path):
            os.remove(file_path)
            print(f"Deleted file: {file_path}")

        elif os.path.isdir(file_path):
            shutil.rmtree(file_path)
            print(f"Deleted folder: {file_path}")


def run_pmultiqc(download_path, report_path, plugin_type):
    # Normalize plugin_type to a list if it's a string (backward compatibility)
    if isinstance(plugin_type, str):
        plugin_type = [plugin_type]
    elif not isinstance(plugin_type, list) or len(plugin_type) == 0:
        raise ValueError(f"Invalid plugin_type format: {plugin_type}. Expected list or string.")

    plugin_name = plugin_type[0]
    command = None

    if plugin_name == "maxquant":
        command = ["multiqc", "--maxquant-plugin", download_path, "-o", report_path]

    elif plugin_name == "proteobench":
        command = ["multiqc", "--proteobench-plugin", download_path, "-o", report_path]

    elif plugin_name == "mzid":
        command = ["multiqc", "--mzid-plugin", download_path, "-o", report_path]

    elif plugin_name == "fragpipe":
        command = ["multiqc", "--fragpipe-plugin", download_path, "-o", report_path]

    elif plugin_name == "mhcquant":
        command = ["multiqc", "--mhcquant-plugin", download_path, "-o", report_path]

    elif plugin_name in ["dia", "tmt", "lfq"]:
        command = [
            "multiqc",
            "--quantms-plugin",
            download_path,
            "--config",
            os.path.join(download_path, "multiqc_config.yml"),
            "-o",
            report_path,
        ]
    elif plugin_name == "diann":
        command = ["multiqc", "--diann-plugin", download_path, "-o", report_path]
    elif plugin_name == "qpx":
        command = [
            "multiqc",
            "--qpx-plugin",
            download_path,
            "--config",
            os.path.join(download_path, "results/multiqc_config.yml"),
            "-o",
            report_path
        ]
    else:
        raise ValueError(f"Unknown plugin type: {plugin_name}")

    # Handle additional flags (e.g., disable_hoverinfo)
    if len(plugin_type) > 1:
        for flag in plugin_type[1:]:
            if flag == "disable_hoverinfo":
                command.append("--disable-hoverinfo")

    subprocess.run(command, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def new_examples(config_file, project_accession=None, cache_dir=None):

    if not os.path.exists(config_file):
        print(f"Error: config file {config_file} does not exist!")
        return

    with open(config_file, "r") as f:
        config = json.load(f)

    projects = config.get("projects", [])

    # Filter to specific project if accession is provided
    if project_accession:
        projects = [p for p in projects if p.get("accession") == project_accession]
        if not projects:
            print(f"❌ Project with accession '{project_accession}' not found in config!")
            return
        print(f"✅ Processing project: {project_accession}")

    for project in projects:
        accession = project.get("accession")
        urls = project.get("urls")
        report_path = project.get("path")
        file_type = project.get("file_type")

        # Validate required fields
        if not accession:
            print("⚠️ Skipping project: missing accession field")
            continue
        if not urls:
            print(f"⚠️ Skipping project {accession}: missing 'urls' field")
            continue
        if not report_path:
            print(f"⚠️ Skipping project {accession}: missing 'path' field")
            continue
        if not file_type:
            print(f"⚠️ Skipping project {accession}: missing 'file_type' field")
            continue

        print(f"\n{'='*60}")
        print(f"Processing project: {accession}")
        print(f"Report path: {report_path}")
        print(f"File type: {file_type}")
        print(f"{'='*60}\n")

        download_path = "./data_temp"

        if os.path.exists(download_path):
            shutil.rmtree(download_path)
        Path(download_path).mkdir(parents=True, exist_ok=True)

        try:
            for url in urls:
                print(f"Downloading: {url}")
                download_file(url, download_path, cache_dir=cache_dir)

            extract_files(download_path)

            Path(report_path).mkdir(parents=True, exist_ok=True)
            delete_old_examples(report_path)

            print("Running pmultiqc...")
            run_pmultiqc(download_path, report_path, file_type)

            print(f"✅ Successfully processed project: {accession}")
        except Exception as e:
            print(f"❌ Error processing project {accession}: {e}")
            raise
        finally:
            # Clean up download directory
            if os.path.exists(download_path):
                shutil.rmtree(download_path)


def main():
    parser = argparse.ArgumentParser(description="Update pmultiqc examples")
    parser.add_argument(
        "--project",
        type=str,
        help="Process only a specific project by accession (e.g., 'LFQ_PXD007683')",
    )
    parser.add_argument(
        "--config",
        type=str,
        default="docs/config.json",
        help="Path to config.json file (default: docs/config.json)",
    )
    parser.add_argument(
        "--cache-dir",
        type=str,
        default=None,
        help="Optional directory with pre-fetched dataset archives to reuse before downloading",
    )
    args = parser.parse_args()

    new_examples(args.config, args.project, cache_dir=args.cache_dir)


if __name__ == "__main__":
    main()
