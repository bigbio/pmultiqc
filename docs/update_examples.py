import argparse
import gzip
import json
import os
import random
import shutil
import ssl
import subprocess
import time
import urllib.error
import urllib.request
import zipfile
from ftplib import FTP
from pathlib import Path
from urllib.parse import urlparse

from tqdm import tqdm

from pmultiqc.modules.common.file_utils import extract_files


def _validate_downloaded_file(filepath: str) -> None:
    """Verify non-empty file and archive integrity for .zip / .gz downloads."""
    if not os.path.isfile(filepath) or os.path.getsize(filepath) == 0:
        raise IOError(f"Downloaded file is empty or missing: {filepath}")
    if filepath.endswith(".zip"):
        with zipfile.ZipFile(filepath, "r") as zf:
            bad_member = zf.testzip()
            if bad_member is not None:
                raise zipfile.BadZipFile(f"Corrupt ZIP member: {bad_member}")
    elif filepath.endswith(".gz"):
        with gzip.open(filepath, "rb") as gz:
            while gz.read(1024 * 1024):
                pass


def _stream_https_to_file(url: str, part_path: str, filename: str, timeout: int = 60, ssl_context=None) -> None:
    """Stream an HTTPS resource with an explicit socket timeout into a temporary file."""
    req = urllib.request.Request(url, headers={"User-Agent": "pmultiqc-ci/1.0"})
    with urllib.request.urlopen(req, timeout=timeout, context=ssl_context) as resp:
        total_header = resp.headers.get("Content-Length")
        total_size = int(total_header) if total_header and total_header.isdigit() else None
        with open(part_path, "wb") as out_f, tqdm(
            total=total_size, unit="B", unit_scale=True, desc=filename
        ) as pbar:
            while True:
                chunk = resp.read(65536)
                if not chunk:
                    break
                out_f.write(chunk)
                pbar.update(len(chunk))


def download_file(url, save_path, max_retries=8, backoff_factor=1.8, cache_dir=None):
    parsed_url = urlparse(url)
    filename = os.path.basename(parsed_url.path)
    local_filepath = os.path.join(save_path, filename)
    part_filepath = f"{local_filepath}.part"
    Path(save_path).mkdir(parents=True, exist_ok=True)

    # Reuse a pre-fetched file from --cache-dir when available and valid.
    if cache_dir:
        cached_file = os.path.join(cache_dir, filename)
        if os.path.isfile(cached_file):
            try:
                _validate_downloaded_file(cached_file)
                shutil.copy2(cached_file, local_filepath)
                print(f"✅ Restored from cache: {filename}")
                return
            except Exception as cache_err:
                print(f"⚠️ Cached file {cached_file} failed validation ({cache_err}); re-downloading...")

    ftp_url = url.replace("https://", "ftp://", 1)
    ftp_parsed = urlparse(ftp_url)
    ftp_host = ftp_parsed.hostname
    ftp_path = ftp_parsed.path
    ftp_available = bool(ftp_host) and ftp_host.startswith("ftp.")

    # -------- Try HTTPS first (more reliable than passive FTP on CI runners) --------
    last_err = None
    for attempt in range(1, max_retries + 1):
        try:
            print(f"[Attempt {attempt}/{max_retries}] Trying HTTPS download: {url}")
            try:
                _stream_https_to_file(url, part_filepath, filename)
            except urllib.error.URLError as ssl_err:
                if isinstance(ssl_err.reason, ssl.SSLError) and "CERTIFICATE_VERIFY_FAILED" in str(
                    ssl_err.reason
                ):
                    print(
                        "⚠️ SSL certificate verification failed; retrying with unverified SSL context for this request..."
                    )
                    unverified_ctx = ssl.create_default_context()
                    unverified_ctx.check_hostname = False
                    unverified_ctx.verify_mode = ssl.CERT_NONE
                    _stream_https_to_file(url, part_filepath, filename, ssl_context=unverified_ctx)
                else:
                    raise

            _validate_downloaded_file(part_filepath)
            os.replace(part_filepath, local_filepath)
            print(f"✅ HTTPS download complete: {filename}")
            return
        except Exception as http_err:
            last_err = http_err
            if os.path.exists(part_filepath):
                os.remove(part_filepath)
            print(f"⚠️ HTTPS attempt {attempt} failed: {http_err}")
            if attempt < max_retries:
                sleep_time = min(30.0, 1.5 * (backoff_factor ** (attempt - 1))) + random.uniform(0, 2)
                print(f"Retrying in {sleep_time:.1f} seconds...")
                time.sleep(sleep_time)

    # -------- FTP fallback for ftp.* hosts --------
    if ftp_available:
        print("HTTPS download failed after maximum retries. Trying FTP fallback...")
        for attempt in range(1, max_retries + 1):
            try:
                print(f"[Attempt {attempt}/{max_retries}] Trying FTP download: {ftp_host}{ftp_path}")
                with FTP(ftp_host, timeout=60) as ftp:
                    ftp.login()
                    total_size = ftp.size(ftp_path)
                    with open(part_filepath, "wb") as f, tqdm(
                        total=total_size, unit="B", unit_scale=True, desc=filename
                    ) as pbar:
                        def callback(data):
                            f.write(data)
                            pbar.update(len(data))

                        ftp.retrbinary(f"RETR {ftp_path}", callback)

                _validate_downloaded_file(part_filepath)
                os.replace(part_filepath, local_filepath)
                print(f"✅ FTP download complete: {filename}")
                return
            except Exception as ftp_err:
                last_err = ftp_err
                if os.path.exists(part_filepath):
                    os.remove(part_filepath)
                print(f"⚠️ FTP attempt {attempt} failed: {ftp_err}")
                if attempt < max_retries:
                    sleep_time = min(60, backoff_factor**attempt) + random.uniform(0, 3)
                    print(f"Retrying in {sleep_time:.1f} seconds...")
                    time.sleep(sleep_time)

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
