#!/usr/bin/env bash
set -euo pipefail

# Resilient file downloader for CI test datasets (especially EBI/PRIDE mirrors).
#
# Environment variables:
#   INPUT_URLS            Newline-separated list of URLs to download (required)
#   CACHE_DIR             Destination directory for validated files (required)
#   INPUT_FILENAME        Optional explicit filename when downloading a single URL
#   INPUT_INSECURE        "true" to pass --insecure to curl (default: "false")
#   INPUT_MAX_ATTEMPTS    Outer retry attempts per URL (default: 6)
#   FETCH_MAX_JITTER_SECS Random initial jitter in seconds before first request (default: 8)

urls_raw="${INPUT_URLS:?INPUT_URLS is required}"
cache_dir="${CACHE_DIR:?CACHE_DIR is required}"
explicit_filename="${INPUT_FILENAME:-}"
insecure="${INPUT_INSECURE:-false}"
max_attempts="${INPUT_MAX_ATTEMPTS:-6}"
max_jitter="${FETCH_MAX_JITTER_SECS:-8}"

mkdir -p "$cache_dir"

# Parse non-empty, non-comment URLs.
urls=()
while IFS= read -r line; do
  line="$(printf '%s' "$line" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')"
  if [[ -z "$line" || "$line" == \#* ]]; then
    continue
  fi
  urls+=("$line")
done <<< "$urls_raw"

if [[ ${#urls[@]} -eq 0 ]]; then
  echo "Error: no URLs provided to fetch_files.sh" >&2
  exit 1
fi

if [[ -n "$explicit_filename" && ${#urls[@]} -gt 1 ]]; then
  echo "Error: INPUT_FILENAME can only be set when downloading a single URL" >&2
  exit 1
fi

# Spread out cold-cache bursts when many CI jobs start simultaneously.
if [[ "$max_jitter" =~ ^[0-9]+$ && "$max_jitter" -gt 0 ]]; then
  jitter=$(( RANDOM % (max_jitter + 1) ))
  if [[ "$jitter" -gt 0 ]]; then
    echo "Applying ${jitter}s startup jitter before downloading ${#urls[@]} file(s)..."
    sleep "$jitter"
  fi
fi

validate_file() {
  local filepath="$1"
  local expected_name="${2:-$filepath}"
  if [[ ! -s "$filepath" ]]; then
    echo "Validation failed: $filepath is empty or missing" >&2
    return 1
  fi
  case "$expected_name" in
    *.zip)
      unzip -tq "$filepath" >/dev/null
      ;;
    *.gz)
      gzip -t "$filepath"
      ;;
  esac
}

run_curl() {
  local url="$1"
  local out_file="$2"
  local resume="$3"
  local -a args=(
    --fail
    --silent
    --show-error
    --location
    --connect-timeout 20
    --max-time 600
    --speed-limit 1024
    --speed-time 60
    --retry 5
    --retry-all-errors
    --retry-connrefused
    --retry-delay 2
    --output "$out_file"
  )
  if [[ "$url" == http://* || "$url" == https://* ]]; then
    args+=(--http1.1)
  elif [[ "$url" == ftp://* ]]; then
    args+=(--ftp-pasv)
  fi
  if [[ "$insecure" == "true" ]]; then
    args+=(--insecure)
  fi
  if [[ "$resume" == "true" && -s "$out_file" ]]; then
    args+=(-C -)
  fi
  curl "${args[@]}" "$url"
}

download_one() {
  local url="$1"
  local fname="$2"
  local target="$cache_dir/$fname"
  local part_file="$target.part"

  if [[ -f "$target" ]] && validate_file "$target" "$fname"; then
    echo "Already present and valid: $fname"
    return 0
  fi

  local attempt=1
  local resume="false"
  while [[ "$attempt" -le "$max_attempts" ]]; do
    echo "[Attempt ${attempt}/${max_attempts}] Downloading ${fname} from ${url}"
    local rc=0
    run_curl "$url" "$part_file" "$resume" || rc=$?

    if [[ "$rc" -eq 0 ]]; then
      if validate_file "$part_file" "$fname"; then
        mv -f "$part_file" "$target"
        echo "Verified and saved: $fname ($(stat -c%s "$target" 2>/dev/null || stat -f%z "$target") bytes)"
        return 0
      fi
      echo "Downloaded file failed integrity check; discarding partial file." >&2
      rm -f "$part_file"
      resume="false"
    else
      echo "HTTPS/primary download failed for ${fname} (curl exit ${rc})." >&2
      # Only resume on mid-stream truncation/timeout; discard on range or server errors.
      if [[ "$rc" -eq 18 || "$rc" -eq 28 || "$rc" -eq 56 ]]; then
        resume="true"
      else
        rm -f "$part_file"
        resume="false"
      fi

      # On PRIDE/EBI FTP hosts, try FTP protocol fallback before sleeping.
      if [[ "$url" == https://ftp.* ]]; then
        local ftp_url="ftp://${url#https://}"
        echo "[Attempt ${attempt}/${max_attempts}] Trying FTP fallback: ${ftp_url}"
        rm -f "$part_file"
        local ftp_rc=0
        run_curl "$ftp_url" "$part_file" "false" || ftp_rc=$?
        if [[ "$ftp_rc" -eq 0 ]] && validate_file "$part_file" "$fname"; then
          mv -f "$part_file" "$target"
          echo "Verified and saved via FTP fallback: $fname"
          return 0
        fi
        rm -f "$part_file"
        resume="false"
      fi
    fi

    if [[ "$attempt" -lt "$max_attempts" ]]; then
      local delay=$(( 5 * (1 << (attempt - 1)) ))
      if [[ "$delay" -gt 60 ]]; then
        delay=60
      fi
      delay=$(( delay + (RANDOM % 5) ))
      echo "Retrying ${fname} in ${delay}s..." >&2
      sleep "$delay"
    fi
    attempt=$(( attempt + 1 ))
  done

  rm -f "$part_file"
  echo "Failed to download ${fname} from ${url} after ${max_attempts} attempts." >&2
  return 1
}

for url in "${urls[@]}"; do
  if [[ -n "$explicit_filename" ]]; then
    fname="$explicit_filename"
  else
    no_query="${url%%\?*}"
    fname="${no_query##*/}"
  fi
  if ! download_one "$url" "$fname"; then
    # Never leave a partial directory for actions/cache to save.
    rm -rf "$cache_dir"
    exit 1
  fi
done
