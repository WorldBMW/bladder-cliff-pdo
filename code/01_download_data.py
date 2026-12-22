"""
01_download_data.py
Download public datasets listed in config/download_manifest.json (method == "direct").
Bioc-fetched datasets (DepMap/GDSC/TCGA/IMvigor210) are handled by 01b_download_bioc.R.

Features: HTTP resume (Range), retries, completeness check by Content-Length, skip-if-done,
progress + persistent log to logs/download.log.

Usage:
    python scripts/01_download_data.py                 # download all direct files
    python scripts/01_download_data.py --only GSE103990 GSE280749
"""
import argparse, json, os, sys, time, logging, shutil, tempfile
from pathlib import Path

import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent
MANIFEST = PROJECT_ROOT / "config" / "download_manifest.json"
LOG_DIR = PROJECT_ROOT / "logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[
        logging.FileHandler(LOG_DIR / "download.log", encoding="utf-8"),
        logging.StreamHandler(sys.stdout),
    ],
)
log = logging.getLogger("download")

UA = ("Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/120 Safari/537.36")
CHUNK = 1024 * 256
MAX_RETRY = 40           # flaky NCBI links drop ~every 50MB; resume handles it, just need many attempts
TIMEOUT = 120


def remote_size(url):
    """Return expected Content-Length (int) or None."""
    try:
        r = requests.head(url, headers={"User-Agent": UA}, timeout=30, allow_redirects=True)
        cl = r.headers.get("Content-Length")
        if cl:
            return int(cl)
    except Exception as e:
        log.warning("HEAD failed for %s: %s", url, e)
    return None


def is_complete(path, expected):
    if not path.exists():
        return False
    if expected is None:
        # cannot verify; assume complete only if non-empty and older than a stale threshold
        return path.stat().st_size > 0
    return path.stat().st_size >= expected


# ---------- post-download integrity verification ----------
# Size-only checks let corrupted (e.g. resume-corrupted) downloads pass. For
# compressed/archive files we actually decompress/parse them; nested archives
# inside a .tar are extracted to a temp file and verified recursively.
def _verify_gzip_read(path):
    import gzip
    with gzip.open(path, "rb") as f:
        while f.read(1 << 20):
            pass
    return True


def _verify_tar(path, mode, depth=0):
    import tarfile
    with tarfile.open(path, mode) as t:
        for m in t.getmembers():
            if not m.isfile():
                continue
            low = m.name.lower()
            if depth < 2 and low.endswith((".tar.gz", ".tgz", ".tar", ".gz", ".zip")):
                fobj = t.extractfile(m)
                if fobj is None:
                    continue
                if low.endswith(".tar.gz"):
                    suf = ".tar.gz"
                elif low.endswith(".tgz"):
                    suf = ".tgz"
                else:
                    suf = os.path.splitext(low)[-1] or ".bin"
                fd, tmp = tempfile.mkstemp(suffix=suf)
                os.close(fd)
                try:
                    with open(tmp, "wb") as out:
                        shutil.copyfileobj(fobj, out)
                    if not integrity_ok(tmp):
                        return False
                finally:
                    try:
                        os.unlink(tmp)
                    except OSError:
                        pass
    return True


def integrity_ok(path):
    """True if file is a valid archive/compressed file (or format unverifiable)."""
    path = Path(path)
    low = path.name.lower()
    try:
        if low.endswith((".tar.gz", ".tgz")):
            return _verify_tar(path, "r:gz")
        if low.endswith(".tar"):
            return _verify_tar(path, "r:")
        if low.endswith(".gz"):
            return _verify_gzip_read(path)
        if low.endswith(".zip"):
            import zipfile
            with zipfile.ZipFile(path) as z:
                return z.testzip() is None
    except Exception as e:
        log.warning("Integrity FAIL %s: %s", path.name, e)
        return False
    return True  # format we don't verify -> assume ok


def download_one(url, dest, expected):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if is_complete(dest, expected):
        if integrity_ok(dest):
            log.info("SKIP (complete + verified) %s -> %s (%s bytes)", url, dest.relative_to(PROJECT_ROOT), dest.stat().st_size)
            return True
        log.warning("Existing %s failed integrity check; re-downloading fresh.", dest.name)
        dest.unlink(missing_ok=True)
        stale = dest.with_suffix(dest.suffix + ".part")
        if stale.exists():
            stale.unlink()
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, MAX_RETRY + 1):
        try:
            have = tmp.stat().st_size if tmp.exists() else 0
            headers = {"User-Agent": UA}
            if have > 0:
                headers["Range"] = f"bytes={have}-"
            with requests.get(url, headers=headers, stream=True, timeout=TIMEOUT, allow_redirects=True) as r:
                if r.status_code == 416:
                    # range not satisfiable -> file already fully fetched
                    tmp.rename(dest)
                    log.info("DONE %s", dest.relative_to(PROJECT_ROOT))
                    return True
                r.raise_for_status()
                total = None
                cl = r.headers.get("Content-Length")
                if cl:
                    total = int(cl) + have
                mode = "ab" if (have > 0 and r.status_code == 206) else "wb"
                if mode == "wb":
                    have = 0
                last = time.time()
                with open(tmp, mode) as f:
                    for chunk in r.iter_content(chunk_size=CHUNK):
                        if not chunk:
                            continue
                        f.write(chunk)
                        have += len(chunk)
                        now = time.time()
                        if now - last > 5:
                            pct = f"{100*have/total:.1f}%" if total else f"{have/1e6:.1f}MB"
                            log.info("  ... %s : %s", dest.name, pct)
                            last = now
            if is_complete(tmp, expected):
                tmp.rename(dest)
                if integrity_ok(dest):
                    log.info("DONE + verified %s (%s bytes)", dest.relative_to(PROJECT_ROOT), dest.stat().st_size)
                    return True
                log.error("Integrity FAIL for %s (size matched but content corrupt); discarding & re-downloading fresh.", dest.name)
                dest.unlink(missing_ok=True)
                if tmp.exists():
                    tmp.unlink()
            else:
                log.warning("Attempt %d: size mismatch for %s (have %s, expected %s)", attempt, dest.name, tmp.stat().st_size, expected)
        except Exception as e:
            log.warning("Attempt %d failed for %s: %s", attempt, url, e)
            time.sleep(3 * attempt)
    log.error("FAILED after %d attempts: %s", MAX_RETRY, url)
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", help="dataset names to download (default: all direct)")
    args = ap.parse_args()

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    datasets = manifest["datasets"]
    if args.only:
        datasets = [d for d in datasets if d["name"] in args.only]

    total = ok = 0
    for ds in datasets:
        if ds.get("method") != "direct":
            log.info("[%s] method=%s -> handled by R script, skip.", ds["name"], ds.get("method"))
            continue
        log.info("===== Dataset: %s =====", ds["name"])
        for f in ds.get("files", []):
            total += 1
            dest = PROJECT_ROOT / f["dest"]
            expected = remote_size(f["url"])
            if download_one(f["url"], dest, expected):
                ok += 1
    log.info("===== SUMMARY: %d/%d files downloaded successfully =====", ok, total)
    sys.exit(0 if ok == total else 2)


if __name__ == "__main__":
    main()
