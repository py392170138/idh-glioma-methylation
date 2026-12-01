#!/usr/bin/env python3
"""Download the public inputs listed in config/data_sources.tsv.
A file is finalized only when both its byte count and its SHA-256 digest match the manifest."""
import argparse, csv, hashlib, os, sys, time, zipfile
import requests

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", default="all", help="'all' or a substring of the source name")
    ap.add_argument("--max-priority", type=int, default=2)
    a = ap.parse_args()
    print("python", sys.version.split()[0], "requests", requests.__version__)
    failed = 0
    for r in csv.DictReader(open("config/data_sources.tsv"), delimiter="\t"):
        if int(r["priority"]) > a.max_priority or (a.source != "all" and a.source not in r["name"]):
            continue
        path = r["path"]
        os.makedirs(os.path.dirname(path), exist_ok=True)
        if not (os.path.exists(path) and sha256(path) == r["sha256"]):
            tmp = path + ".part"
            for attempt in range(3):          # the Xena hub redirects to a time-limited signed URL; retry on transient failures
                try:
                    with requests.get(r["url"], stream=True, timeout=600) as resp:
                        resp.raise_for_status()
                        with open(tmp, "wb") as f:
                            for chunk in resp.iter_content(1 << 20):
                                f.write(chunk)
                    break
                except requests.RequestException as e:
                    print("attempt", attempt + 1, "failed for", r["name"], "-", type(e).__name__)
                    if attempt == 2:
                        raise
                    time.sleep(10)
            if os.path.getsize(tmp) != int(r["bytes"]) or sha256(tmp) != r["sha256"]:
                print("REJECTED (size or SHA-256 mismatch):", r["name"]); os.remove(tmp); failed += 1; continue
            os.replace(tmp, path)
        if path.endswith(".zip"):
            zipfile.ZipFile(path).extractall(os.path.dirname(path))
        print("OK", r["name"])
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
