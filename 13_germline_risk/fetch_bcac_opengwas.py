#!/usr/bin/env python3
"""Fetch the three BCAC breast arms from IEU OpenGWAS. The two the claim rests on. Part of the SCARLET analysis code (13_germline_risk). Paths are placeholders; see the repository README."""
import json
import os
import sys
import urllib.parse
import urllib.request

ROOT = "/path/to/scarlet"
DEST = f"{ROOT}/analysis/layer5_gwas/sldsc/sumstats_opengwas"
WANT = {"ieu-a-1126": "A_breast_overall_BCAC_combined",
        "ieu-a-1127": "A_breast_ERpos_BCAC_combined",
        "ieu-a-1128": "A_breast_ERneg_BCAC_combined"}


def token():
    p = f"{ROOT}/.env"
    if not os.path.exists(p):
        sys.exit("no .env; OPENGWAS_JWT must be set there (mode 600, gitignored)")
    for line in open(p):
        if line.startswith("OPENGWAS_JWT="):
            return line.rstrip("\n").split("=", 1)[1]
    sys.exit("OPENGWAS_JWT not in .env")


def main():
    tok = token()
    os.makedirs(DEST, exist_ok=True)
    q = "&".join("id=" + urllib.parse.quote(i) for i in WANT)
    req = urllib.request.Request(
        f"https://api.opengwas.io/api/gwasinfo/files?{q}", method="POST", data=b"",
        headers={"Authorization": f"Bearer {tok}", "accept": "application/json"})
    res = json.load(urllib.request.urlopen(req, timeout=180))

    missing = [i for i in WANT if i not in res]
    if missing:
        sys.exit(f"no access to {missing}; the token may lack permission or the ids have moved")

    for gid, label in WANT.items():
        url = next((u for u in res[gid] if u.split("?")[0].endswith(".vcf.gz")), None)
        if not url:
            print(f"  {gid}: no .vcf.gz among {len(res[gid])} files, skipped")
            continue
        out = f"{DEST}/{label}_{gid}.vcf.gz"
        if os.path.exists(out) and os.path.getsize(out) > 1_000_000:
            print(f"  have   {label}  {os.path.getsize(out)/1048576:.0f} MB")
            continue
        print(f"  fetch  {label} ({gid})", flush=True)
        urllib.request.urlretrieve(url, out + ".part")
        os.rename(out + ".part", out)
        print(f"         {os.path.getsize(out)/1048576:.0f} MB", flush=True)

    print()
    for f in sorted(os.listdir(DEST)):
        print(f"    {f:<52} {os.path.getsize(f'{DEST}/{f}')/1048576:.0f} MB")


if __name__ == "__main__":
    sys.exit(main())
