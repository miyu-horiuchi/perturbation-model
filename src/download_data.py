"""Download open-source single-cell perturbation datasets (scPerturb, Zenodo).

Usage:
    python src/download_data.py norman           # Norman & Weissman 2019 (236 perts)
    python src/download_data.py replogle_k562    # Replogle 2022 K562 essential (CRISPRi)
    python src/download_data.py replogle_rpe1    # Replogle 2022 RPE1 (CRISPRi)
    python src/download_data.py replogle_gwps    # Replogle 2022 genome-wide (largest, 8.8 GB)
    python src/download_data.py dixit            # Dixit & Regev 2016
    python src/download_data.py papalexi         # Papalexi & Satija 2021 ECCITE-seq RNA
    python src/download_data.py shifrut          # Shifrut & Marson 2018
    python src/download_data.py tian_crispri     # Tian & Kampmann 2021 CRISPRi
    python src/download_data.py tian_crispra     # Tian & Kampmann 2021 CRISPRa
"""
import os
import sys

# scPerturb Zenodo record 7041849 (Peidli et al., Nat Methods 2024)
BASE = "https://zenodo.org/records/7041849/files/{fname}?download=1"
DATASETS = {
    "norman":        "NormanWeissman2019_filtered.h5ad",
    "replogle_k562": "ReplogleWeissman2022_K562_essential.h5ad",
    "replogle_rpe1": "ReplogleWeissman2022_rpe1.h5ad",
    "replogle_gwps": "ReplogleWeissman2022_K562_gwps.h5ad",
    "adamson":       "AdamsonWeissman2016_GSM2406681_10X010.h5ad",
    "dixit":         "DixitRegev2016.h5ad",
    "frangieh":      "FrangiehIzar2021_RNA.h5ad",
    "papalexi":      "PapalexiSatija2021_eccite_RNA.h5ad",
    "shifrut":       "ShifrutMarson2018.h5ad",
    "tian_crispri":  "TianKampmann2021_CRISPRi.h5ad",
    "tian_crispra":  "TianKampmann2021_CRISPRa.h5ad",
}


def download(key: str, outdir: str = "data") -> str:
    import requests

    if key not in DATASETS:
        raise SystemExit(f"unknown dataset '{key}'. options: {list(DATASETS)}")
    fname = DATASETS[key]
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, fname)
    url = BASE.format(fname=fname)

    resume_from = os.path.getsize(path) if os.path.exists(path) else 0
    headers = {"Range": f"bytes={resume_from}-"} if resume_from else {}
    print(f"downloading {fname} (resume from {resume_from} bytes) ...")
    with requests.get(url, stream=True, headers=headers, timeout=60) as r:
        r.raise_for_status()
        mode = "ab" if resume_from else "wb"
        done = resume_from
        with open(path, mode) as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                f.write(chunk)
                done += len(chunk)
                print(f"\r  {done/1e6:8.1f} MB", end="", flush=True)
    print(f"\nsaved -> {path}")
    return path


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    download(sys.argv[1])
