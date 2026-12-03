#!/usr/bin/env python3
"""01_download_external_data.py
Downloads the public external data used by the BCY analysis and writes it under data/. Needs network access.
Published items: inputs of Figures 2-4 and of the Supplementary Tables (external cohorts METABRIC and SCAN-B).
Outputs (data/): metabric/metabric_mrna_selected_genes.tsv, metabric/metabric_mrna_proliferation.tsv,
  scanb/scanb_gse202203_clinical.tsv, scanb/scanb_gse202203_expr_selected_genes.tsv, scanb/scanb_mendeley_clinical.tsv,
  scanb/scanb_mendeley_fpkm_selected_genes.tsv.
Inputs by hand: data/other/mcp_counter_genes.txt (MCP-counter marker list, read by the first and third function).
  data/scanb/_raw/SupplTable1_2023-01-13.xlsx (Mendeley Data 10.17632/yzxtxn4nmd, read by the fourth function, if absent it is
  looked for at data/other/SupplTable1_2023-01-13.xlsx).
Original scripts merged, in order: step_A2a_pull_metabric_expression.py, step_A2c_pull_metabric_proliferation.py,
  step_A3a2_pull_scanb_gse202203.py, step_A3a4_pull_scanb_mendeley.py, step_A3a7_pull_scanb_fpkm_genes.py
Run from the repository root: python3 python/01_download_external_data.py
"""
import os

# ---- step_A2a_pull_metabric_expression.py: METABRIC expression, gene set of the SIA and MCP-counter markers (cBioPortal API) ----------------------------------------
def pull_metabric_expression():
    """step_A2a: pull METABRIC expression for the SIA and MCP-counter gene set from cBioPortal (public API).
    Writes data/metabric/metabric_mrna_selected_genes.tsv (gene x sample, raw log-microarray values).
    Read-only remote GET/POST, no credentials. Idempotent (overwrites the TSV)."""
    import json, urllib.request
    from collections import defaultdict

    BASE = "https://www.cbioportal.org/api"
    PROFILE = "brca_metabric_mrna"          # Illumina HT-12 v3 microarray, CONTINUOUS
    SAMPLELIST = "brca_metabric_mrna"
    OUT = "data/metabric/metabric_mrna_selected_genes.tsv"

    # signature + SIA genes
    SIG_GENES = ["CD8A","CD8B","CD3D","CD3E","CD3G","CD2","MS4A1","GZMA","GZMB","GZMK","PRF1","NKG7",
                 "FOXP3","C1QA","C1QB","C1QC","CD163","CD68","MRC1","MSR1","CSF1R"]
    # + MCP-counter markers (vendored) so MCP-counter deconvolution is computable on METABRIC microarray
    MCP_FILE = "data/other/mcp_counter_genes.txt"
    mcp_syms = []
    with open(MCP_FILE) as fh:
        next(fh)
        for line in fh:
            p = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]
            if p and p[0]:
                mcp_syms.append(p[0])
    GENES = sorted(set(SIG_GENES) | set(mcp_syms))
    print(f"gene set: {len(GENES)} ({len(SIG_GENES)} signature + {len(set(mcp_syms))} MCP markers)")

    def post(url, body):
        req = urllib.request.Request(url, data=json.dumps(body).encode(),
                                     headers={"Content-Type": "application/json",
                                              "Accept": "application/json"})
        try:
            return json.load(urllib.request.urlopen(req, timeout=120))
        except urllib.error.HTTPError as e:
            print("HTTP", e.code, "body:", e.read().decode()[:400]); raise

    # 1. resolve HUGO symbols -> Entrez
    genes = post(BASE + "/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", GENES)
    sym2ez = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes}
    ez2sym = {v: k for k, v in sym2ez.items()}
    print("resolved", len(sym2ez), "of", len(GENES), "genes")
    miss = [g for g in GENES if g not in sym2ez]
    if miss: print("  MISSING:", miss)

    # 2. explicit sample IDs from the mRNA sample list
    sl = json.load(urllib.request.urlopen(BASE + f"/sample-lists/{SAMPLELIST}", timeout=60))
    sample_ids = sl.get("sampleIds", [])
    print("sample-list size:", len(sample_ids))

    # 3. fetch molecular data (entrezGeneIds + sampleIds together in body)
    data = post(BASE + f"/molecular-profiles/{PROFILE}/molecular-data/fetch",
                {"entrezGeneIds": list(sym2ez.values()), "sampleIds": sample_ids})
    print("data points:", len(data))

    # 4. pivot -> gene x sample
    mat, samples = defaultdict(dict), set()
    for d in data:
        g, s, v = ez2sym.get(d["entrezGeneId"]), d["sampleId"], d.get("value")
        if g is None or v is None:
            continue
        mat[g][s] = v
        samples.add(s)
    samples = sorted(samples)
    print("samples with data:", len(samples))

    with open(OUT, "w") as f:
        f.write("gene\t" + "\t".join(samples) + "\n")
        for g in GENES:
            if g in mat:
                f.write(g + "\t" + "\t".join(str(mat[g].get(s, "NA")) for s in samples) + "\n")
    print("wrote", OUT)


# ---- step_A2c_pull_metabric_proliferation.py: METABRIC proliferation genes (cBioPortal API) ----------------------------------------
def pull_metabric_proliferation():
    """Pull the PAM50 proliferation genes for METABRIC from the cBioPortal REST API.

    The REST API is used instead of the bulk archive brca_metabric.tar.gz from the cBioPortal datahub,
    which is not served at the published endpoints. Only eleven genes are needed, so this pulls ~2,500
    values per gene instead of a ~100 MB archive.

    The profile is brca_metabric_mrna, the Illumina HT-12 v3 microarray profile that
    data/metabric/metabric_mrna_selected_genes.tsv also holds, so the proliferation genes are on the
    same scale as CD8A and C1Q. The z-scored profile is not used, because it is standardised over a
    different sample set.

    Gene ids are resolved through the API, not hard-coded: a wrong Entrez id would return
    another gene's expression without a warning.

    The output is a separate file, joined to the immune panel on the METABRIC sample id.

    Run: python3 python/01_download_external_data.py
    """
    import json, urllib.request, urllib.error, hashlib, os, time

    API = "https://www.cbioportal.org/api"
    STUDY = "brca_metabric"
    PROFILE = "brca_metabric_mrna"
    SAMPLE_LIST = "brca_metabric_all"
    OUT = "data/metabric/metabric_mrna_proliferation.tsv"
    PROLIF = ["BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80", "MKI67", "PTTG1",
              "RRM2", "TYMS", "UBE2C"]


    def get(url, tries=3):
        for k in range(tries):
            try:
                with urllib.request.urlopen(url, timeout=120) as r:
                    return json.load(r)
            except urllib.error.HTTPError as e:
                if k == tries - 1:
                    raise
                time.sleep(2)


    # ---- 1. resolve symbols to Entrez ids through the API --------------------------------
    ids = {}
    for g in PROLIF:
        try:
            rec = get(f"{API}/genes/{g}")
            ids[g] = rec["entrezGeneId"]
            print(f"  {g:<7} -> Entrez {rec['entrezGeneId']}  ({rec.get('type','')})")
        except Exception as e:
            print(f"  Warning: {g}: could not resolve ({e})")
    if len(ids) != len(PROLIF):
        raise SystemExit("not every gene resolved, stopping rather than writing a partial score")

    # ---- 2. fetch expression, one gene at a time -----------------------------------------
    data, samples = {}, None
    for g, eid in ids.items():
        rows = get(f"{API}/molecular-profiles/{PROFILE}/molecular-data"
                   f"?sampleListId={SAMPLE_LIST}&entrezGeneId={eid}&projection=SUMMARY")
        vals = {r["sampleId"]: r["value"] for r in rows if r.get("value") is not None}
        data[g] = vals
        if samples is None:
            samples = list(vals.keys())
        print(f"  {g:<7} {len(vals)} samples")

    # genes may cover slightly different sample sets, so use the intersection so every column of the
    # written matrix has a value for every gene, and report what that costs.
    common = set(samples)
    for g in data:
        common &= set(data[g])
    common = sorted(common)
    print(f"\nsamples with all {len(ids)} genes: {len(common)} (of {len(samples)} on the first gene)")

    with open(OUT, "w") as f:
        f.write("gene\t" + "\t".join(common) + "\n")
        for g in PROLIF:
            f.write(g + "\t" + "\t".join(f"{data[g][s]:.4f}" for s in common) + "\n")
    sha = hashlib.sha256(open(OUT, "rb").read()).hexdigest()
    print(f"wrote {OUT}  ({os.path.getsize(OUT)/1e6:.2f} MB)")
    print(f"SHA-256 {sha}")


# ---- step_A3a2_pull_scanb_gse202203.py: SCAN-B GSE202203 clinical table and TPM of selected genes (GEO) ----------------------------------------
def pull_scanb_gse202203():
    """step_A3a2: pull SCAN-B GSE202203 (n=3207, has relapse-free interval) into data/scanb/.
    Supersedes GSE96058 (OS-only, overlapping cohort). Expression = linear TPM (402 MB gz), stream ~120 genes.
    Sample titles S000001.. map to TPM columns."""
    import urllib.request, gzip, io

    MAT = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202203/matrix/"
    SUP = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202203/suppl/"
    EXPR = "GSE202203_TPM_Raw_gene_3207.tsv.gz"
    SMS = ["GSE202203-GPL11154_series_matrix.txt.gz", "GSE202203-GPL18573_series_matrix.txt.gz"]
    OUT = "data/scanb/"
    LIB = "data/other/mcp_counter_genes.txt"

    SIG = ["CD8A","CD8B","CD3D","CD3E","CD3G","CD2","MS4A1","GZMA","GZMB","GZMK","PRF1","NKG7",
           "FOXP3","C1QA","C1QB","C1QC","CD163","CD68","MRC1","MSR1","CSF1R"]
    mcp = []
    with open(LIB) as f:
        next(f)
        for line in f:
            p = [x.strip().strip('"') for x in line.split("\t")]
            if p and p[0]:
                mcp.append(p[0])
    GENES = set(SIG) | set(mcp)

    # ---------- clinical ----------
    FIELDS = ["age at diagnosis","pam50 subtype","er status","her2 status","nhg","clinical groups",
              "relapse free interval days","relapse free interval event",
              "overall survival days","overall survival event","endocrine treated","chemo treated"]
    rows = {}
    for sm in SMS:
        txt = gzip.decompress(urllib.request.urlopen(MAT+sm, timeout=120).read()).decode("utf-8","ignore")
        titles, fld = [], {}
        for line in txt.splitlines():
            c = line.split("\t")
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in c[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in c[1:]]
                name = next((v.split(":",1)[0].strip() for v in vals if ":" in v), None)
                if name:
                    fld[name] = [v.split(":",1)[1].strip() if ":" in v else "NA" for v in vals]
        for i, t in enumerate(titles):
            d = rows.setdefault(t, {})
            for name, vals in fld.items():
                if i < len(vals):
                    d[name] = vals[i]
    with open(OUT+"scanb_gse202203_clinical.tsv", "w") as f:
        f.write("sample\t" + "\t".join(FIELDS) + "\n")
        for sid, d in rows.items():
            f.write(sid + "\t" + "\t".join(str(d.get(x,"NA")) for x in FIELDS) + "\n")
    print("clinical samples:", len(rows))

    # ---------- expression (tab-separated TPM, stream, keep the selected genes) ----------
    gz = gzip.GzipFile(fileobj=urllib.request.urlopen(SUP+EXPR, timeout=900))
    kept = 0
    with open(OUT+"scanb_gse202203_expr_selected_genes.tsv", "w") as out:
        for i, line in enumerate(io.TextIOWrapper(gz, encoding="utf-8")):
            if i == 0:
                hdr = line.rstrip("\n").split("\t")
                out.write("gene\t" + "\t".join(hdr[1:]) + "\n")
                continue
            g = line.split("\t", 1)[0].strip('"')
            if g in GENES:
                out.write(g + "\t" + line.rstrip("\n").split("\t", 1)[1] + "\n")
                kept += 1
    print("genes kept:", kept)


# ---- step_A3a4_pull_scanb_mendeley.py: SCAN-B mature follow-up annotation (Mendeley Data) ----------------------------------------
def pull_scanb_mendeley():
    """Ingest the mature SCAN-B follow-up annotation from Mendeley Data 10.17632/yzxtxn4nmd.

    GEO GSE202203 carries a relapse annotation frozen early in follow-up: in the luminal
    ER+/HER2-negative population it has 70 RFi events at median 2.53 y, while the same patients in the
    same file have 6.21 y of mortality follow-up. The Mendeley deposit accompanies the same paper
    (Staaf et al., npj Breast Cancer 2022), is CC BY 4.0, and carries the mature annotation.

    Writes data/scanb/scanb_mendeley_clinical.tsv, the SCANB.9206 sheet, one row per assay.
    Deduplication to one row per patient is not done here, it belongs to the analysis step, where the
    rule is stated.

    This script only ingests. It fits no model and computes no marker association.
    """
    import hashlib, os, shutil, sys
    import pandas as pd

    ROOT = "."
    RAW = f"{ROOT}/data/scanb/_raw"
    XLSX = f"{RAW}/SupplTable1_2023-01-13.xlsx"
    OUT = f"{ROOT}/data/scanb/scanb_mendeley_clinical.tsv"
    SHA = "0abfbda15ab0e818788589699ba7e91442c38ce95ab5cfadb567a76953a01a92"
    # local copy of the download, so the ingest is reproducible without a re-fetch
    CACHE = ("data/other/SupplTable1_2023-01-13.xlsx")
    URL = ("https://data.mendeley.com/datasets/yzxtxn4nmd  ->  "
           "'Supplementary Data Table 1 - 2023-01-13.xlsx'  (DOI 10.17632/yzxtxn4nmd, CC BY 4.0)")


    def sha256(p):
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""):
                h.update(b)
        return h.hexdigest()


    os.makedirs(RAW, exist_ok=True)
    if not os.path.exists(XLSX):
        if os.path.exists(CACHE):
            shutil.copy2(CACHE, XLSX)
            print(f"  [raw] copied verified download into {RAW}")
        else:
            sys.exit(f"raw file missing. Download manually from:\n  {URL}\nand place at {XLSX}")

    got = sha256(XLSX)
    if got != SHA:
        sys.exit(f"CHECKSUM MISMATCH\n  expected {SHA}\n  got      {got}\nrefusing to ingest")
    print(f"  [ok] sha256 verified: {got}")

    d = pd.read_excel(XLSX, sheet_name="SCANB.9206")
    print(f"  [read] SCANB.9206: {d.shape[0]} rows x {d.shape[1]} columns")

    # the age column name embeds its own legend, so shorten it but keep the meaning discoverable
    agecol = [c for c in d.columns if c.startswith("Age (5-year range")]
    assert len(agecol) == 1, agecol
    d = d.rename(columns={agecol[0]: "Age_5y_bin_upper"})
    print("  [note] age is a 5-YEAR BIN UPPER EDGE (40 means 36-40), not integer age")

    for c in ["RFi_days", "RFi_event", "DRFi_days", "DRFi_event",
              "BCFi_days", "BCFi_event", "OS_days", "OS_event"]:
        assert c in d.columns, f"missing endpoint column {c}"

    d.to_csv(OUT, sep="\t", index=False)
    print(f"  [written] {OUT}  ({os.path.getsize(OUT)/1e6:.1f} MB)")
    print(f"  [patients] {d['Patient'].nunique()}   [cases] {d['Case'].nunique()}"
          f"   [samples] {d['Sample'].nunique()}")
    print(f"  [follow-up cohort] {int(d['Follow.up.cohort'].sum())} assays flagged TRUE")
    print("\n  endpoints present: RFi, DRFi, BCFi, OS   |   stage inputs: pT, LN, LN.spec, NHG")
    print(f"  source: {URL}")


# ---- step_A3a7_pull_scanb_fpkm_genes.py: SCAN-B FPKM of selected genes, streamed from the 2.4 GB Mendeley matrix ----------------------------------------
def pull_scanb_fpkm_genes():
    """Stream the 2.4 GB SCAN-B FPKM gene matrix and keep only the selected genes.

    This gives the full 4,323-patient SCAN-B cohort, instead of the 3,207 samples with GEO TPM.

    SOURCE: Mendeley Data 10.17632/yzxtxn4nmd, file SCANB.9206.genematrix_noNeg.txt (2,386.8 MB,
    sha256 3ee8c08238adb0dec14f846e7058f83d034235b11a0c158557b0315b20ed6032). FPKM, GENCODE v27,
    9,206 assay columns keyed on the same GEX.assay strings as the clinical table.

    Gene ids are resolved through an API, not hard-coded: a wrong Ensembl id returns a different gene
    without a warning. Each symbol is resolved and then checked to map back to the symbol that was asked for,
    any mismatch aborts before the download.

    Rows are matched on the unversioned ENSG prefix, because the matrix carries versions
    (ENSG00000153563.15).

    Writes: data/scanb/scanb_mendeley_fpkm_selected_genes.tsv  (genes x assays)
    """
    import sys, os, csv, json, urllib.request, hashlib

    ROOT = "."
    OUT = f"{ROOT}/data/scanb/scanb_mendeley_fpkm_selected_genes.tsv"
    URL = ("https://data.mendeley.com/public-files/datasets/yzxtxn4nmd/files/"
           "29d59830-01a6-49aa-82aa-8312ae669863/file_downloaded")

    SIA_GENES = ["CD8A", "C1QA", "C1QB", "C1QC"]
    MAC_GENES = ["CD68", "CD163"]
    PROLIF = ["BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80",
              "MKI67", "PTTG1", "RRM2", "TYMS", "UBE2C"]
    WANT = SIA_GENES + MAC_GENES + PROLIF


    def resolve(sym):
        """symbol -> Ensembl gene id, then verify the id maps back to the same symbol."""
        u = f"https://rest.ensembl.org/xrefs/symbol/homo_sapiens/{sym}?content-type=application/json"
        with urllib.request.urlopen(u, timeout=60) as r:
            hits = json.load(r)
        ids = [h["id"] for h in hits if h.get("id", "").startswith("ENSG")]
        if not ids:
            sys.exit(f"could not resolve {sym}")
        gid = ids[0]
        u2 = f"https://rest.ensembl.org/lookup/id/{gid}?content-type=application/json"
        with urllib.request.urlopen(u2, timeout=60) as r:
            back = json.load(r).get("display_name", "")
        if back.upper() != sym.upper():
            sys.exit(f"ID CHECK FAILED: {sym} -> {gid} -> '{back}'. Refusing to proceed.")
        return gid


    print("resolving gene ids through the Ensembl REST API, with a round-trip check...")
    ID2SYM = {}
    for s in WANT:
        g = resolve(s)
        ID2SYM[g] = s
        print(f"  {s:<7} -> {g}  (verified)")
    assert len(ID2SYM) == len(WANT), "duplicate id resolved for two symbols"
    print(f"all {len(WANT)} genes resolved and verified\n")

    print(f"streaming {URL.split('/')[-2]} ...")
    h = hashlib.sha256()
    found, header, rows = {}, None, 0
    req = urllib.request.Request(URL, headers={"User-Agent": "curl/8"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        buf = b""
        for chunk in iter(lambda: resp.read(1 << 22), b""):
            h.update(chunk)
            buf += chunk
            *lines, buf = buf.split(b"\n")
            for raw in lines:
                if header is None:
                    header = raw.decode("utf8").rstrip("\r").split("\t")
                    print(f"  header: {len(header)} fields (1 gene column + "
                          f"{len(header)-1} assays)")
                    continue
                rows += 1
                i = raw.find(b"\t")
                if i < 0:
                    continue
                gid = raw[:i].decode("utf8").split(".")[0]
                if gid in ID2SYM:
                    found[ID2SYM[gid]] = raw.decode("utf8").rstrip("\r").split("\t")[1:]
                    print(f"  [{len(found):>2}/{len(WANT)}] {ID2SYM[gid]} at row {rows}")
                if rows % 5000 == 0:
                    print(f"    ... {rows} genes scanned, {len(found)} found", flush=True)

    print(f"\nscanned {rows} genes, sha256 of the stream: {h.hexdigest()}")
    missing = [g for g in WANT if g not in found]
    if missing:
        sys.exit(f"Not found in the matrix: {missing}")

    cols = header[1:] if len(header) == len(next(iter(found.values()))) + 1 else header
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene"] + cols)
        for g in WANT:
            w.writerow([g] + found[g])
    print(f"wrote {OUT}  ({os.path.getsize(OUT)/1e6:.1f} MB, {len(WANT)} genes x {len(cols)} assays)")


def main():
    # the folders the functions write into (added when the five scripts were merged)
    for d in ("data/metabric", "data/scanb", "data/other"):
        os.makedirs(d, exist_ok=True)
    pull_metabric_expression()
    pull_metabric_proliferation()
    pull_scanb_gse202203()
    pull_scanb_mendeley()
    pull_scanb_fpkm_genes()


if __name__ == "__main__":
    main()
