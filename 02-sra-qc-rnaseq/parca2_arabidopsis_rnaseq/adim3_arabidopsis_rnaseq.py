"""
Parça 2: Arabidopsis thaliana (PRJNA1418118) uçtan uca RNA-seq (transkriptom) analizi.
İş akışı:
  1. TAIR10 referans transkriptom indeksleme (salmon index)
  2. NCBI SRA'dan 4 RNA-seq örneği indirme (2 WT + 2 gasa3 mutant, 24 günlük yapraklar)
  3. fastp ile kalite kontrolü ve temizleme
  4. salmon quant ile transkriptom sayımı (TPM)
  5. Gen düzeyinde özet, WT vs Mutant karşılaştırması, Excel + grafik
"""
import gzip
import json
import re
import shutil
import subprocess
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJE = Path(__file__).resolve().parent.parent
PARCA2 = Path(__file__).resolve().parent


def arac_bul(ad: str, yerel_yol: Path) -> str:
    """Önce proje içi tools/ klasörüne, yoksa sistem PATH'ine bakar."""
    if yerel_yol.exists():
        return str(yerel_yol)
    return shutil.which(ad) or ad


FASTQ_DUMP = arac_bul("fastq-dump", PROJE / "tools/sratoolkit.3.4.1-ubuntu64/bin/fastq-dump")
FASTP = arac_bul("fastp", PROJE / "tools/fastp")
SALMON = arac_bul("salmon", PROJE / "tools/salmon-latest_linux_x86_64/bin/salmon")

CDNA_FA = PARCA2 / "referans/Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz"
SALMON_IDX = PARCA2 / "referans/tair10_salmon_index"
HAM_KLASOR = PARCA2 / "ham_fastq"
TEMIZ_KLASOR = PARCA2 / "temiz_fastq"
QC_KLASOR = PARCA2 / "qc_rapor"
QUANT_KLASOR = PARCA2 / "salmon_quant"
for k in (HAM_KLASOR, TEMIZ_KLASOR, QC_KLASOR, QUANT_KLASOR):
    k.mkdir(parents=True, exist_ok=True)

# PRJNA1418118: 24 günlük Arabidopsis thaliana yaprakları (tek uçlu / SINGLE RNA-Seq)
ORNEKLER = [
    ("SRR37083185", "WT", "WT_Rep1"),
    ("SRR37083184", "WT", "WT_Rep2"),
    ("SRR37083181", "Mutant", "Mutant_Rep1"),
    ("SRR37083180", "Mutant", "Mutant_Rep2"),
]
OKUMA_SAYISI = 200_000


def calistir(komut: list, aciklama: str):
    print(f"\n>>> {aciklama}")
    t0 = time.time()
    subprocess.run([str(x) for x in komut], check=True)
    print(f"    Tamamlandı ({time.time() - t0:.1f} sn)")


def transkript_gen_haritasi(fa_gz: Path) -> pd.DataFrame:
    """Ensembl cDNA FASTA başlıklarından transkript -> gen ID, sembol ve açıklama çıkar."""
    satirlar = []
    with gzip.open(fa_gz, "rt", encoding="utf-8") as f:
        for satir in f:
            if not satir.startswith(">"):
                continue
            parcalar = satir[1:].strip().split()
            tx_id = parcalar[0]
            gene_m = re.search(r"gene:(\S+)", satir)
            sym_m = re.search(r"gene_symbol:(\S+)", satir)
            desc_m = re.search(r"description:(.+?)(?:\s+\[|$)", satir)
            gene_id = gene_m.group(1) if gene_m else tx_id.split(".")[0]
            satirlar.append({
                "Name": tx_id,
                "Gen_ID": gene_id,
                "Sembol": sym_m.group(1) if sym_m else gene_id,
                "Aciklama": desc_m.group(1).strip() if desc_m else "",
            })
    return pd.DataFrame(satirlar)


def main():
    # 1) Salmon referans indeksi
    if not (SALMON_IDX / "pos.bin").exists():
        calistir(
            [SALMON, "index", "-t", CDNA_FA, "-i", SALMON_IDX, "-p", "6"],
            "Arabidopsis TAIR10 transkriptom indeksi oluşturuluyor (salmon index)...",
        )
    else:
        print("\n>>> Salmon indeksi zaten hazır.")

    qc_satirlari = []
    tpm_tablolari = {}

    for srr, grup, ad in ORNEKLER:
        ham = HAM_KLASOR / f"{srr}.fastq"
        temiz = TEMIZ_KLASOR / f"{srr}.clean.fastq.gz"
        html = QC_KLASOR / f"{srr}_fastp.html"
        js = QC_KLASOR / f"{srr}_fastp.json"
        qdir = QUANT_KLASOR / ad

        # 2) SRA'dan indir (önbellek)
        if not ham.exists():
            calistir(
                [FASTQ_DUMP, "-X", str(OKUMA_SAYISI), "-O", HAM_KLASOR, srr],
                f"{ad} ({srr}) SRA'dan indiriliyor ({OKUMA_SAYISI:,} okuma)...",
            )

        # 3) fastp kalite kontrolü ve temizleme
        if not temiz.exists():
            calistir(
                [
                    FASTP, "-i", ham, "-o", temiz,
                    "--html", html, "--json", js,
                    "--report_title", f"Arabidopsis {ad} ({srr}) - fastp QC",
                    "--thread", "4",
                ],
                f"{ad} ({srr}) fastp kalite kontrolü...",
            )

        # 4) salmon quant (tek uçlu RNA-seq)
        if not (qdir / "quant.sf").exists():
            calistir(
                [
                    SALMON, "quant", "-i", SALMON_IDX, "-l", "A",
                    "-r", temiz, "-o", qdir, "-p", "6", "--validateMappings",
                ],
                f"{ad} ({srr}) transkriptom sayımı (salmon quant)...",
            )

        # QC + eşleme oranı topla
        jv = json.loads(js.read_text(encoding="utf-8"))
        once = jv["summary"]["before_filtering"]
        sonra = jv["summary"]["after_filtering"]
        meta = json.loads((qdir / "aux_info/meta_info.json").read_text(encoding="utf-8"))
        esleme = round(meta.get("percent_mapped", 0.0), 2)

        qc_satirlari.append({
            "SRR": srr, "Örnek": ad, "Grup": grup,
            "Ham Okuma": once["total_reads"],
            "Temiz Okuma": sonra["total_reads"],
            "Geçen (%)": round(100 * sonra["total_reads"] / once["total_reads"], 2),
            "Temiz Q30 (%)": round(100 * sonra["q30_rate"], 2),
            "Temiz GC (%)": round(100 * sonra["gc_content"], 2),
            "Salmon Eşleme (%)": esleme,
        })

        qdf = pd.read_csv(qdir / "quant.sf", sep="\t")[["Name", "TPM"]]
        tpm_tablolari[ad] = qdf.set_index("Name")["TPM"]

    # 5) Transkriptleri gen düzeyinde topla (aynı genin izoform TPM'leri toplanır)
    harita = transkript_gen_haritasi(CDNA_FA)
    tpm_df = pd.DataFrame(tpm_tablolari).reset_index()
    birlesik = harita.merge(tpm_df, on="Name", how="inner")

    ornek_adlari = [x[2] for x in ORNEKLER]
    gen_tpm = (birlesik.groupby(["Gen_ID", "Sembol", "Aciklama"], as_index=False)[ornek_adlari].sum())
    gen_tpm["WT_ort_TPM"] = gen_tpm[["WT_Rep1", "WT_Rep2"]].mean(axis=1)
    gen_tpm["Mutant_ort_TPM"] = gen_tpm[["Mutant_Rep1", "Mutant_Rep2"]].mean(axis=1)
    gen_tpm["log2FC (Mutant/WT)"] = np.log2((gen_tpm["Mutant_ort_TPM"] + 1.0) / (gen_tpm["WT_ort_TPM"] + 1.0))

    en_yuksek = gen_tpm.sort_values("WT_ort_TPM", ascending=False).head(30).round(2)
    degisen = gen_tpm[(gen_tpm["WT_ort_TPM"] >= 20) | (gen_tpm["Mutant_ort_TPM"] >= 20)].copy()
    degisen["mutlak_log2FC"] = degisen["log2FC (Mutant/WT)"].abs()
    en_degisen = degisen.sort_values("mutlak_log2FC", ascending=False).head(30).drop(columns="mutlak_log2FC").round(2)

    qc_df = pd.DataFrame(qc_satirlari)
    xlsx_yolu = PARCA2 / "arabidopsis_rnaseq_sonuc.xlsx"
    with pd.ExcelWriter(xlsx_yolu, engine="openpyxl") as yaz:
        qc_df.to_excel(yaz, sheet_name="QC ve Eşleme Özeti", index=False)
        en_yuksek.to_excel(yaz, sheet_name="En Aktif 30 Gen (WT)", index=False)
        en_degisen.to_excel(yaz, sheet_name="WT vs Mutant Değişim", index=False)

    # 6) 2 panelli özet grafik
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    top15 = gen_tpm.sort_values("WT_ort_TPM", ascending=False).head(15).iloc[::-1]
    ax1.barh(top15["Sembol"], top15["WT_ort_TPM"], color="#4f81bd", alpha=0.85)
    ax1.set_xlabel("Ortalama İfade (TPM)")
    ax1.set_title("Arabidopsis Yaprak (WT) — En Aktif 15 Gen")
    ax1.grid(axis="x", alpha=0.3)

    aktif = gen_tpm[(gen_tpm["WT_ort_TPM"] >= 5) | (gen_tpm["Mutant_ort_TPM"] >= 5)]
    x = np.log2(aktif["WT_ort_TPM"] + 1)
    y = np.log2(aktif["Mutant_ort_TPM"] + 1)
    farkli = aktif["log2FC (Mutant/WT)"].abs() >= 1.5
    ax2.scatter(x[~farkli], y[~farkli], s=10, alpha=0.35, color="grey", label="|log2FC| < 1.5")
    ax2.scatter(x[farkli], y[farkli], s=22, alpha=0.85, color="#c0504d", label="|log2FC| ≥ 1.5")
    lim = max(x.max(), y.max()) + 0.5
    ax2.plot([0, lim], [0, lim], "--", color="black", lw=0.8)
    ax2.set_xlabel("WT İfade — log2(TPM + 1)")
    ax2.set_ylabel("gasa3 Mutant İfade — log2(TPM + 1)")
    ax2.set_title("WT vs gasa3 Mutant Transkriptom Karşılaştırması")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)

    fig.suptitle("Parça 2: Arabidopsis thaliana RNA-seq (PRJNA1418118, salmon quant)", fontsize=12)
    fig.tight_layout()
    png_yolu = PARCA2 / "arabidopsis_rnaseq_grafik.png"
    fig.savefig(png_yolu, dpi=200)

    print("\n=== PARÇA 2 QC VE SALMON EŞLEME ÖZETİ ===")
    print(qc_df.to_string(index=False))
    print("\n=== WT YAPRAKTA EN AKTİF 10 GEN ===")
    print(en_yuksek[["Gen_ID", "Sembol", "WT_ort_TPM", "Mutant_ort_TPM", "log2FC (Mutant/WT)"]].head(10).to_string(index=False))
    print(f"\nKaydedildi: {xlsx_yolu}")
    print(f"Kaydedildi: {png_yolu}")


if __name__ == "__main__":
    main()
