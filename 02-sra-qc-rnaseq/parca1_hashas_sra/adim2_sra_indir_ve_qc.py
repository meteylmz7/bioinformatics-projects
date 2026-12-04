"""
Parça 1 - Adım 2 & 3:
NCBI SRA'dan Ofis 1 (SRR36641164) ve Ofis NP (SRR36641182) kapsül ham okumalarını
sra-tools (fastq-dump) ile indirir, fastp ile kalite kontrolü ve temizleme yapar,
önce/sonra karşılaştırma tablosu üretir.
"""
import json
import shutil
import subprocess
import time
from pathlib import Path

import pandas as pd

PROJE = Path(__file__).resolve().parent.parent
PARCA1 = Path(__file__).resolve().parent


def arac_bul(ad: str, yerel_yol: Path) -> str:
    """Önce proje içi tools/ klasörüne, yoksa sistem PATH'ine bakar."""
    if yerel_yol.exists():
        return str(yerel_yol)
    return shutil.which(ad) or ad


FASTQ_DUMP = arac_bul("fastq-dump", PROJE / "tools/sratoolkit.3.4.1-ubuntu64/bin/fastq-dump")
FASTP = arac_bul("fastp", PROJE / "tools/fastp")

HAM_KLASOR = PARCA1 / "ham_fastq"
TEMIZ_KLASOR = PARCA1 / "temiz_fastq"
QC_KLASOR = PARCA1 / "qc_rapor"
for k in (HAM_KLASOR, TEMIZ_KLASOR, QC_KLASOR):
    k.mkdir(parents=True, exist_ok=True)

# İndirilecek hedef kapsül kayıtları ve okuma çifti sayısı
ORNEKLER = [
    ("SRR36641164", "Ofis 1 (Morfin) - Kapsül"),
    ("SRR36641182", "Ofis NP (Noskapin) - Kapsül"),
]
OKUMA_SAYISI = 100_000   # her örnekten 100.000 okuma çifti (= 200.000 tekil okuma)


def calistir(komut: list[str], aciklama: str):
    print(f"\n>>> {aciklama}")
    print("    Komut:", " ".join(str(x) for x in komut))
    t0 = time.time()
    res = subprocess.run([str(x) for x in komut], check=True)
    print(f"    Tamamlandı ({time.time() - t0:.1f} sn)")
    return res


def main():
    ozet_satirlari = []

    for srr, etiket in ORNEKLER:
        r1 = HAM_KLASOR / f"{srr}_1.fastq"
        r2 = HAM_KLASOR / f"{srr}_2.fastq"

        # 1) SRA'dan ham FASTQ indir (önbellek: zaten varsa tekrar indirme)
        if not (r1.exists() and r2.exists()):
            calistir(
                [FASTQ_DUMP, "--split-files", "-X", str(OKUMA_SAYISI), "-O", HAM_KLASOR, srr],
                f"{etiket} ({srr}) SRA'dan indiriliyor ({OKUMA_SAYISI:,} okuma çifti)...",
            )
        else:
            print(f"\n>>> {srr} zaten indirilmiş, önbellek kullanılıyor.")

        # 2) fastp ile kalite kontrolü + adaptör/düşük kalite temizleme
        temiz_r1 = TEMIZ_KLASOR / f"{srr}_1.clean.fastq.gz"
        temiz_r2 = TEMIZ_KLASOR / f"{srr}_2.clean.fastq.gz"
        html_rapor = QC_KLASOR / f"{srr}_fastp.html"
        json_rapor = QC_KLASOR / f"{srr}_fastp.json"

        calistir(
            [
                FASTP,
                "-i", r1, "-I", r2,
                "-o", temiz_r1, "-O", temiz_r2,
                "--html", html_rapor,
                "--json", json_rapor,
                "--report_title", f"{etiket} ({srr}) - fastp Kalite Raporu",
                "--thread", "4",
            ],
            f"{etiket} ({srr}) fastp kalite kontrolü ve temizleme...",
        )

        # 3) JSON raporundan temel kalite metriklerini oku
        veri = json.loads(json_rapor.read_text(encoding="utf-8"))
        once = veri["summary"]["before_filtering"]
        sonra = veri["summary"]["after_filtering"]
        ozet_satirlari.append({
            "SRR": srr,
            "Örnek": etiket,
            "Ham Okuma": once["total_reads"],
            "Temiz Okuma": sonra["total_reads"],
            "Geçen Oran (%)": round(100 * sonra["total_reads"] / once["total_reads"], 2),
            "Ham Q30 (%)": round(100 * once["q30_rate"], 2),
            "Temiz Q30 (%)": round(100 * sonra["q30_rate"], 2),
            "Ham GC (%)": round(100 * once["gc_content"], 2),
            "Temiz GC (%)": round(100 * sonra["gc_content"], 2),
            "Ort. Uzunluk (bp)": sonra["read1_mean_length"],
            "Duplikasyon (%)": round(100 * veri["duplication"]["rate"], 2),
        })

    df = pd.DataFrame(ozet_satirlari)
    csv_yolu = PARCA1 / "parca1_qc_ozet.csv"
    xlsx_yolu = PARCA1 / "parca1_qc_ozet.xlsx"
    df.to_csv(csv_yolu, index=False)
    df.to_excel(xlsx_yolu, index=False)

    print("\n=== PARÇA 1 KALİTE KONTROL (fastp) ÖZETİ ===")
    print(df.to_string(index=False))
    print(f"\nKaydedildi: {xlsx_yolu}")


if __name__ == "__main__":
    main()
