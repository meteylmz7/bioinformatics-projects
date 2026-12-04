"""
Parça 1 - Adım 1: NCBI SRA veritabanından Aksoylu & Türktaş (PLOS ONE, 2025)
makalesinin (PRJNA1227149 / SRP566503) tüm ham dizileme meta verilerini çeker.

NCBI Hiyerarşisi:
  BioProject (PRJNA...) -> Proje (tüm çalışma)
    └── SRA Study (SRP...) -> Dizileme çalışması
          └── BioSample (SAMN...) -> Biyolojik örnek (ör. Ofis 1 kapsül)
                └── Experiment (SRX...) -> Kütüphane ve cihaz bilgisi
                      └── Run (SRR...) -> İndirilecek ham FASTQ verisi
"""
import os
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
from Bio import Entrez

# NCBI E-utilities için e-posta ortam değişkeninden okunur:
#   export NCBI_EMAIL="ornek@mail.com"
Entrez.email = os.getenv("NCBI_EMAIL", "")
SRA_PROJE = "SRP566503"
CIKTI_KLASOR = Path(__file__).resolve().parent

# Makaledeki (PMC12377628) çeşit eşleştirmesi:
#   morphine  -> Ofis 1  (yüksek morfin, %1.8)
#   noscapine -> Ofis NP (yüksek noskapin, %1.3)
#   control   -> Ofis 96 (düşük alkaloitli kontrol)
CESIT_HARITASI = {
    "morphine": "Ofis 1 (Morfin)",
    "noscapine": "Ofis NP (Noskapin)",
    "control": "Ofis 96 (Kontrol)",
}


def sra_meta_cek(sorgu: str) -> pd.DataFrame:
    """Verilen SRA proje kodu (SRP/PRJNA) için tüm SRR kayıtlarının meta verisini döndürür."""
    with Entrez.esearch(db="sra", term=sorgu, retmax=50) as h:
        arama = Entrez.read(h)
    id_listesi = arama["IdList"]
    print(f"Sorgu: {sorgu} -> Bulunan SRA kaydı: {len(id_listesi)}")

    with Entrez.efetch(db="sra", id=",".join(id_listesi), retmode="xml") as h:
        kok = ET.fromstring(h.read())

    satirlar = []
    for paket in kok.findall(".//EXPERIMENT_PACKAGE"):
        study = paket.find(".//STUDY")
        exp = paket.find(".//EXPERIMENT")
        sample = paket.find(".//SAMPLE")
        run = paket.find(".//RUN")

        bioproject = paket.findtext(".//STUDY//EXTERNAL_ID[@namespace='BioProject']", "")
        biosample = paket.findtext(".//SAMPLE//EXTERNAL_ID[@namespace='BioSample']", "")
        srp = study.attrib.get("accession", "") if study is not None else ""
        srx = exp.attrib.get("accession", "") if exp is not None else ""
        srr = run.attrib.get("accession", "") if run is not None else ""

        kutuphane = paket.findtext(".//LIBRARY_NAME", "")
        strateji = paket.findtext(".//LIBRARY_STRATEGY", "")
        platform = paket.findtext(".//INSTRUMENT_MODEL", "")
        duzen = "PAIRED" if paket.find(".//LIBRARY_LAYOUT/PAIRED") is not None else "SINGLE"

        # Örnek adından doku ve çeşidi çıkar (ör. "capsule for morphine")
        kucuk = kutuphane.lower()
        doku = "Kapsül" if "capsule" in kucuk else ("Gövde" if "stem" in kucuk else "Diğer")
        cesit = next((ad for anahtar, ad in CESIT_HARITASI.items() if anahtar in kucuk), "Bilinmiyor")

        okuma_sayisi = int(run.attrib.get("total_spots", 0)) if run is not None else 0
        toplam_baz = int(run.attrib.get("total_bases", 0)) if run is not None else 0
        boyut_gb = round(int(run.attrib.get("size", 0)) / (1024 ** 3), 2) if run is not None else 0.0

        satirlar.append({
            "BioProject": bioproject,
            "SRP": srp,
            "BioSample": biosample,
            "SRX": srx,
            "SRR": srr,
            "Çeşit": cesit,
            "Doku": doku,
            "Örnek Adı (SRA)": kutuphane,
            "Strateji": strateji,
            "Dizileme Tipi": duzen,
            "Cihaz": platform,
            "Okuma Sayısı (Spot)": okuma_sayisi,
            "Toplam Baz (Gb)": round(toplam_baz / 1e9, 2),
            "Sıkıştırılmış Boyut (GB)": boyut_gb,
            "SRA Linki": f"https://www.ncbi.nlm.nih.gov/sra/{srr}",
        })

    df = pd.DataFrame(satirlar).sort_values(["Doku", "Çeşit", "SRR"]).reset_index(drop=True)
    return df


def main():
    if not Entrez.email:
        raise SystemExit("NCBI_EMAIL ortam değişkeni tanımlı değil. Örn: export NCBI_EMAIL='ornek@mail.com'")

    df = sra_meta_cek(SRA_PROJE)

    csv_yolu = CIKTI_KLASOR / "srp566503_metadata.csv"
    xlsx_yolu = CIKTI_KLASOR / "srp566503_metadata.xlsx"
    df.to_csv(csv_yolu, index=False)
    df.to_excel(xlsx_yolu, index=False)

    print(f"\nKaydedildi: {csv_yolu}")
    print(f"Kaydedildi: {xlsx_yolu}\n")

    # Hedefimiz olan Ofis 1 ve Ofis NP kapsüllerini özellikle yazdır
    hedef = df[(df["Doku"] == "Kapsül") & (df["Çeşit"].str.contains("Ofis 1|Ofis NP"))]
    print("=== HEDEF: Ofis 1 ve Ofis NP Kapsül SRA Kayıtları ===")
    print(hedef[["SRR", "Çeşit", "Doku", "Dizileme Tipi", "Okuma Sayısı (Spot)", "Sıkıştırılmış Boyut (GB)"]].to_string(index=False))

    print("\n=== Özet (Doku x Çeşit) ===")
    ozet = df.groupby(["Doku", "Çeşit"]).agg(
        tekrar=("SRR", "count"),
        toplam_boyut_GB=("Sıkıştırılmış Boyut (GB)", "sum"),
    )
    print(ozet.to_string())


if __name__ == "__main__":
    main()
