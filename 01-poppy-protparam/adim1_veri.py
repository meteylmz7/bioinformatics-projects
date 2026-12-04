"""
Adım 1: S5 File'ı oku, uzun formata çevir, LOC ayıkla, gen ailesine göre filtrele.
Çıktı: cikti/adim1_genler.csv  (her satır = bir gen x bir karşılaştırma x bir yön)
"""
import re
from pathlib import Path

import pandas as pd

VERI = Path("data/journal.pone.0329855.s012.xlsx")
CIKTI = Path("cikti")
CIKTI.mkdir(exist_ok=True)

# Açıklamanın SONUNDAKİ "(LOC123...)" kısmını yakalayan desen.
#   \(      -> açılış parantezi
#   (LOC\d+) -> "LOC" + bir veya daha fazla rakam; bu kısmı yakala (grup 1)
#   \)\s*$  -> kapanış parantezi, ardından olası boşluklar ve satır sonu
LOC_DESENI = r"\((LOC\d+)\)\s*$"

# Aile adı -> açıklamada aranacak anahtar ifade (büyük/küçük harf duyarsız aranacak)
AILELER = {
    "ABC": "ABC transporter",
    "P450": "cytochrome P450",
    "F-box": "F-box",
    "PPR": "pentatricopeptide",
    "WRKY": "WRKY",
}


def aile_bul(aciklama: str):
    """Açıklamada hangi ailenin anahtar ifadesi geçiyorsa o aileyi döndür; yoksa None."""
    kucuk = aciklama.lower()
    for aile, anahtar in AILELER.items():
        if anahtar.lower() in kucuk:
            return aile
    return None


def main():
    # sheet_name=None -> tüm sayfaları {sayfa_adı: DataFrame} sözlüğü olarak okur
    sayfalar = pd.read_excel(VERI, sheet_name=None)
    print("Sayfalar:", list(sayfalar))

    # Geniş -> uzun format: her hücreyi (karşılaştırma, yön, açıklama) satırına çevir
    satirlar = []
    for karsilastirma, df in sayfalar.items():
        for sutun in df.columns:                      # 'hypomethylation' / 'hypermethylation'
            yon = "hipo" if sutun.startswith("hypo") else "hiper"
            for hucre in df[sutun].dropna():          # boş hücreleri atla
                satirlar.append({"karsilastirma": karsilastirma,
                                 "yon": yon,
                                 "aciklama_ham": str(hucre).strip()})
    uzun = pd.DataFrame(satirlar)
    print(f"Toplam dolu hücre: {len(uzun)}")

    # LOC'u ayıkla; desen eşleşmezse NaN olur
    uzun["LOC"] = uzun["aciklama_ham"].str.extract(LOC_DESENI, expand=False)
    # Açıklamadan "(LOC...)" kısmını silerek temiz açıklama elde et
    uzun["aciklama"] = uzun["aciklama_ham"].str.replace(LOC_DESENI, "", regex=True).str.strip()

    # LOC etiketi olmayan satırları at (aynı genin etiketsiz kopyaları)
    etiketli = uzun.dropna(subset=["LOC"]).copy()
    print(f"LOC etiketli satır: {len(etiketli)} (atılan etiketsiz: {len(uzun) - len(etiketli)})")

    # NCBI Gene ID = LOC'tan sonraki sayı
    etiketli["gene_id"] = etiketli["LOC"].str.replace("LOC", "", regex=False)

    # Aile ata ve ailesi olmayanları at
    etiketli["aile"] = etiketli["aciklama"].map(aile_bul)
    secili = etiketli.dropna(subset=["aile"]).drop(columns="aciklama_ham")
    secili = secili[["LOC", "gene_id", "aciklama", "aile", "karsilastirma", "yon"]]
    secili = secili.drop_duplicates().sort_values(["aile", "LOC", "karsilastirma"])

    # --- KONTROLLER ---
    benzersiz = secili.drop_duplicates("LOC")
    print(f"\nSeçilen satır: {len(secili)} | Benzersiz gen: {len(benzersiz)}")
    print("Aile başına benzersiz gen:\n", benzersiz["aile"].value_counts().to_string())

    # Aynı gen farklı karşılaştırmalarda zıt yönde mi?
    zit = secili.groupby("LOC")["yon"].nunique()
    zit = zit[zit > 1].index.tolist()
    print(f"\nFarklı karşılaştırmalarda hem hipo hem hiper olan gen sayısı: {len(zit)}", zit)

    secili.to_csv(CIKTI / "adim1_genler.csv", index=False)
    print(f"\nKaydedildi: {CIKTI / 'adim1_genler.csv'}")

    # --- LOC'suz kayıtlar: hedef ailelere uyan ama hiçbir yerde LOC etiketiyle geçmeyen tanımlar ---
    # Bunlar "tekrar" değil; NCBI Gene ID'si olmadığı için analiz dışı kalıyorlar. İzlenebilirlik için kaydet.
    etiketsiz = uzun[uzun["LOC"].isna()].copy()
    etiketsiz["aile"] = etiketsiz["aciklama"].map(aile_bul)
    etiketli_aciklamalar = set(etiketli["aciklama"])
    locsuz = etiketsiz[etiketsiz["aile"].notna() & ~etiketsiz["aciklama"].isin(etiketli_aciklamalar)]
    locsuz = (locsuz[["aciklama", "aile", "karsilastirma", "yon"]]
              .drop_duplicates().sort_values(["aile", "aciklama", "karsilastirma"]))
    locsuz.to_csv(CIKTI / "adim1_locsuz.csv", index=False)
    print(f"LOC'suz (analiz dışı) benzersiz tanım: {locsuz['aciklama'].nunique()} "
          f"({len(locsuz)} satır) -> {CIKTI / 'adim1_locsuz.csv'}")


if __name__ == "__main__":
    main()
