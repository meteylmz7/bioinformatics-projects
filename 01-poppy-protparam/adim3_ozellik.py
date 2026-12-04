"""
Adım 3: Her protein için fizikokimyasal özellikleri hesapla.
Girdi : cikti/proteinler.fasta
Çıktı : cikti/adim3_ozellikler.csv, cikti/adim3_temizlenen.csv
"""
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

CIKTI = Path("cikti")
STANDART_AA = set("ACDEFGHIKLMNPQRSTVWY")   # ProtParam'ın tanıdığı 20 standart amino asit


def temizle(seq: str):
    """Sondaki '*' (stop) ve standart olmayan harfleri (X, U, B, Z...) çıkar.
    Döndürür: (temiz_sekans, atılan_karakterler)"""
    seq = seq.upper().rstrip("*")
    atilan = "".join(sorted({c for c in seq if c not in STANDART_AA}))
    temiz = "".join(c for c in seq if c in STANDART_AA)
    return temiz, atilan


def aliphatic_index(seq: str) -> float:
    """Ikai (1980): AI = Ala% + 2.9*Val% + 3.9*(Ile% + Leu%), yüzdeler mol yüzdesi."""
    n = len(seq)
    yuzde = lambda aa: 100 * seq.count(aa) / n
    return yuzde("A") + 2.9 * yuzde("V") + 3.9 * (yuzde("I") + yuzde("L"))


def main():
    satirlar, temizlenenler = [], []
    for kayit in SeqIO.parse(CIKTI / "proteinler.fasta", "fasta"):
        loc = kayit.description.split()[1]          # başlığa Adım 2'de LOC'u koymuştuk
        temiz, atilan = temizle(str(kayit.seq))
        if atilan or len(temiz) != len(kayit.seq):
            temizlenenler.append({"LOC": loc, "XP": kayit.id, "atilan_karakterler": atilan or "*"})

        pa = ProteinAnalysis(temiz)
        satirlar.append({
            "LOC": loc,
            "XP": kayit.id,
            "uzunluk_aa": len(temiz),
            "MW_kDa": round(pa.molecular_weight() / 1000, 2),   # Da -> kDa
            "pI": round(pa.isoelectric_point(), 2),
            "GRAVY": round(pa.gravy(), 3),                     # + hidrofobik, - hidrofilik
            "instability_index": round(pa.instability_index(), 2),  # >40 kararsız
            "aromaticity": round(pa.aromaticity(), 3),
            "aliphatic_index": round(aliphatic_index(temiz), 2),
        })

    df = pd.DataFrame(satirlar)
    df.to_csv(CIKTI / "adim3_ozellikler.csv", index=False)
    pd.DataFrame(temizlenenler, columns=["LOC", "XP", "atilan_karakterler"]).to_csv(
        CIKTI / "adim3_temizlenen.csv", index=False)
    print(f"Hesaplanan protein: {len(df)} | Temizlenen sekans: {len(temizlenenler)}")
    print(df.head().to_string())


if __name__ == "__main__":
    main()
