"""
Adım 2: NCBI E-utilities API ile her gen için RefSeq proteinlerini bul,
en uzun izoformu seç, sekansları FASTA'ya kaydet (önbellek).
Girdi : cikti/adim1_genler.csv
Çıktı : cikti/proteinler.fasta, cikti/adim2_izoformlar.csv, cikti/adim2_basarisiz.csv
"""
import os
import time
from pathlib import Path

import pandas as pd
from Bio import Entrez, SeqIO

# NCBI kimin istek attığını bilmek ister (zorunlu). Kodu paylaşırken adres görünmesin diye
# ortam değişkeninden okunur:  export NCBI_EMAIL="adresin@mail.com"
Entrez.email = os.getenv("NCBI_EMAIL", "")
BEKLEME = 0.4                                        # API key yokken saniyede en fazla 3 istek

CIKTI = Path("cikti")
FASTA = CIKTI / "proteinler.fasta"            # her gen için seçilen tek izoform
TUM_FASTA = CIKTI / "tum_izoformlar.fasta"     # tüm izoformlar (ham önbellek)
IZOFORM_CSV = CIKTI / "adim2_izoformlar.csv"
BASARISIZ_CSV = CIKTI / "adim2_basarisiz.csv"


def gen_proteinleri(gene_id: str) -> list[str]:
    """Gene ID -> bağlı RefSeq protein UID listesi (elink, gene_protein_refseq)."""
    with Entrez.elink(dbfrom="gene", db="protein",
                      linkname="gene_protein_refseq", id=gene_id) as h:
        sonuc = Entrez.read(h)
    time.sleep(BEKLEME)
    uidler = []
    for linkset in sonuc:
        for db in linkset.get("LinkSetDb", []):
            uidler += [link["Id"] for link in db["Link"]]
    return uidler


def sekanslari_cek(uidler: list[str]) -> list:
    """Protein UID'leri -> SeqRecord listesi (efetch, FASTA)."""
    with Entrez.efetch(db="protein", id=",".join(uidler),
                       rettype="fasta", retmode="text") as h:
        kayitlar = list(SeqIO.parse(h, "fasta"))
    time.sleep(BEKLEME)
    return kayitlar


def main():
    genler = pd.read_csv(CIKTI / "adim1_genler.csv", dtype=str)
    benzersiz = genler.drop_duplicates("LOC")[["LOC", "gene_id"]]

    # Önbellek: FASTA zaten varsa NCBI'a tekrar istek atma
    if FASTA.exists():
        print(f"{FASTA} zaten var, NCBI'a istek atılmadı. Yeniden çekmek için dosyayı sil.")
        return

    if not Entrez.email:
        raise SystemExit("NCBI_EMAIL ortam değişkeni tanımlı değil.")

    secilenler, tum_kayitlar, izoform_satirlari, basarisizlar = [], [], [], []
    for i, (loc, gid) in enumerate(benzersiz.itertuples(index=False), 1):
        try:
            uidler = gen_proteinleri(gid)
            if not uidler:
                basarisizlar.append({"LOC": loc, "neden": "RefSeq protein bağlantısı yok"})
                print(f"[{i}/{len(benzersiz)}] {loc}: protein yok")
                continue
            kayitlar = sekanslari_cek(uidler)
            # Tüm izoformların başlığına LOC'u ekle: ">XP_xxx LOC113... açıklama"
            for r in kayitlar:
                r.description = f"{r.id} {loc} {r.description.split(' ', 1)[-1]}"
            tum_kayitlar.extend(kayitlar)
            # En uzun izoformu seç. Eşit uzunlukta birden fazla varsa, tekrarlanabilir
            # olsun diye en küçük XP numaralı olanı al: önce uzunluğa göre azalan, sonra ID'ye göre artan sırala
            en_uzun = sorted(kayitlar, key=lambda r: (-len(r.seq), r.id))[0]
            esit = sum(len(r.seq) == len(en_uzun.seq) for r in kayitlar)
            for r in kayitlar:
                izoform_satirlari.append({"LOC": loc, "XP": r.id, "uzunluk": len(r.seq),
                                          "secildi": r.id == en_uzun.id,
                                          "esit_uzunlukta_izoform": esit})
            secilenler.append(en_uzun)
            print(f"[{i}/{len(benzersiz)}] {loc}: {len(kayitlar)} izoform -> {en_uzun.id} ({len(en_uzun.seq)} aa)")
        except Exception as e:                       # ağ hatası vb.: program çökmesin
            basarisizlar.append({"LOC": loc, "neden": f"Hata: {e}"})
            print(f"[{i}/{len(benzersiz)}] {loc}: HATA {e}")

    SeqIO.write(secilenler, FASTA, "fasta")
    SeqIO.write(tum_kayitlar, TUM_FASTA, "fasta")
    pd.DataFrame(izoform_satirlari).to_csv(IZOFORM_CSV, index=False)
    pd.DataFrame(basarisizlar, columns=["LOC", "neden"]).to_csv(BASARISIZ_CSV, index=False)

    iz = pd.DataFrame(izoform_satirlari)
    print(f"\nBaşarılı: {len(secilenler)} | Başarısız: {len(basarisizlar)}")
    print(f"Birden fazla izoformu olan gen: {(iz.groupby('LOC').size() > 1).sum()}")
    sec = iz[iz.secildi]
    print(f"En uzunu eşit olan (beraberlik) gen: {(sec.esit_uzunlukta_izoform > 1).sum()}")


if __name__ == "__main__":
    main()
