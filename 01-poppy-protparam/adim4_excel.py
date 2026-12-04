"""
Adım 4: Excel çıktısı + istatistik.
Girdi : cikti/adim1_genler.csv, cikti/adim1_locsuz.csv, cikti/adim2_izoformlar.csv,
        cikti/adim2_basarisiz.csv, cikti/adim3_ozellikler.csv, cikti/adim3_temizlenen.csv
Çıktı : cikti/hashas_gen_aileleri_protparam.xlsx

Önemli ilke: Aile özeti ve istatistik BENZERSİZ GENLER (64) üzerinden yapılır.
Bir gen birden fazla karşılaştırmada geçiyorsa (87 satır) tekrar sayılmaz; yoksa o gen
ortalamaya birden fazla kez girip sonucu çarpıtır.
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from scipy import stats

CIKTI = Path("cikti")
EXCEL = CIKTI / "hashas_gen_aileleri_protparam.xlsx"

OZELLIKLER = {                         # sütun adı -> (Excel'deki başlık, ondalık basamak)
    "uzunluk_aa": ("Uzunluk (aa)", 1),
    "MW_kDa": ("MW (kDa)", 1),
    "pI": ("pI", 2),
    "GRAVY": ("GRAVY", 3),
    "instability_index": ("Instability index", 1),
    "aromaticity": ("Aromaticity", 3),
    "aliphatic_index": ("Aliphatic index", 1),
}
AILE_SIRASI = ["ABC", "P450", "F-box", "PPR", "WRKY"]

# Literatüre dayalı tipik konum: KOD BUNU HESAPLAMIYOR, sadece yorum için referans sütunu.
TIPIK_KONUM = {
    "ABC": "Zar (plazma zarı / tonoplast); ABCE istisna: sitozolik, çözünür",
    "ABC (ABCE hariç)": "Zar (çok geçişli transmembran)",
    "P450": "ER zarı (tek N-terminal heliksle tutunur, gövde sitozolde)",
    "F-box": "Sitozol / çekirdek",
    "PPR": "Organel (mitokondri / kloroplast)",
    "WRKY": "Çekirdek (transkripsiyon faktörü)",
}
TEST_AILELERI = ["F-box", "PPR", "P450"]   # n >= 7 olan aileler; ABC (4) ve WRKY (3) test için çok küçük


# ----------------------------------------------------------------------------- veri
def veriyi_yukle():
    genler = pd.read_csv(CIKTI / "adim1_genler.csv", dtype={"gene_id": str})
    ozellik = pd.read_csv(CIKTI / "adim3_ozellikler.csv")
    izoform = pd.read_csv(CIKTI / "adim2_izoformlar.csv")

    # Her gen için izoform sayısını ve eşit uzunlukta en uzun izoform sayısını ekle
    iz_ozet = (izoform.groupby("LOC")
               .agg(izoform_sayisi=("XP", "size"))
               .join(izoform[izoform["secildi"]].set_index("LOC")["esit_uzunlukta_izoform"]))
    ozellik = ozellik.merge(iz_ozet, left_on="LOC", right_index=True, how="left")
    return genler, ozellik


def bayraklar(genler: pd.DataFrame, ozellik: pd.DataFrame) -> pd.Series:
    """Her LOC için yorum açısından dikkat edilmesi gereken notlar."""
    notlar = {loc: [] for loc in genler["LOC"].unique()}

    # 1) Aynı karşılaştırmada hem hipo hem hiper
    ayni = genler.groupby(["LOC", "karsilastirma"])["yon"].nunique()
    for (loc, k) in ayni[ayni > 1].index:
        notlar[loc].append(f"Aynı karşılaştırmada ({k}) hem hipo hem hiper "
                           "(olası açıklama: promotorda birden fazla DMR; S5 ile doğrulanamaz)")

    # 2) Farklı karşılaştırmalarda zıt yönlü
    for loc, g in genler.groupby("LOC"):
        yonler_karsilastirma = g.groupby("karsilastirma")["yon"].agg(set)
        tek_yonlu = [s.pop() for s in yonler_karsilastirma if len(s) == 1]
        if len(set(tek_yonlu)) > 1:
            notlar[loc].append("Karşılaştırmalar arasında zıt yönlü")

    # 3) Kısa P450 (tipik bitki P450'si ~450-550 aa)
    aile = genler.drop_duplicates("LOC").set_index("LOC")["aile"]
    for _, r in ozellik.iterrows():
        if aile[r["LOC"]] == "P450" and r["uzunluk_aa"] < 300:
            notlar[r["LOC"]].append(f"Kısa P450 ({r['uzunluk_aa']} aa; tipik ~450-550): kısmi sekans olabilir")

    # 4) ABCE: transmembran bölgesi olmayan çözünür ABC proteini
    aciklama = genler.drop_duplicates("LOC").set_index("LOC")["aciklama"]
    for loc, a in aciklama.items():
        if "ABC transporter E family" in a:
            notlar[loc].append("ABCE alt ailesi: transmembran bölgesi yok, çözünür (sitozolik)")

    # 5) Eşit uzunlukta birden fazla en uzun izoform
    for _, r in ozellik.iterrows():
        if r["esit_uzunlukta_izoform"] > 1:
            notlar[r["LOC"]].append(f"{int(r['esit_uzunlukta_izoform'])} izoform eşit uzunlukta ve "
                                    "aynı sekansta; en küçük XP seçildi")

    return pd.Series({loc: "; ".join(n) for loc, n in notlar.items()}, name="notlar")


# ----------------------------------------------------------------------------- sayfalar
def sayfa_tum_proteinler(genler, ozellik, notlar):
    df = genler.merge(ozellik, on="LOC", how="left")
    df = df.merge(notlar, left_on="LOC", right_index=True, how="left")
    df["aile"] = pd.Categorical(df["aile"], AILE_SIRASI, ordered=True)
    df = df.sort_values(["aile", "LOC", "karsilastirma", "yon"])
    sutunlar = ["LOC", "XP", "aciklama", "aile", "karsilastirma", "yon"] + list(OZELLIKLER) + \
               ["izoform_sayisi", "notlar"]
    df = df[sutunlar].rename(columns={k: v[0] for k, v in OZELLIKLER.items()})
    return df.rename(columns={"aciklama": "Açıklama", "aile": "Aile", "karsilastirma": "Karşılaştırma",
                              "yon": "Yön", "izoform_sayisi": "İzoform sayısı", "notlar": "Notlar"})


def ort_ss(seri: pd.Series, ondalik: int) -> str:
    """'ortalama ± standart sapma' metni. n=1 ise SS tanımsızdır."""
    if len(seri) < 2:
        return f"{seri.mean():.{ondalik}f}"
    return f"{seri.mean():.{ondalik}f} ± {seri.std(ddof=1):.{ondalik}f}"   # ddof=1: örneklem SS


def sayfa_aile_ozeti(genler, ozellik):
    # Benzersiz gen tablosu: her LOC bir kez
    tekil = genler.drop_duplicates("LOC")[["LOC", "aciklama", "aile"]].merge(ozellik, on="LOC")

    gruplar = []
    for aile in AILE_SIRASI:
        alt = tekil[tekil["aile"] == aile]
        gruplar.append((aile, alt))
        if aile == "ABC":   # ABCE uç değeri ortalamayı çok etkiliyor -> hariç satırı da ver
            gruplar.append(("ABC (ABCE hariç)",
                            alt[~alt["aciklama"].str.contains("ABC transporter E family")]))

    satirlar = []
    for ad, alt in gruplar:
        satir = {"Aile": ad, "n (benzersiz gen)": len(alt)}
        for sutun, (baslik, ondalik) in OZELLIKLER.items():
            satir[baslik] = ort_ss(alt[sutun], ondalik)
        satir["Instability > 40 olan gen"] = f"{(alt['instability_index'] > 40).sum()}/{len(alt)}"
        satir["Literatüre göre tipik konum (hesaplanmadı)"] = TIPIK_KONUM[ad]
        satirlar.append(satir)
    return pd.DataFrame(satirlar), tekil


def sayfa_basarisizlar():
    parcalar = []

    ncbi = pd.read_csv(CIKTI / "adim2_basarisiz.csv")
    if len(ncbi):
        parcalar.append(ncbi.assign(Kategori="NCBI'dan protein dönmedi"))
    else:
        parcalar.append(pd.DataFrame([{"Kategori": "NCBI'dan protein dönmedi",
                                       "neden": "Kayıt yok: 64/64 gen için RefSeq protein bulundu"}]))

    temiz = pd.read_csv(CIKTI / "adim3_temizlenen.csv")
    if len(temiz):
        parcalar.append(temiz.assign(Kategori="Sekans temizlendi",
                                     neden="Atılan karakter: " + temiz["atilan_karakterler"]))
    else:
        parcalar.append(pd.DataFrame([{"Kategori": "Sekans temizlendi",
                                       "neden": "Kayıt yok: hiçbir sekansta X/U/* yok"}]))

    locsuz = pd.read_csv(CIKTI / "adim1_locsuz.csv")
    parcalar.append(locsuz.assign(
        Kategori="LOC etiketi yok (analiz dışı)",
        neden="S5'te hiçbir yerde (LOC...) etiketiyle geçmiyor; kesin NCBI Gene ID eşleştirmesi yapılamadı"))

    df = pd.concat(parcalar, ignore_index=True)
    sutunlar = ["Kategori", "LOC", "XP", "aciklama", "aile", "karsilastirma", "yon", "neden"]
    df = df.reindex(columns=sutunlar)
    return df.rename(columns={"aciklama": "Açıklama", "aile": "Aile", "karsilastirma": "Karşılaştırma",
                              "yon": "Yön", "neden": "Neden"})


# ----------------------------------------------------------------------------- istatistik
def dunn_testi(gruplar: dict) -> list:
    """Dunn (1964) post-hoc testi, bağ (tie) düzeltmeli. Kruskal-Wallis ile aynı sıralamayı kullanır.
    gruplar: {ad: değer_dizisi}. Döndürür: [(g1, g2, z, p_ham), ...]"""
    adlar = list(gruplar)
    tum = np.concatenate([gruplar[a] for a in adlar])
    sira = stats.rankdata(tum)                                   # ortak sıralama (bağlara ortalama sıra)
    N = len(tum)
    _, bag_sayilari = np.unique(tum, return_counts=True)
    bag_duzeltme = (bag_sayilari ** 3 - bag_sayilari).sum() / (12 * (N - 1))

    ort_sira, n = {}, {}
    bas = 0
    for a in adlar:
        n[a] = len(gruplar[a])
        ort_sira[a] = sira[bas:bas + n[a]].mean()
        bas += n[a]

    sonuc = []
    for a, b in combinations(adlar, 2):
        se = np.sqrt((N * (N + 1) / 12 - bag_duzeltme) * (1 / n[a] + 1 / n[b]))
        z = (ort_sira[a] - ort_sira[b]) / se
        p = 2 * stats.norm.sf(abs(z))                            # çift yönlü p
        sonuc.append((a, b, z, p))
    return sonuc


def sayfa_istatistik(tekil):
    kw_satir, dunn_satir = [], []
    for sutun, (baslik, _) in OZELLIKLER.items():
        gruplar = {a: tekil.loc[tekil["aile"] == a, sutun].to_numpy() for a in TEST_AILELERI}
        H, p = stats.kruskal(*gruplar.values())
        kw_satir.append({"Özellik": baslik, "H": round(H, 3), "p (ham)": p})

    kw = pd.DataFrame(kw_satir)
    # 7 özellik aynı anda test edildiği için Benjamini-Hochberg (FDR) düzeltmesi
    kw["p (BH-FDR)"] = stats.false_discovery_control(kw["p (ham)"], method="bh")
    kw["Anlamlı (FDR < 0.05)"] = np.where(kw["p (BH-FDR)"] < 0.05, "Evet", "Hayır")

    # Sadece KW'de anlamlı çıkan özellikler için Dunn post-hoc
    for sutun, (baslik, _) in OZELLIKLER.items():
        if kw.loc[kw["Özellik"] == baslik, "Anlamlı (FDR < 0.05)"].item() != "Evet":
            continue
        gruplar = {a: tekil.loc[tekil["aile"] == a, sutun].to_numpy() for a in TEST_AILELERI}
        ciftler = dunn_testi(gruplar)
        p_bh = stats.false_discovery_control([c[3] for c in ciftler], method="bh")  # 3 çift içinde BH
        for (a, b, z, p), pb in zip(ciftler, p_bh):
            dunn_satir.append({"Özellik": baslik, "Karşılaştırma": f"{a} vs {b}", "z": round(z, 3),
                               "p (ham)": p, "p (BH-FDR)": pb,
                               "Anlamlı (FDR < 0.05)": "Evet" if pb < 0.05 else "Hayır"})
    dunn = pd.DataFrame(dunn_satir)
    return kw, dunn


# ----------------------------------------------------------------------------- notlar
NOTLAR = [
    ("Amaç", "Makalede (PLOS One 2025, S5 File) gövdede promotor metilasyonu değişen gen setindeki "
             "5 ailenin proteinlerini fizikokimyasal olarak karakterize etmek. Metilasyon protein "
             "yapısını DEĞİŞTİRMEZ; burada gen setinin kendisi tanımlanmaktadır."),
    ("Veri", "S5 File'ın 3 sayfası (O96S_O1S, O96S_ONPS, ONPS_O1S). 87 satır = 64 benzersiz gen "
             "(F-box 30, PPR 20, P450 7, ABC 4, WRKY 3)."),
    ("Veri çekme", "NCBI E-utilities API (Biopython Bio.Entrez): elink gene->protein (gene_protein_refseq), "
                   "efetch FASTA. İstekler arası 0.4 sn bekleme."),
    ("İzoform seçimi", "Her gen için en uzun RefSeq izoformu (XP_). Eşit uzunlukta birden fazla varsa en "
                       "küçük XP numarası seçildi (9 gende; hepsinde sekanslar birebir aynı)."),
    ("Hesaplama", "Biopython ProtParam: MW, pI, GRAVY, instability index, aromaticity. Aliphatic index "
                  "Ikai (1980) formülüyle elle: Ala% + 2.9×Val% + 3.9×(Ile% + Leu%), mol yüzdesi."),
    ("Özet ve test birimi", "Aile özeti ve istatistik benzersiz gen başına (n=64); aynı gen birden fazla "
                            "karşılaştırmada geçse de bir kez sayıldı."),
    ("İstatistik", "Kruskal-Wallis yalnızca F-box, PPR, P450 arasında; 7 özellik için Benjamini-Hochberg "
                   "düzeltmesi. Anlamlı olanlara Dunn post-hoc (çiftler içinde BH). Uzunluk ve MW neredeyse "
                   "aynı bilgiyi taşır (birbirinden bağımsız değil)."),
    ("Sınırlılık 1", "ABC (n=4) ve WRKY (n=3) çok küçük; bu aileler için yalnızca tanımlayıcı istatistik "
                     "verildi. ABC S4 File'daki 82 genle genişletilebilir."),
    ("Sınırlılık 2", "LOC etiketi olmayan 12 benzersiz tanım (1 ABC, 1 F-box, 1 P450, 9 PPR) analiz dışı "
                     "kaldı (bkz. Başarısızlar). Bunlar 'tekrar' değildir."),
    ("Sınırlılık 3", "Hücresel konum hesaplanmadı, literatüre dayanır. GRAVY tek başına zar proteinini "
                     "göstermez: ER'e tek heliksle tutunan P450'lerde ortalama GRAVY negatiftir."),
    ("Sınırlılık 4", "Instability index (Guruprasad 1990) in vitro kararlılık tahminidir; in vivo yıkım "
                     "hızı veya işlev hakkında doğrudan bilgi vermez."),
    ("Sınırlılık 5", "Kısa P450 (LOC113346947, 192 aa) kısmi sekans olabilir. ABCE (LOC113351095) "
                     "transmembran bölgesi olmayan çözünür bir ABC proteinidir; ABC özeti ABCE dahil/hariç verildi."),
]


# ----------------------------------------------------------------------------- biçimlendirme
def bicimlendir(ws, baslik_satirlari=(1,)):
    baslik_font = Font(bold=True, color="FFFFFF")
    baslik_dolgu = PatternFill("solid", fgColor="305496")
    for satir in baslik_satirlari:
        for hucre in ws[satir]:
            if hucre.value is not None:
                hucre.font = baslik_font
                hucre.fill = baslik_dolgu
                hucre.alignment = Alignment(wrap_text=True, vertical="center")
    for i, sutun in enumerate(ws.columns, 1):
        en_uzun = max((len(str(c.value)) for c in sutun if c.value is not None), default=8)
        ws.column_dimensions[get_column_letter(i)].width = min(max(10, en_uzun + 2), 70)
    ws.freeze_panes = "A2"


def p_bicimi(ws, sutun_adlari):
    """p-değeri sütunlarını bilimsel gösterimle yaz."""
    basliklar = {c.value: c.column for c in ws[1]}
    for ad in sutun_adlari:
        if ad in basliklar:
            for satir in ws.iter_rows(min_row=2, min_col=basliklar[ad], max_col=basliklar[ad]):
                satir[0].number_format = "0.000E+00"


# ----------------------------------------------------------------------------- ana akış
def main():
    genler, ozellik = veriyi_yukle()
    notlar = bayraklar(genler, ozellik)

    tum = sayfa_tum_proteinler(genler, ozellik, notlar)
    ozet, tekil = sayfa_aile_ozeti(genler, ozellik)
    basarisiz = sayfa_basarisizlar()
    kw, dunn = sayfa_istatistik(tekil)

    with pd.ExcelWriter(EXCEL, engine="openpyxl") as yaz:
        tum.to_excel(yaz, sheet_name="Tüm proteinler", index=False)
        ozet.to_excel(yaz, sheet_name="Aile özeti", index=False)
        basarisiz.to_excel(yaz, sheet_name="Başarısızlar", index=False)
        kw.to_excel(yaz, sheet_name="İstatistik (KW)", index=False)
        dunn.to_excel(yaz, sheet_name="İstatistik (Dunn)", index=False)
        pd.DataFrame(NOTLAR, columns=["Başlık", "Açıklama"]).to_excel(yaz, sheet_name="Yöntem ve notlar",
                                                                      index=False)
        for ad, ws in yaz.sheets.items():
            bicimlendir(ws)
        for ad in ["İstatistik (KW)", "İstatistik (Dunn)"]:
            p_bicimi(yaz.sheets[ad], ["p (ham)", "p (BH-FDR)"])
        for satir in yaz.sheets["Yöntem ve notlar"].iter_rows(min_row=2):
            satir[1].alignment = Alignment(wrap_text=True, vertical="top")
        yaz.sheets["Yöntem ve notlar"].column_dimensions["B"].width = 110

    # --- KONTROLLER ---
    print(f"Tüm proteinler: {len(tum)} satır | benzersiz LOC: {tum['LOC'].nunique()}")
    print(f"Başarısızlar sayfası: {len(basarisiz)} satır")
    print("\nAile özeti:\n", ozet.drop(columns=["Literatüre göre tipik konum (hesaplanmadı)"]).to_string(index=False))
    print("\nKruskal-Wallis (F-box, PPR, P450):\n", kw.to_string(index=False))
    if len(dunn):
        print("\nDunn post-hoc:\n", dunn.to_string(index=False))
    print(f"\nKaydedildi: {EXCEL}")


if __name__ == "__main__":
    main()
