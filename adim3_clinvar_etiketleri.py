"""
ADIM 3 — ClinVar etiketleri
===========================

NE YAPAR?
    ClinVar'dan indirilen varyant listelerini okur, model için uygun olanları
    seçer ve adım 2'nin mutasyon tablosuyla eşleştirir. Sonuçta modelin
    eğitileceği tablo çıkar:

        sonuclar/egitim_verisi.csv
        Her satır bir mutasyon: adım 2'deki özellikleri + etiketi
        (1 = zararlı, 0 = zararsız)

HANGİ VARYANTLAR SEÇİLİYOR?
    1. Sadece kodlayan bölgedeki tek harf değişimleri (ör. c.181T>G).
       İntron ve UTR varyantları (ör. c.80+1G>A, c.*353G>A) dışarıda kalır,
       çünkü korunum tablomuz sadece kodlayan bölge için.
    2. Sadece sınıfı kesin olanlar:
         Pathogenic, Likely pathogenic  -> 1 (zararlı)
         Benign, Likely benign          -> 0 (zararsız)
    3. İnceleme durumu en az bir yıldız olanlar. "no assertion criteria provided"
       (gerekçe belirtilmemiş) kayıtlar dışarıda kalır.

KULLANIM:
    python adim3_clinvar_etiketleri.py

GEREKSİNİMLER:
    pandas (ve adım 2'nin çıktıları: sonuclar/<GEN>_mutasyon_ozellikleri.csv)
"""
import os

import pandas as pd

KLASOR = os.path.dirname(os.path.abspath(__file__))
CLINVAR_DOSYALARI = {
    "HBB": os.path.join(KLASOR, "veri", "HBB_clinvar.tsv"),
    "BRCA1": os.path.join(KLASOR, "veri", "BRCA1_clinvar.tsv"),
}
SONUC_KLASORU = os.path.join(KLASOR, "sonuclar")

# ClinVar sınıfı -> etiket
ETIKETLER = {
    "Pathogenic": 1,
    "Likely pathogenic": 1,
    "Pathogenic/Likely pathogenic": 1,
    "Benign": 0,
    "Likely benign": 0,
    "Benign/Likely benign": 0,
}

# Kodlayan bölgedeki tek harf değişimi, ör. "NM_007294.4(BRCA1):c.181T>G (p.Cys61Gly)"
#   (\w+)      -> gen adı (BRCA1)
#   (\d+)      -> CDS pozisyonu (181)
#   ([ACGT])   -> eski harf (T) ve yeni harf (G)
# c.*353 (UTR), c.-20 (UTR) ya da c.80+1 (intron) gibi adlar bu kalıba uymaz.
KALIP = r"^NM_\d+\.\d+\((\w+)\):c\.(\d+)([ACGT])>([ACGT])(?:\s|$)"


def clinvar_oku(gen):
    """ClinVar dosyasını okur, modele uygun varyantları seçer ve etiketler."""
    # index_col=False: ClinVar dosyasında satır sonlarında fazladan bir sekme var;
    # bu ayar olmazsa sütunlar bir sağa kayar.
    tablo = pd.read_csv(CLINVAR_DOSYALARI[gen], sep="\t", dtype=str, index_col=False)
    toplam = len(tablo)

    # 1) Kodlayan bölgedeki tek harf değişimlerini bul
    parcalar = tablo["Name"].str.extract(KALIP)
    parcalar.columns = ["gen_adi", "c_pos", "ref", "alt"]
    tablo = tablo.join(parcalar)
    tablo = tablo[tablo["gen_adi"] == gen]
    kodlayan = len(tablo)

    # 2) Sınıfı kesin olanları etiketle.
    #    "Pathogenic; other" gibi ek bilgileri at, sadece ilk kısma bak.
    tablo["sinif"] = tablo["Germline classification"].str.split(";").str[0].str.strip()
    tablo = tablo[tablo["sinif"].isin(ETIKETLER)].copy()
    tablo["etiket"] = tablo["sinif"].map(ETIKETLER)

    # 3) Gerekçesi belirtilmemiş (0 yıldızlı) kayıtları çıkar
    tablo = tablo[tablo["Germline review status"] != "no assertion criteria provided"]

    # Eşleştirme anahtarı: adım 2'deki hgvs_c ile aynı biçim, ör. c.181T>G
    tablo["hgvs_c"] = "c." + tablo["c_pos"] + tablo["ref"] + ">" + tablo["alt"]
    tablo = tablo.drop_duplicates("hgvs_c")

    print(f"{gen}: ClinVar'da {toplam} varyant -> kodlayan bölgede {kodlayan} "
          f"-> kesin sınıflı ve en az 1 yıldızlı {len(tablo)}")
    return tablo[["hgvs_c", "sinif", "Germline review status", "etiket"]].rename(
        columns={"sinif": "clinvar_sinifi", "Germline review status": "inceleme_durumu"})


def egitim_verisi_olustur():
    """Her gen için ClinVar etiketlerini adım 2'nin mutasyon tablosuyla birleştirir."""
    parcalar = []
    for gen in CLINVAR_DOSYALARI:
        etiketler = clinvar_oku(gen)
        ozellikler = pd.read_csv(os.path.join(SONUC_KLASORU, f"{gen}_mutasyon_ozellikleri.csv"))
        birlesik = ozellikler.merge(etiketler, on="hgvs_c", how="inner")

        # Kontrol: ClinVar'daki her varyant tablomuzda bulunmalı.
        # Bulunmuyorsa referans harf ya da numaralandırma uyuşmuyor demektir.
        eslesmeyen = set(etiketler["hgvs_c"]) - set(birlesik["hgvs_c"])
        if eslesmeyen:
            print(f"   UYARI: {len(eslesmeyen)} varyant tabloyla eşleşmedi: {sorted(eslesmeyen)[:5]}")
        parcalar.append(birlesik)

    veri = pd.concat(parcalar, ignore_index=True)
    veri.to_csv(os.path.join(SONUC_KLASORU, "egitim_verisi.csv"), index=False)
    return veri


if __name__ == "__main__":
    veri = egitim_verisi_olustur()
    print(f"\nEğitim verisi: {len(veri)} mutasyon -> sonuclar/egitim_verisi.csv")
    ozet = pd.crosstab([veri["gen"], veri["mutasyon_turu"]], veri["etiket"].map({1: "zararlı", 0: "zararsız"}))
    print(ozet)
