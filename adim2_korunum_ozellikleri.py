"""
ADIM 2 — Evrimsel korunum özellikleri
=====================================

NE YAPAR?
    Adım 1'deki kodon hizalamasından iki tablo üretir:

    1) Pozisyon tablosu   -> sonuclar/<GEN>_pozisyon_korunum.csv
       İnsan genindeki her nükleotid için 6 türde o pozisyonda hangi nükleotid
       ve amino asit olduğunu ve korunum skorunu gösterir.

    2) Mutasyon tablosu   -> sonuclar/<GEN>_mutasyon_ozellikleri.csv
       Gendeki olası her tek harf değişimi (her pozisyonda 3 seçenek) için
       modelin kullanacağı sayıları (özellikleri) içerir.

FİKİR:
    Bir pozisyon milyonlarca yıldır bütün türlerde aynı kalmışsa önemlidir,
    oradaki mutasyon büyük ihtimalle zararlıdır. Türler arasında değişiyorsa
    esnektir, oradaki mutasyon büyük ihtimalle zararsızdır.

KORUNUM SKORU ÖRNEĞİ:
    Diğer 5 türden 4'ünde insanla aynı amino asit varsa  aa_korunum = 4/5 = 0.8

KULLANIM:
    python adim2_korunum_ozellikleri.py

GEREKSİNİMLER:
    pandas, biopython
"""
import math
import os

import pandas as pd
from Bio.Align import substitution_matrices
from Bio.Seq import Seq
from Bio.SeqUtils import seq3
from Bio.SeqUtils.ProtParamData import kd as HIDROFOBIKLIK  # Kyte-Doolittle ölçeği

from adim1_kodon_hizalama import fasta_oku

# ---------------------------------------------------------------------------
# Ayarlar
# ---------------------------------------------------------------------------
KLASOR = os.path.dirname(os.path.abspath(__file__))
GENLER = {
    "HBB": os.path.join(KLASOR, "veri", "HBB_kodon_hizalama.fasta"),
    "BRCA1": os.path.join(KLASOR, "veri", "BRCA1_kodon_hizalama.fasta"),
}
SONUC_KLASORU = os.path.join(KLASOR, "sonuclar")

INSAN = "Homo_sapiens"
TURKCE_AD = {
    "Homo_sapiens": "insan", "Pan_troglodytes": "sempanze", "Mus_musculus": "fare",
    "Bos_taurus": "inek", "Sus_scrofa": "domuz", "Equus_caballus": "at",
}
PENCERE = 5  # bölgesel korunum için mutasyonun 5 kodon öncesine ve sonrasına bakılır

# ---------------------------------------------------------------------------
# Modelin kullanacağı özellikler
# ---------------------------------------------------------------------------
# A) Evrimsel korunum: modelin temeli
KORUNUM_OZELLIKLERI = [
    "aa_korunum",             # diğer 5 türün kaçında insanla aynı amino asit var (0-1)
    "nt_korunum",             # diğer 5 türün kaçında insanla aynı nükleotid var (0-1)
    "aa_korunum_bolgesel",    # ±5 kodonluk bölgenin ortalama aa_korunum değeri
    "aa_benzerlik",           # diğer türlerin amino asitleri insanınkine ne kadar benziyor
    "mutant_aa_baska_turde",  # mutant amino asit başka bir türde doğal olarak var mı (1/0)
    "mutant_nt_baska_turde",  # mutant nükleotid başka bir türde doğal olarak var mı (1/0)
]
# B) Mutasyonun türü (1 = evet, 0 = hayır)
MUTASYON_TURU = ["tur_sinonim", "tur_missense", "tur_nonsense", "tur_start_kaybi", "tur_stop_kaybi"]
# C) Yardımcı ölçüler: mutasyon amino asidi ne kadar değiştiriyor?
YARDIMCI_OZELLIKLER = ["blosum62", "grantham", "hidrofobiklik_farki", "yuk_farki"]

MODEL_A = KORUNUM_OZELLIKLERI + MUTASYON_TURU   # sadece evrimsel korunum
MODEL_B = MODEL_A + YARDIMCI_OZELLIKLER         # korunum + yardımcı ölçüler

# ---------------------------------------------------------------------------
# Biyokimya tabloları
# ---------------------------------------------------------------------------
# BLOSUM62: evrimde hangi amino asit değişimlerinin sık görüldüğünden çıkarılmış tablo.
# Pozitif = sık görülen (zararsıza yakın) değişim, negatif = nadir (zararlıya yakın) değişim.
BLOSUM62 = substitution_matrices.load("BLOSUM62")

# Grantham (1974): her amino asidin bileşim (c), polarite (p) ve hacim (v) değerleri
GRANTHAM_DEGERLERI = {
    "S": (1.42, 9.2, 32), "R": (0.65, 10.5, 124), "L": (0.00, 4.9, 111),
    "P": (0.39, 8.0, 32.5), "T": (0.71, 8.6, 61), "A": (0.00, 8.1, 31),
    "V": (0.00, 5.9, 84), "G": (0.74, 9.0, 3), "I": (0.00, 5.2, 111),
    "F": (0.00, 5.2, 132), "Y": (0.20, 6.2, 136), "C": (2.75, 5.5, 55),
    "H": (0.58, 10.4, 96), "Q": (0.89, 10.5, 85), "N": (1.33, 11.6, 56),
    "K": (0.33, 11.3, 119), "D": (1.38, 13.0, 54), "E": (0.92, 12.3, 83),
    "M": (0.00, 5.7, 105), "W": (0.13, 5.4, 170),
}

# Elektrik yükü: Lys ve Arg pozitif, Asp ve Glu negatif, diğerleri nötr
YUK = {"K": 1, "R": 1, "D": -1, "E": -1}


# ---------------------------------------------------------------------------
# Küçük yardımcı fonksiyonlar
# ---------------------------------------------------------------------------
def tur_adi(baslik):
    """'Homo_sapiens_NM_007294.4' ya da 'Homo_sapiens|NM_000518.5' -> 'Homo_sapiens'"""
    parcalar = baslik.replace("|", "_").split("_")
    return parcalar[0] + "_" + parcalar[1]


def hizalamayi_oku(dosya):
    """Hizalamayı okur; insan dizisini ve diğer türlerin [(ad, dizi), ...] listesini döndürür."""
    insan_dizisi = None
    diger_turler = []
    for baslik, dizi in fasta_oku(dosya):
        tur = tur_adi(baslik)
        if tur == INSAN:
            insan_dizisi = dizi
        else:
            diger_turler.append((TURKCE_AD.get(tur, tur), dizi))
    return insan_dizisi, diger_turler


def amino_asit(kodon):
    """3 harflik kodonu amino aside çevirir: 'TGT' -> 'C'. Stop kodonu '*', boşluk '-' olur."""
    if kodon == "---":
        return "-"
    return str(Seq(kodon).translate())


def korunum_orani(insan_harfi, diger_harfler):
    """Diğer türlerden kaçında insanla aynı harf var? 0 ile 1 arası bir sayı döndürür."""
    ayni = sum(1 for harf in diger_harfler if harf == insan_harfi)
    return ayni / len(diger_harfler)


def grantham(aa1, aa2):
    """İki amino asit arasındaki fizikokimyasal uzaklık. 0 = aynı, 215 = en farklı."""
    if aa1 == aa2:
        return 0
    c1, p1, v1 = GRANTHAM_DEGERLERI[aa1]
    c2, p2, v2 = GRANTHAM_DEGERLERI[aa2]
    toplam = 1.833 * (c1 - c2) ** 2 + 0.1018 * (p1 - p2) ** 2 + 0.000399 * (v1 - v2) ** 2
    return round(50.723 * math.sqrt(toplam))


def mutasyon_turu(kodon_no, insan_aa, mutant_aa):
    """Mutasyonun proteine etkisine göre türünü belirler."""
    if kodon_no == 1 and mutant_aa != "M":
        return "start_kaybi"   # başlangıç kodonu (ATG) bozuldu
    if insan_aa == "*":
        return "sinonim" if mutant_aa == "*" else "stop_kaybi"  # stop kodonu kayboldu
    if mutant_aa == "*":
        return "nonsense"      # erken stop: protein kısa kalır
    if mutant_aa == insan_aa:
        return "sinonim"       # amino asit değişmedi (sessiz mutasyon)
    return "missense"          # amino asit değişti


def protein_adi(insan_aa, mutant_aa, kodon_no, tur):
    """Mutasyonun protein düzeyindeki standart (HGVS) adı, ör. p.Cys61Gly"""
    eski = "Ter" if insan_aa == "*" else seq3(insan_aa)
    yeni = "Ter" if mutant_aa == "*" else seq3(mutant_aa)
    if tur == "sinonim":
        return f"p.{eski}{kodon_no}="
    if tur == "start_kaybi":
        return "p.Met1?"
    if tur == "stop_kaybi":
        return f"p.Ter{kodon_no}{yeni}extTer?"
    return f"p.{eski}{kodon_no}{yeni}"


# ---------------------------------------------------------------------------
# 1) Pozisyon tablosu
# ---------------------------------------------------------------------------
def pozisyon_tablosu(gen):
    """İnsan genindeki her nükleotid için türlerdeki harfleri ve korunum skorlarını hesaplar."""
    insan, diger_turler = hizalamayi_oku(GENLER[gen])

    # İnsanda harf olan sütunlar. İnsanda boşluk olan sütunlar başka türlerin fazladan
    # amino asitleridir; insan geninde karşılıkları olmadığı için atlanır.
    insan_sutunlari = [s for s, harf in enumerate(insan) if harf != "-"]
    kodon_sayisi = len(insan_sutunlari) // 3

    # --- Kodon (amino asit) düzeyinde korunum ---
    kodon_satirlari = []
    for k in range(kodon_sayisi):
        sutunlar = insan_sutunlari[3 * k:3 * k + 3]  # bu kodonun 3 sütunu
        insan_kodon = "".join(insan[s] for s in sutunlar)
        insan_aa = amino_asit(insan_kodon)

        satir = {"kodon_no": k + 1, "insan_kodon": insan_kodon, "aa_insan": insan_aa}
        diger_aa = []
        for tur, dizi in diger_turler:
            aa = amino_asit("".join(dizi[s] for s in sutunlar))
            satir["aa_" + tur] = aa
            diger_aa.append(aa)

        bosluksuz = [aa for aa in diger_aa if aa != "-"]
        satir["aa_korunum"] = korunum_orani(insan_aa, diger_aa)
        # insan amino asidi ile diğer türlerinki arasındaki ortalama BLOSUM62 benzerliği
        if bosluksuz:
            satir["aa_benzerlik"] = round(sum(BLOSUM62[insan_aa, aa] for aa in bosluksuz) / len(bosluksuz), 2)
        else:
            satir["aa_benzerlik"] = 0
        satir["diger_turlerdeki_aa"] = "".join(sorted(set(bosluksuz)))
        kodon_satirlari.append(satir)

    kodonlar = pd.DataFrame(kodon_satirlari)

    # --- Bölgesel korunum: kendisi + 5 önceki + 5 sonraki kodonun ortalaması ---
    kodonlar["aa_korunum_bolgesel"] = (
        kodonlar["aa_korunum"]
        .rolling(2 * PENCERE + 1, center=True, min_periods=1)
        .mean()
        .round(3)
    )

    # --- Nükleotid düzeyinde korunum ---
    nt_satirlari = []
    for i, s in enumerate(insan_sutunlari):
        satir = {
            "gen": gen,
            "c_pos": i + 1,                   # CDS'teki pozisyon (c.1, c.2, ...)
            "kodon_no": i // 3 + 1,
            "kodon_ici_pozisyon": i % 3 + 1,  # kodonun 1., 2. ya da 3. harfi
            "nt_insan": insan[s],
        }
        diger_nt = []
        for tur, dizi in diger_turler:
            satir["nt_" + tur] = dizi[s]
            diger_nt.append(dizi[s])
        satir["nt_korunum"] = korunum_orani(insan[s], diger_nt)
        satir["diger_turlerdeki_nt"] = "".join(sorted(set(n for n in diger_nt if n != "-")))
        nt_satirlari.append(satir)

    # Her nükleotid satırına ait olduğu kodonun bilgilerini ekle
    return pd.DataFrame(nt_satirlari).merge(kodonlar, on="kodon_no")


# ---------------------------------------------------------------------------
# 2) Mutasyon tablosu
# ---------------------------------------------------------------------------
def mutasyon_tablosu(pozisyonlar):
    """Her pozisyonda 3 olası tek harf değişimini üretir ve özelliklerini hesaplar."""
    satirlar = []
    for _, p in pozisyonlar.iterrows():
        for mutant_nt in "ACGT":
            if mutant_nt == p["nt_insan"]:
                continue  # aynı harf mutasyon değildir

            # Mutant kodonu oluştur: kodondaki ilgili harfi değiştir
            kodon = list(p["insan_kodon"])
            kodon[p["kodon_ici_pozisyon"] - 1] = mutant_nt
            mutant_kodon = "".join(kodon)

            insan_aa = p["aa_insan"]
            mutant_aa = amino_asit(mutant_kodon)
            tur = mutasyon_turu(p["kodon_no"], insan_aa, mutant_aa)

            # Yardımcı ölçüler: amino asit ne kadar değişiyor?
            if tur in ("missense", "start_kaybi"):
                blosum = int(BLOSUM62[insan_aa, mutant_aa])
                gran = grantham(insan_aa, mutant_aa)
                hidro = round(HIDROFOBIKLIK[mutant_aa] - HIDROFOBIKLIK[insan_aa], 2)
                yuk = YUK.get(mutant_aa, 0) - YUK.get(insan_aa, 0)
            elif tur == "sinonim":
                blosum, gran, hidro, yuk = 4, 0, 0.0, 0     # amino asit değişmiyor
            else:
                blosum, gran, hidro, yuk = -4, 215, 0.0, 0  # nonsense / stop kaybı: en ağır değişim

            satirlar.append({
                "gen": p["gen"],
                "hgvs_c": f"c.{p['c_pos']}{p['nt_insan']}>{mutant_nt}",          # ör. c.181T>G
                "hgvs_p": protein_adi(insan_aa, mutant_aa, p["kodon_no"], tur),  # ör. p.Cys61Gly
                "c_pos": p["c_pos"],
                "ref": p["nt_insan"],
                "alt": mutant_nt,
                "kodon_no": p["kodon_no"],
                "insan_kodon": p["insan_kodon"],
                "mutant_kodon": mutant_kodon,
                "insan_aa": insan_aa,
                "mutant_aa": mutant_aa,
                "mutasyon_turu": tur,
                # A) evrimsel korunum
                "aa_korunum": p["aa_korunum"],
                "nt_korunum": p["nt_korunum"],
                "aa_korunum_bolgesel": p["aa_korunum_bolgesel"],
                "aa_benzerlik": p["aa_benzerlik"],
                "mutant_aa_baska_turde": int(mutant_aa in p["diger_turlerdeki_aa"]),
                "mutant_nt_baska_turde": int(mutant_nt in p["diger_turlerdeki_nt"]),
                # B) mutasyon türü
                "tur_sinonim": int(tur == "sinonim"),
                "tur_missense": int(tur == "missense"),
                "tur_nonsense": int(tur == "nonsense"),
                "tur_start_kaybi": int(tur == "start_kaybi"),
                "tur_stop_kaybi": int(tur == "stop_kaybi"),
                # C) yardımcı ölçüler
                "blosum62": blosum,
                "grantham": gran,
                "hidrofobiklik_farki": hidro,
                "yuk_farki": yuk,
            })
    return pd.DataFrame(satirlar)


# ---------------------------------------------------------------------------
# Çalıştırma
# ---------------------------------------------------------------------------
def ozet_yazdir(gen, pozisyonlar, mutasyonlar):
    kodonlar = pozisyonlar.drop_duplicates("kodon_no")
    kodonlar = kodonlar[kodonlar["aa_insan"] != "*"]  # stop kodonu hariç
    tam_korunmus = (kodonlar["aa_korunum"] == 1).mean() * 100
    print(f"{gen}: {len(kodonlar)} amino asit, {len(mutasyonlar)} olası mutasyon")
    print(f"   6 türde de aynı olan amino asitlerin oranı: %{tam_korunmus:.1f}")
    print(f"   mutasyon türleri: {mutasyonlar['mutasyon_turu'].value_counts().to_dict()}")


if __name__ == "__main__":
    os.makedirs(SONUC_KLASORU, exist_ok=True)
    for gen in GENLER:
        pozisyonlar = pozisyon_tablosu(gen)
        mutasyonlar = mutasyon_tablosu(pozisyonlar)
        pozisyonlar.to_csv(os.path.join(SONUC_KLASORU, f"{gen}_pozisyon_korunum.csv"), index=False)
        mutasyonlar.to_csv(os.path.join(SONUC_KLASORU, f"{gen}_mutasyon_ozellikleri.csv"), index=False)
        ozet_yazdir(gen, pozisyonlar, mutasyonlar)
