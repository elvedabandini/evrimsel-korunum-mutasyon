"""
ADIM 1 — Kodon hizalaması
=========================

NE YAPAR?
    Türlerin DNA dizilerini, kodonları (3 harflik kelimeleri) birbirinin tam
    karşısına gelecek şekilde hizalar.

NEDEN GEREKLİ?
    DNA 3 harflik kelimelerden (kodonlardan) oluşur. Clustal Omega nükleotid
    modunda boşluğu (-) bazen bir kodonun ortasına koyar. O zaman o bölgedeki
    harfler kayar ve insanın amino asidi diğer türün yanlış amino asidiyle
    karşılaştırılır. Bu da korunum skorunu bozar. BRCA1'de 57 kodon böyle
    kaymıştı.

NASIL ÇÖZER?
    1. Her türün DNA dizisini proteine çevirir.
    2. Proteinleri Clustal Omega ile hizalar (başlangıç Met'i bütün türlerde
       sabit tutulur).
    3. Hizalanmış proteindeki her amino asidin yerine o türün kendi kodonunu,
       her boşluğun yerine '---' koyar.
    Böylece boşluklar hep 3'ün katı olur ve kodonlar hep hizalı kalır.
    (Bu yöntem literatürde PAL2NAL / TranslatorX araçlarının da kullandığı yöntemdir.)

KULLANIM:
    python adim1_kodon_hizalama.py veri/BRCA1_clustalo_nukleotid.fasta veri/BRCA1_kodon_hizalama.fasta
    python adim1_kodon_hizalama.py veri/HBB_CDS_diziler.fasta veri/HBB_kodon_hizalama.fasta

GEREKSİNİMLER:
    clustalo programı   (Colab'da: !apt-get -qq install -y clustalo)
    biopython           (Colab'da: !pip -q install biopython)
"""
import os
import subprocess
import sys
import tempfile

from Bio.Seq import Seq


# ---------------------------------------------------------------------------
# FASTA dosyası okuma ve yazma
# ---------------------------------------------------------------------------
def fasta_oku(dosya_yolu):
    """FASTA dosyasını okur ve [(isim, dizi), ...] listesi döndürür."""
    kayitlar = []
    with open(dosya_yolu) as dosya:
        for satir in dosya:
            satir = satir.strip()
            if not satir:
                continue
            if satir.startswith(">"):
                # '>' ile başlayan satır dizinin adıdır: yeni bir kayıt başlat
                kayitlar.append([satir[1:], ""])
            else:
                # diğer satırlar dizinin kendisidir: son kaydın sonuna ekle
                kayitlar[-1][1] += satir.upper()
    return [(isim, dizi) for isim, dizi in kayitlar]


def fasta_yaz(dosya_yolu, kayitlar, satir_uzunlugu=60):
    """[(isim, dizi), ...] listesini FASTA dosyasına yazar (satır başına 60 harf)."""
    with open(dosya_yolu, "w") as dosya:
        for isim, dizi in kayitlar:
            dosya.write(">" + isim + "\n")
            for i in range(0, len(dizi), satir_uzunlugu):
                dosya.write(dizi[i:i + satir_uzunlugu] + "\n")


# ---------------------------------------------------------------------------
# Kontrol 1: dizi tam ve doğru bir kodlayan dizi (CDS) mi?
# ---------------------------------------------------------------------------
def cds_kontrol(isim, cds):
    """
    Dizi ATG ile başlıyor mu, stop kodonuyla bitiyor mu, ortasında stop kodonu
    var mı kontrol eder. Sorun yoksa proteini döndürür (stop işareti olmadan).
    """
    if len(cds) % 3 != 0:
        raise ValueError(f"{isim}: uzunluk 3'ün katı değil ({len(cds)} nükleotid)")
    if not cds.startswith("ATG"):
        raise ValueError(f"{isim}: ATG (başlangıç kodonu) ile başlamıyor")

    protein = str(Seq(cds).translate())  # Biopython DNA'yı proteine çevirir
    if not protein.endswith("*"):        # '*' = stop kodonu
        raise ValueError(f"{isim}: stop kodonuyla bitmiyor")
    if "*" in protein[:-1]:
        raise ValueError(f"{isim}: dizinin ortasında stop kodonu var (yanlış izoform olabilir)")
    return protein[:-1]


# ---------------------------------------------------------------------------
# Kontrol 2: hizalamada kaç insan kodonunun karşısı kaymış?
# ---------------------------------------------------------------------------
def kayan_kodon_sayisi(kayitlar, insan="Homo_sapiens"):
    """
    İnsanın her kodonunun karşısına gelen 3 harfe bakar. Bu 3 harf diğer türün
    kendi okuma çerçevesinde gerçek bir kodon değilse (yani bir kodonun ortasından
    başlıyorsa ya da arada boşluk varsa) o kodonu "kaymış" sayar.
    """
    insan_dizisi = [dizi for isim, dizi in kayitlar if isim.startswith(insan)][0]
    # insanda harf olan (boşluk olmayan) sütunlar
    insan_sutunlari = [s for s, harf in enumerate(insan_dizisi) if harf != "-"]

    kayan_kodonlar = set()
    for isim, dizi in kayitlar:
        if isim.startswith(insan):
            continue

        # Her sütunda bu türün kaçıncı harfinde olduğumuzu bul (boşlukta None)
        harf_sirasi = []
        sayac = 0
        for harf in dizi:
            if harf == "-":
                harf_sirasi.append(None)
            else:
                harf_sirasi.append(sayac)
                sayac += 1

        for k in range(0, len(insan_sutunlari), 3):
            sutunlar = insan_sutunlari[k:k + 3]
            if all(dizi[s] == "-" for s in sutunlar):
                continue  # tamamen boşluk: bu türde o kodon yok, kayma sayılmaz
            sira = [harf_sirasi[s] for s in sutunlar]
            # Gerçek kodon: 3 harf ardışık olmalı ve kodonun başından (0, 3, 6, ...) başlamalı
            gercek_kodon = (None not in sira
                            and sira[0] % 3 == 0
                            and sira[1] == sira[0] + 1
                            and sira[2] == sira[0] + 2)
            if not gercek_kodon:
                kayan_kodonlar.add(k // 3)
    return len(kayan_kodonlar)


# ---------------------------------------------------------------------------
# Ana iş: kodon hizalaması
# ---------------------------------------------------------------------------
def kodon_hizalamasi_yap(girdi_dosyasi, cikti_dosyasi, clustalo="clustalo"):
    kayitlar = fasta_oku(girdi_dosyasi)

    # 1) Boşlukları sil, diziyi kontrol et ve proteine çevir.
    #    Başlangıç kodonu (ATG = Met) bütün türlerde aynı işi yaptığı için hizalamaya
    #    katılmaz, sonra en başa sabit olarak eklenir. Böylece Clustal Omega başlangıç
    #    Met'ini başka bir amino asidin karşısına koyamaz.
    cds = {}
    proteinler = {}
    for isim, dizi in kayitlar:
        cds[isim] = dizi.replace("-", "")
        proteinler[isim] = cds_kontrol(isim, cds[isim])[1:]  # ilk Met hariç

    # 2) Proteinleri Clustal Omega ile hizala (geçici bir klasörde)
    with tempfile.TemporaryDirectory() as gecici_klasor:
        protein_dosyasi = os.path.join(gecici_klasor, "proteinler.fasta")
        hizali_dosya = os.path.join(gecici_klasor, "proteinler_hizali.fasta")
        fasta_yaz(protein_dosyasi, proteinler.items())
        subprocess.run(
            [clustalo, "-i", protein_dosyasi, "-o", hizali_dosya,
             "--seqtype=Protein", "--outfmt=fa", "--force"],
            check=True,
        )
        hizali_proteinler = dict(fasta_oku(hizali_dosya))

    # 3) Geri çeviri: her amino asidin yerine o türün kendi kodonunu koy
    sonuc = []
    for isim, _ in kayitlar:  # dosyadaki tür sırası korunur
        kodonlar = [cds[isim][:3]]  # en başa başlangıç kodonu (ATG)
        kodon_no = 1
        for aa in hizali_proteinler[isim]:
            if aa == "-":
                kodonlar.append("---")  # protein boşluğu = 3 nükleotidlik boşluk
            else:
                kodon = cds[isim][3 * kodon_no:3 * kodon_no + 3]
                # güvenlik kontrolü: kodon gerçekten bu amino aside mi karşılık geliyor?
                assert str(Seq(kodon).translate()) == aa
                kodonlar.append(kodon)
                kodon_no += 1
        kodonlar.append(cds[isim][-3:])  # en sona stop kodonu
        sonuc.append((isim, "".join(kodonlar)))

    fasta_yaz(cikti_dosyasi, sonuc)
    return kayitlar, sonuc


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Kullanım: python adim1_kodon_hizalama.py girdi.fasta cikti.fasta")

    girdi, cikti = sys.argv[1], sys.argv[2]
    once, sonra = kodon_hizalamasi_yap(girdi, cikti)

    print(f"{len(sonra)} tür hizalandı -> {cikti}")
    # Girdi zaten bir hizalamaysa (bütün diziler aynı uzunlukta) önce/sonra karşılaştır
    if len({len(dizi) for _, dizi in once}) == 1:
        print(f"Kayan kodon sayısı: önce {kayan_kodon_sayisi(once)}, sonra {kayan_kodon_sayisi(sonra)}")
    else:
        print(f"Kayan kodon sayısı: {kayan_kodon_sayisi(sonra)}")
