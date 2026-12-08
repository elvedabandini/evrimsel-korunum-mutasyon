# Evrimsel Korunuma Dayalı Mutasyon Risk Tahmini (HBB ve BRCA1)

Bu proje, HBB ve BRCA1 genlerindeki bir mutasyonun zararlı olup olmadığını
**evrimsel korunum** bilgisiyle tahmin eden bir makine öğrenmesi modeli geliştirir.

**Web sitesi:** https://evrimsel-korunum-mutasyon.vercel.app

## Temel fikir

Aynı geni 6 türde (insan, şempanze, fare, inek, domuz, at) alt alta dizeriz.
Bir pozisyon milyonlarca yıldır bütün türlerde aynı kalmışsa önemlidir ve oradaki
mutasyon büyük ihtimalle zararlıdır. Türler arasında değişiyorsa esnektir ve oradaki
mutasyon büyük ihtimalle zararsızdır.

BRCA1 proteininden örnek:

```
                61               871
                 ↓                ↓
İnsan      KGPSQ C PLCKN    RQSFA P FSNPG
Şempanze   KGPSQ C PLCKN    RQSFA L FSNPG
Fare       KGPSQ C PLCKN    RQSFA L FSKPR
İnek       KGPSQ C PLCKN    RQTFA L FSNPG
Domuz      KGPSQ C PLCKN    RQTFA L FSNPA
At         KGPSQ C PLCKN    RQSFA L FSNPG
```

- 61. pozisyonda 6 türün hepsinde C var, yani pozisyon tamamen korunmuş. Buradaki
  Cys61Gly bilinen zararlı bir mutasyondur.
- 871. pozisyonda insanda P, diğer 5 türde L var, yani pozisyon değişken. Pro871Leu
  bilinen zararsız bir varyanttır.

## Akış

```
 6 türün CDS dizileri (NCBI)
            │
            ▼
 Clustal Omega hizalaması
            │
            ▼
 ADIM 1  adim1_kodon_hizalama.py        Kodonları birbirinin tam karşısına getirir
            │
            ▼
 ADIM 2  adim2_korunum_ozellikleri.py   Her pozisyonun korunum skorunu ve olası her
            │                           mutasyonun özelliklerini hesaplar
            ▼
 ADIM 3  adim3_clinvar_etiketleri.py    ClinVar'dan zararlı / zararsız olduğu bilinen
            │                           mutasyonları alıp özellik tablosuyla eşleştirir
            │
            ▼
 ADIM 4  adim4_model_egitimi.py        Random Forest: korunum ile zararlılık arasındaki
            │                           ilişkiyi öğrenir, başarısını ölçer
            │
            ▼
 ADIM 5  index.html + web/              Web sitesi (Vercel): kullanıcının girdiği mutasyona
         adim5_uygulama.py              Model A'nın risk skorunu gösterir. Python dosyası
                                        aynı arayüzün Streamlit sürümüdür.
```

## Dosyalar

| Dosya | Görevi |
|---|---|
| `adim1_kodon_hizalama.py` | Hizalamayı kodon düzeyinde düzeltir |
| `adim2_korunum_ozellikleri.py` | Korunum skorlarını ve mutasyon özelliklerini hesaplar |
| `adim3_clinvar_etiketleri.py` | ClinVar etiketlerini seçer ve özellik tablosuyla eşleştirir |
| `veri/BRCA1_clinvar.tsv`, `veri/HBB_clinvar.tsv` | ClinVar'dan indirilen varyant listeleri (4 Aralık 2026) |
| `sonuclar/egitim_verisi.csv` | Modelin eğitileceği tablo: özellikler + etiket (1 = zararlı, 0 = zararsız) |
| `adim4_model_egitimi.py` | Random Forest modelini eğitir, çapraz doğrulamayla başarısını ölçer |
| `sonuclar/model_basarisi.csv` | Başarı tablosu (AUC, doğruluk, duyarlılık, özgüllük) |
| `sonuclar/capraz_dogrulama_tahminleri.csv` | Her ClinVar mutasyonu için, onu eğitimde görmemiş modelin skoru |
| `sonuclar/roc_egrisi.png`, `sonuclar/ozellik_onemi.png` | Rapor için grafikler |
| `sonuclar/*_risk_skorlari.csv` | Gendeki olası her tek harf mutasyonunun risk skoru (0–1, Model A) |
| `modeller/model_A.joblib`, `modeller/model_B.joblib` | Tüm veriyle eğitilmiş son modeller |
| `index.html` | Web sitesinin sayfası (Vercel'de açılan) |
| `web/stil.css` | Web sitesinin görünümü (sade, beyaz tema) |
| `web/uygulama.js` | Web sitesinin çalışma mantığı: tabloları okur, sonucu ve grafiği çizer |
| `adim5_uygulama.py` | Aynı arayüzün Streamlit sürümü (bilgisayarda çalıştırmak için) |
| `.streamlit/config.toml` | Streamlit sürümünün görünümü |
| `veri/BRCA1_clustalo_nukleotid.fasta` | BRCA1 için Clustal Omega çıktısı (6 tür) |
| `veri/HBB_CDS_diziler.fasta` | HBB için 6 türün kodlayan dizileri (CDS) |
| `veri/BRCA1_kodon_hizalama.fasta` | Adım 1'in BRCA1 çıktısı |
| `veri/HBB_kodon_hizalama.fasta` | Adım 1'in HBB çıktısı |
| `sonuclar/*_pozisyon_korunum.csv` | Her nükleotid için 6 türdeki harfler ve korunum skorları |
| `sonuclar/*_mutasyon_ozellikleri.csv` | Olası her tek harf mutasyonu için modelin özellikleri |
| `requirements.txt` | Gerekli Python kütüphaneleri |

Kullanılan NCBI kayıtları:

| Tür | HBB | BRCA1 |
|---|---|---|
| İnsan (*Homo sapiens*) | NM_000518.5 | NM_007294.4 |
| Şempanze (*Pan troglodytes*) | XM_508242.5 | XM_009432080.5 |
| Fare (*Mus musculus*) | NM_001201391.1 | NM_009764.3 |
| İnek (*Bos taurus*) | NM_173917.2 | NM_178573.1 |
| Domuz (*Sus scrofa*) | NM_001144841.1 | XM_013989935.3 |
| At (*Equus caballus*) | NM_001164018.1 | XM_014739961.3 |

## Kodun içinde ne oluyor?

### Adım 1: `adim1_kodon_hizalama.py`

**Sorun:** DNA 3 harflik kelimelerden (kodonlardan) oluşur. Clustal Omega nükleotid
modunda boşluğu bazen bir kodonun ortasına koyar. O zaman harfler kayar ve insanın
amino asidi diğer türün yanlış amino asidiyle karşılaştırılır. BRCA1 hizalamasında
57 kodon böyle kaymıştı.

**Çözüm:** Önce proteinler Clustal Omega ile hizalanır, sonra her amino asidin yerine
o türün kendi kodonu konur. Bu adımdan sonra kayan kodon sayısı 0.

| Fonksiyon | Ne yapar |
|---|---|
| `fasta_oku`, `fasta_yaz` | FASTA dosyası okur ve yazar |
| `cds_kontrol` | Dizinin ATG ile başlayıp stop kodonuyla bittiğini, ortasında stop kodonu olmadığını kontrol eder |
| `kodon_hizalamasi_yap` | DNA'yı proteine çevirir, proteinleri Clustal Omega ile hizalar, sonra kodonlara geri çevirir |
| `kayan_kodon_sayisi` | Hizalamada karşısı kaymış insan kodonlarını sayar |

### Adım 2: `adim2_korunum_ozellikleri.py`

| Fonksiyon | Ne yapar |
|---|---|
| `hizalamayi_oku` | Hizalamayı okur, insan dizisini diğer türlerden ayırır |
| `amino_asit` | Kodonu amino aside çevirir (ör. TGT → C) |
| `korunum_orani` | Diğer 5 türün kaçında insanla aynı harf olduğunu hesaplar (0–1) |
| `pozisyon_tablosu` | Her pozisyon için 6 türdeki harfleri ve korunum skorlarını tabloya döker |
| `mutasyon_turu` | Mutasyonun sinonim, missense, nonsense, start kaybı ya da stop kaybı olduğuna karar verir |
| `mutasyon_tablosu` | Her pozisyonda 3 olası mutasyonu üretir ve özelliklerini hesaplar |
| `grantham` | İki amino asit arasındaki fizikokimyasal uzaklığı hesaplar |
| `protein_adi` | Mutasyonun standart adını yazar (ör. p.Cys61Gly) |

**Korunum skoru örneği:** Diğer 5 türden 4'ünde insanla aynı amino asit varsa
`aa_korunum = 4/5 = 0.8` olur.

### Adım 3: `adim3_clinvar_etiketleri.py`

ClinVar'da arama: `BRCA1[gene]` ve `HBB[gene]`, filtreler: Germline classification =
Pathogenic, Likely pathogenic, Likely benign, Benign; Variation type = Single nucleotide.

Kod bu listelerden şunları seçer:

1. Sadece kodlayan bölgedeki tek harf değişimleri (ör. c.181T>G). İntron ve UTR
   varyantları dışarıda, çünkü korunum tablosu sadece kodlayan bölge için.
2. Pathogenic ve Likely pathogenic → etiket 1 (zararlı). Benign ve Likely benign → etiket 0 (zararsız).
3. İnceleme durumu en az bir yıldız olanlar. Gerekçesi belirtilmemiş kayıtlar dışarıda.

| Fonksiyon | Ne yapar |
|---|---|
| `clinvar_oku` | ClinVar dosyasını okur, yukarıdaki 3 kurala göre seçer ve etiketler |
| `egitim_verisi_olustur` | Etiketleri adım 2'nin mutasyon tablosuyla `hgvs_c` (ör. c.181T>G) üzerinden birleştirir |

| | HBB | BRCA1 |
|---|---|---|
| ClinVar'dan inen varyant | 1.019 | 4.539 |
| Kodlayan bölgedeki tek harf değişimi | 265 | 2.948 |
| Kesin sınıflı ve en az 1 yıldızlı (eğitim verisi) | 220 | 2.923 |
| Tabloyla eşleşmeyen | 0 | 0 |

Eğitim verisindeki dağılım:

| Gen | Mutasyon türü | Zararlı | Zararsız |
|---|---|---|---|
| BRCA1 | missense | 220 | 456 |
| BRCA1 | nonsense | 567 | 0 |
| BRCA1 | sinonim | 3 | 1.670 |
| BRCA1 | start kaybı | 7 | 0 |
| HBB | missense | 74 | 17 |
| HBB | nonsense | 18 | 0 |
| HBB | sinonim | 3 | 100 |
| HBB | start kaybı | 7 | 0 |
| HBB | stop kaybı | 1 | 0 |

İlk gözlem: missense mutasyonlarda zararlıların ortalama `aa_korunum` değeri 0,96,
zararsızların 0,70. Yani zararlı mutasyonlar daha korunmuş pozisyonlarda.

### Adım 4: `adim4_model_egitimi.py`

**Ana model Model A:** sadece evrimsel korunum özellikleri + mutasyon türü. Uygulamadaki
risk skoru bu modelden gelir.

Ana model iki yöntemle karşılaştırılır:

- **Model B:** Model A + yardımcı ölçüler (BLOSUM62, Grantham, hidrofobiklik, yük).
  Biyokimyasal bilginin korunuma ne kadar katkı yaptığını görmek için.
- **Sadece `aa_korunum`:** makine öğrenmesi kullanmadan, sadece korunum skoruna bakmak.
  Makine öğrenmesinin ne kattığını görmek için.

**Başarı nasıl ölçülüyor? (5 katlı çapraz doğrulama)** Veri 5 parçaya bölünür. Model
4 parçayla eğitilip kalan parçada test edilir ve bu 5 kez tekrarlanır. Böylece her
mutasyon, onu hiç görmemiş bir modelle tahmin edilir. Aynı kodondaki mutasyonlar hep
aynı parçaya konur. Yoksa model eğitimde gördüğü pozisyonu testte tanıyıp ezberden
doğru cevap verebilir.

| Fonksiyon | Ne yapar |
|---|---|
| `yeni_model` | Random Forest'ı ayarlarıyla oluşturur (500 ağaç, dengeli sınıf ağırlığı) |
| `capraz_dogrulama` | Her mutasyon için, onu görmemiş bir modelin verdiği zararlılık olasılığını hesaplar |
| `basari_olc` | AUC, doğruluk, duyarlılık ve özgüllüğü hesaplar |
| `roc_grafigi`, `onem_grafigi` | Rapor için grafikleri çizer |

**Ölçüler ne anlama geliyor?**

- **AUC:** Model rastgele seçilen bir zararlı mutasyona, rastgele seçilen bir zararsız
  mutasyondan daha yüksek skor verme olasılığı. 0,5 = yazı tura, 1 = kusursuz.
- **Duyarlılık:** Zararlı mutasyonların yüzde kaçını yakaladı.
- **Özgüllük:** Zararsız mutasyonların yüzde kaçını doğru bildi.

**Sonuçlar (çapraz doğrulama):**

| Veri | Yöntem | AUC | Doğruluk | Duyarlılık | Özgüllük |
|---|---|---|---|---|---|
| Missense, iki gen (n = 767) | Sadece `aa_korunum` | 0,77 | – | – | – |
| | Model A | 0,87 | %79 | %79 | %78 |
| | Model B | 0,90 | %80 | %83 | %79 |
| Missense, BRCA1 (n = 676) | Sadece `aa_korunum` | 0,78 | – | – | – |
| | Model A | 0,88 | %80 | %82 | %79 |
| | Model B | 0,92 | %82 | %86 | %79 |
| Missense, HBB (n = 91) | Sadece `aa_korunum` | 0,77 | – | – | – |
| | Model A | 0,78 | %70 | %70 | %71 |
| | Model B | 0,79 | %71 | %72 | %71 |
| Tüm mutasyonlar (n = 3.143) | Model A | 0,99 | %95 | %92 | %95 |
| | Model B | 0,99 | %95 | %94 | %96 |

Ne gösteriyor?

1. **Korunum tek başına bilgi taşıyor:** Sadece `aa_korunum` skoruyla missense
   mutasyonlarda AUC 0,77.
2. **Makine öğrenmesi korunum bilgisini daha iyi kullanıyor:** Birkaç korunum ölçüsünü
   birleştiren Model A, AUC'yi 0,87'ye çıkarıyor.
3. **Yardımcı ölçüler az bir katkı yapıyor:** Model B 0,90. Yani bilginin büyük kısmı
   zaten evrimsel korunumdan geliyor. Bu yüzden ana model olarak sadece korunum kullanan
   Model A seçildi.
4. Tüm mutasyonlardaki 0,99 yanıltıcı derecede yüksek, çünkü nonsense mutasyonların
   neredeyse hepsi zararlı, sinonimlerin neredeyse hepsi zararsız. Asıl ölçü missense.
5. HBB sonucu belirsiz, çünkü HBB'de sadece 17 zararsız missense örneği var.

![ROC eğrisi](sonuclar/roc_egrisi.png)

![Özelliklerin önemi](sonuclar/ozellik_onemi.png)

Özellik önemi, Random Forest'ın karar verirken her özelliği ne kadar kullandığını gösterir.
Ana modelde en çok kullanılan özellik `mutant_aa_baska_turde`: mutant amino asidin başka
bir türde doğal olarak bulunup bulunmadığı. Bu da tamamen evrimsel bir bilgi.

**Bilinen varyantlarda risk skoru (Model A, çapraz doğrulama):** Bu skorların her biri,
o mutasyonu eğitimde hiç görmemiş bir modelden geliyor.

| Varyant | ClinVar | `aa_korunum` | Risk skoru |
|---|---|---|---|
| BRCA1 Cys61Gly | Zararlı | 1,0 | 0,97 |
| BRCA1 Met1775Arg | Zararlı | 1,0 | 0,72 |
| BRCA1 Glu1038Gly | Zararsız | 1,0 | 0,16 |
| BRCA1 Pro871Leu | Zararsız | 0,0 | 0,06 |
| HBB Glu7Val (orak hücre) | Zararlı | 0,8 | 0,40 |

Glu1038Gly korunmuş bir pozisyonda olduğu halde model onu doğru tarafta tutuyor, çünkü
çevresindeki bölge daha az korunmuş. Orak hücre mutasyonunda ise model orta risk veriyor.
Bu mutasyon proteinin işlevini bozduğu için değil, hemoglobinin yapışıp lif oluşturmasına
yol açtığı için zararlı. Farede bu pozisyonda başka bir amino asit (Ala) olduğu için
korunum onu tam olarak yakalayamıyor.

**Risk skorları dosyası:** `*_risk_skorlari.csv` dosyalarında gendeki olası her tek harf
mutasyonunun skoru var. ClinVar'da sınıfı bilinen mutasyonların skoru, onları eğitimde
görmemiş modelden (çapraz doğrulama) geliyor; diğerlerininki tüm veriyle eğitilmiş son
modelden. Hangisinin kullanıldığı `skor_kaynagi` sütununda yazıyor.

### Adım 5: Web sitesi (`index.html`, `web/stil.css`, `web/uygulama.js`)

**Site nerede?** https://evrimsel-korunum-mutasyon.vercel.app adresinde yayında. Vercel, GitHub'daki bu repoya bağlı:
GitHub'a yeni bir değişiklik yüklendiğinde site kendiliğinden güncellenir.

| Dosya | Görevi |
|---|---|
| `index.html` | Sayfanın iskeleti: başlık, seçim düğmeleri, yazı kutuları, sonuç alanı |
| `web/stil.css` | Görünüm: renkler, yazı tipleri, telefon ekranına uyum |
| `web/uygulama.js` | Çalışma mantığı: tabloları okur, mutasyonu bulur, sonucu ve grafiği çizer |

**Site ne yapıyor?** Kullanıcı geni (HBB ya da BRCA1) seçer ve iki yoldan birini kullanır:

- **Mutasyon adı:** ör. `c.181T>G`
- **DNA dizisi:** Kodlayan diziyi (CDS) yapıştırır. Site diziyi insan dizisiyle harf
  harf karşılaştırıp mutasyonları bulur. "Örnek dizi yükle" düğmesi denemek için hazır bir
  dizi koyar.

Her mutasyon için risk skoru (0–1), risk düzeyi, ClinVar sınıfı, skorun nedenini anlatan
cümleler, 6 türün o bölgedeki amino asitleri ve gen boyunca korunum grafiği gösterilir.

**Model her seferinde çalışıyor mu?** Hayır. Adım 4'te gendeki olası bütün tek harf
mutasyonlarının skoru önceden hesaplandı. Site `sonuclar/<GEN>_risk_skorlari.csv` ve
`sonuclar/<GEN>_pozisyon_korunum.csv` tablolarını tarayıcıya indirip oradan okuyor. Bu
yüzden sunucuda Python çalışması gerekmiyor ve site hızlı.

Risk düzeyleri: 0,7 ve üstü **yüksek**, 0,3–0,7 **orta**, 0,3'ün altı **düşük**.

`web/uygulama.js` içindeki fonksiyonlar (parantez içinde Python sürümündeki karşılığı):

| Fonksiyon | Ne yapar |
|---|---|
| `verileriOku` (`verileri_oku`) | Risk skorlarını ve korunum tablosunu indirir, insan dizisini oluşturur |
| `mutasyonAdiKontrol` (`mutasyon_adi_kontrol`) | Yazılan mutasyon adının biçimini ve insan dizisiyle uyumunu kontrol eder |
| `diziTemizle`, `dizidekiMutasyonlar` (`dizi_temizle`, `dizideki_mutasyonlar`) | Yapıştırılan diziyi temizler, insan dizisiyle karşılaştırıp farkları bulur |
| `ornekDiziYukle` (`ornek_dizi_yukle`) | İnsan dizisine iki örnek mutasyon ekleyip yazı kutusuna koyar |
| `turPenceresi` (`tur_penceresi`) | 6 türün mutasyon çevresindeki amino asitlerini tablo olarak hazırlar |
| `korunumGrafigi` (`korunum_grafigi`) | Gen boyunca bölgesel korunum grafiğini çizer; fareyle üzerine gelince değeri gösterir |
| `mutasyonAyrintisi` (`mutasyon_ayrintisi`) | Seçilen mutasyonun skorunu, açıklamasını, tablosunu ve grafiğini gösterir |
| `ekraniGuncelle` | Her seçimde sayfayı baştan çizer (Streamlit'in her tıklamada kodu baştan çalıştırmasının karşılığı) |

**Neden bir de Python sürümü var?** Vercel, Streamlit uygulamalarını çalıştıramıyor, çünkü
Streamlit sürekli açık duran bir Python sunucusu istiyor. Bu yüzden internetteki site
HTML/JavaScript ile yazıldı. `adim5_uygulama.py` aynı arayüzün Python (Streamlit) sürümü;
ikisi aynı tabloları okuyup aynı sonuçları gösteriyor.

**Bilgisayarda denemek için:**

```
python -m http.server 8000          # web sitesi: tarayıcıda http://localhost:8000 adresini aç

pip install -r requirements.txt     # Streamlit sürümü
streamlit run adim5_uygulama.py
```

`index.html` dosyasına çift tıklayarak açınca tarayıcı tabloları okumaya izin vermez. Bu
yüzden ilk satırdaki küçük sunucu gerekiyor.

**Vercel'de yayınlama (bir kez yapılır):**

1. vercel.com'a GitHub hesabıyla giriş yap.
2. **Add New → Project** de, listeden bu repoyu seçip **Import**'a bas. Repo listede yoksa
   "Adjust GitHub App Permissions" ile Vercel'e bu repo için izin ver.
3. Framework Preset olarak **Other** kalsın, başka ayar gerekmez. **Deploy**'a bas.
4. Birkaç saniye sonra site `<proje-adı>.vercel.app` adresinde açılır.

## Modelin özellikleri

**A) Evrimsel korunum (modelin temeli)**

| Özellik | Anlamı |
|---|---|
| `aa_korunum` | Diğer 5 türün kaçında insanla aynı amino asit var (0–1) |
| `nt_korunum` | Diğer 5 türün kaçında insanla aynı nükleotid var (0–1) |
| `aa_korunum_bolgesel` | Mutasyonun ±5 kodonluk çevresindeki ortalama korunum |
| `aa_benzerlik` | Diğer türlerdeki amino asitlerin insanınkine benzerliği (BLOSUM62 ortalaması) |
| `mutant_aa_baska_turde` | Mutant amino asit başka bir türde doğal olarak var mı (1/0) |
| `mutant_nt_baska_turde` | Mutant nükleotid başka bir türde doğal olarak var mı (1/0) |

**B) Mutasyon türü:** `tur_sinonim`, `tur_missense`, `tur_nonsense`,
`tur_start_kaybi`, `tur_stop_kaybi` (1 = evet, 0 = hayır)

**C) Yardımcı ölçüler:** Mutasyon amino asidi ne kadar değiştiriyor?

| Özellik | Anlamı |
|---|---|
| `blosum62` | Bu amino asit değişimi evrimde ne kadar sık görülüyor (negatif = nadir) |
| `grantham` | İki amino asit arasındaki fizikokimyasal uzaklık (0–215) |
| `hidrofobiklik_farki` | Suyu sevme/sevmeme farkı (Kyte-Doolittle ölçeği) |
| `yuk_farki` | Elektrik yükü farkı |

- **Model A (ana model):** A + B, yani sadece evrimsel korunum
- **Model B (karşılaştırma):** A + B + C, yani korunum + yardımcı ölçüler

## Şu ana kadarki sonuçlar

| | HBB | BRCA1 |
|---|---|---|
| Amino asit sayısı | 147 | 1863 |
| 6 türde de aynı olan amino asitler | %67,3 | %39,8 |
| Olası tek harf mutasyonu | 1.332 | 16.776 |
| Adım 1'den sonra kayan kodon | 0 | 0 (önce 57) |

BRCA1'de korunum, proteinin bilinen işlevsel bölgelerinde daha yüksek: 6 türde de aynı
olan amino asitlerin oranı N-ucunda (RING bölgesi, yaklaşık 1–110. amino asitler) %77,
orta bölgede %35, C-ucunda (BRCT bölgeleri, yaklaşık 1641–1863. amino asitler) %56.

## Nasıl çalıştırılır? (Google Colab)

```
!git clone https://github.com/elvedabandini/evrimsel-korunum-mutasyon.git
%cd evrimsel-korunum-mutasyon
!pip -q install -r requirements.txt
!apt-get -qq install -y clustalo

!python adim1_kodon_hizalama.py veri/BRCA1_clustalo_nukleotid.fasta veri/BRCA1_kodon_hizalama.fasta
!python adim1_kodon_hizalama.py veri/HBB_CDS_diziler.fasta veri/HBB_kodon_hizalama.fasta
!python adim2_korunum_ozellikleri.py
!python adim3_clinvar_etiketleri.py
!python adim4_model_egitimi.py
```

## Jüri sorabilir

**Evrimsel korunum, bir mutasyonun zararlı olduğunu neden gösterir?**
Doğal seçilim, proteinin işini bozan değişiklikleri eler. Bir pozisyon on milyonlarca
yıldır bütün türlerde aynı kaldıysa, orada değişiklik taşıyan bireyler büyük ihtimalle
elenmiştir. Yani o pozisyon proteinin işlevi için önemlidir.

**Neden bu 6 tür?**
Hepsi memeli ve NCBI'da tam boy RefSeq kayıtları var. İnsan ile fare, inek, domuz ve at
yaklaşık 90 milyon yıl önce ortak bir atadan ayrıldı. Bu sürede değişmeden kalan
pozisyonlar dikkat çekicidir.

**Korunum skoru nasıl hesaplanıyor?**
Diğer 5 türün kaçında insanla aynı amino asit olduğu sayılıp 5'e bölünür. 5'te 5 ise
1.0 (tamamen korunmuş), hiçbirinde yoksa 0.0.

**Clustal Omega çıktısını neden doğrudan kullanmadınız?**
Clustal Omega nükleotid modunda boşlukları kodonların ortasına koyabiliyor ve BRCA1'de
57 kodon kaymıştı. Bu yüzden proteinleri hizalayıp kodonlara geri çevirdik
(PAL2NAL yöntemi). Hizalamayı yine Clustal Omega yapıyor, sadece protein modunda.

**Mutant amino asidin başka bir türde bulunması neden önemli?**
O amino asit başka bir türde proteinin işini bozmadan kullanılıyorsa, insanda da büyük
ihtimalle zararsızdır. Örnek: BRCA1 Pro871Leu. Diğer 5 türde zaten Leu var ve bu
varyant zararsız.

**Modeli hangi verilerle eğitiyorsunuz?**
ClinVar'da zararlı ya da zararsız olduğu bilinen 3.143 mutasyonla (BRCA1 2.923, HBB 220).
Anlamı belirsiz (VUS) varyantlar etiket olamayacağı için dışarıda. Gerekçesi belirtilmemiş
(0 yıldızlı) kayıtlar da güvenilirlik için çıkarıldı.

**Nonsense mutasyonların hepsi zararlı, sinonimlerin neredeyse hepsi zararsız. Bu modeli kolaylaştırmaz mı?**
Evet, bu yüzden başarıyı ayrıca missense mutasyonlar için de raporluyoruz. Asıl zor ve
ilginç soru, bir amino asit değişiminin zararlı olup olmadığı.

**Neden sadece tek harf değişimleri?**
Korunum skoru tek bir pozisyona aittir. Ekleme ve silmeler birden çok pozisyonu etkiler
ve okuma çerçevesini kaydırır. Bunlar ayrı bir yöntem gerektirir.

**Model ne kadar başarılı?**
En zor kısım olan missense mutasyonlarda, onları hiç görmemiş bir modelle ölçülen AUC
değeri ana model (Model A) için 0,87. Sadece korunum skoruna bakmak 0,77 veriyor. Yardımcı
ölçüleri de ekleyen Model B 0,90'a çıkıyor; yani katkıları küçük.

**Çapraz doğrulamada neden aynı kodondaki mutasyonları aynı parçaya koydunuz?**
Aynı pozisyondaki mutasyonların korunum skorları aynıdır. Biri eğitimde, diğeri testte
olursa model pozisyonu ezberleyip başarıyı olduğundan yüksek gösterebilir. Gruplama bunu
önler.

**Uygulama nasıl çalışıyor?**
Kullanıcı bir mutasyon adı ya da DNA dizisi giriyor. Uygulama mutasyonu bulup, önceden
hesaplanmış risk skorları tablosundan Model A'nın skorunu okuyor. Skorun yanında 6 türün o
pozisyondaki amino asitlerini de gösterdiği için skorun nedeni görülebiliyor.

**Uygulama tıbbi tanı koyar mı?**
Hayır. Bu bir araştırma aracı. Sonuçlar tanı ya da tedavi kararı için kullanılamaz; bu
uyarı uygulamada da yazıyor.

**Neden Random Forest?**
Az veriyle iyi çalışır. Çok sayıda karar ağacının oylamasıyla karar verdiği için aşırı
öğrenmeye (ezberlemeye) karşı dayanıklıdır. Hangi özelliğin karar için ne kadar önemli
olduğunu da gösterebilir.

**Projenin sınırlılıkları neler?**
- 5 memeli türüyle korunum skoru yalnızca 6 değer alabiliyor (0; 0,2; 0,4; 0,6; 0,8; 1).
  Tavuk, kurbağa ya da balık gibi uzak türler eklemek ayrımı güçlendirebilir.
- Sadece kodlayan bölgedeki tek harf değişimleri inceleniyor. İntron ve splice bölgesi
  mutasyonları kapsam dışında.
- Uygulama dizideki her farkı ayrı değerlendiriyor. Aynı kodonda iki değişiklik varsa
  bunları birlikte değerlendirmiyor.
- HBB'de zararsız missense örneği az (17). Bu yüzden iki gen birlikte de değerlendiriliyor.
- Korunum her zaman yeterli değil. BRCA1 Glu1038Gly tamamen korunmuş bir pozisyonda
  olduğu halde zararsız. Yardımcı ölçüler bu yüzden deneniyor.

## Kaynaklar

- Sievers F. ve ark. (2011). Fast, scalable generation of high-quality protein multiple
  sequence alignments using Clustal Omega. *Molecular Systems Biology*, 7, 539.
- Suyama M., Torrents D., Bork P. (2006). PAL2NAL: robust conversion of protein sequence
  alignments into the corresponding codon alignments. *Nucleic Acids Research*, 34, W609–W612.
- Henikoff S., Henikoff J.G. (1992). Amino acid substitution matrices from protein blocks.
  *PNAS*, 89, 10915–10919.
- Grantham R. (1974). Amino acid difference formula to help explain protein evolution.
  *Science*, 185, 862–864.
- Kyte J., Doolittle R.F. (1982). A simple method for displaying the hydropathic character
  of a protein. *Journal of Molecular Biology*, 157, 105–132.
- Cock P.J.A. ve ark. (2009). Biopython: freely available Python tools for computational
  molecular biology and bioinformatics. *Bioinformatics*, 25, 1422–1423.
- Breiman L. (2001). Random Forests. *Machine Learning*, 45, 5–32.
- Landrum M.J. ve ark. (2018). ClinVar: improving access to variant interpretations and
  supporting evidence. *Nucleic Acids Research*, 46, D1062–D1067.
