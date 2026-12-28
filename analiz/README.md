# Ek Performans ve Doğruluk Analizi

Bu klasör mevcut deney sonuçlarının otomatik
analiz edilmesi amacıyla hazırlanmıştır.

## Strateji Analizi

python3 analiz/strateji.py

- Çalışma sürelerinin karşılaştırılması
- Hızlanma hesaplaması
- Paralel verimlilik hesaplaması
- Stratejilerin süreye göre sıralanması

## Doğruluk Analizi

python3 analiz/dogruluk.py

- Kayıtlı ölçüm doğruluk durumlarının kontrolü
- SDE eşik değerine göre adayların sınıflandırılması
- En yüksek SDE değerlerinin listelenmesi

## Gereksinimler

Python 3 yeterlidir. Ek kütüphane gerektirmez.

Programlar mevcut CSV dosyalarını yalnızca okur.
Kaynak kodları, raporu ve deney sonuçlarını değiştirmez.

Doğruluk analizi, mevcut ölçüm kayıtları ve
SDE eşik değerleri üzerinden gerçekleştirilir.
Geri bulma ve yanlış alarm oranları hesaplanmaz.
