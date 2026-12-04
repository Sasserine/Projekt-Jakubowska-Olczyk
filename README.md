# Projekt inżynierski Małgorzaty Jakubowskiej i Aleksandry Olczyk

## Wstęp

Repozytorium zawiera pliki związane z projektem Małgorzaty Jakubowskiej oraz Aleksandry Olczyk w ramach przedmiotu Projekt Tematyczny realizowanego w semestrze Zimowym 26/27.

Opracowanie projektu znajduje się na stronie https://www.overleaf.com/project/6af48c2d9b02f9243b4f5945

Najważniejszymi plikami znajdującymi się w repozytorium są pliki `.R` zawierające kody wykorzystywane w symulacjach umieszczone w katalogu _pliki_, a także pliki w katalogu _wyniki_ zawierające otrzymane przez autorki wyniki, które zostały przedstawione w opracowaniu. Pliki z katalogu _materiały_ były w mniejszy lub większy sposób wykorzystywane w trakcie projektu, jednak nie mają bezpośredniego wpływu na wyniki symulacji.

## Wymagania

Aby otrzymać wyniki na własnej maszynie, należy mieć skonfigurowane środowisko RStudio w wersji co najmniej 2024.12.1 (lub korzystać z alternatywnego środowiska programistycznego przystosowanego do pracy z językiem R) oraz zainstalowane następujące biblioteki:

- `parallel`,
- `ggplot2`,
- `gridExtra`.

## Postępowanie

Należy uruchomić lokalnie, w dowolnym katalogu, następujące pliki:

- `projekt_symulacja.R`
  - zwraca wyniki związane z metodami przedziałowymi,
  - w środowisku RStudio wyniki umieszczone są zbiorczo w zmiennej `vectors_array`,
  - pliki z wynikami zostają umieszczone w katalogu _wyniki\przedziały_, który zostanie utworzony w tej samej lokalizacji, co skrypt,
  - zostają one również wyeksportowane w odpowiednim formacie do następujących plików:
    - `vectors_array.csv` - łączna tabela zawierająca wyniki wszystkich przeprowadzonych symulacji
    - `t*_diff_length_matrix^.csv` - tabele zawierające różnicę długości przedziałów ufności dla t-Studenta z poprawką oraz dla _b_ znajdującego się pod _\*_ przedziału bootstrapowego, a nie t-Studenta, zaś dla _exp_ znajdującego się pod _^_ oznacza to, że populacja nie pochodzi z rozkadu normalnego, tylko z wykładniczego,
    - `t*_diff_mu_matrix^.csv` - tabele zawierające różnicę prawdopodobieństwa pokrycia przedziałów ufności dla t-Studenta z poprawką oraz dla _b_ znajdującego się pod _\*_ przedziału bootstrapowego, a nie t-Studenta, zaś dla _exp_ znajdującego się pod _^_ oznacza to, że populacja nie pochodzi z rozkadu normalnego, tylko z wykładniczego,
    - `t*_diff_length_matrix^.png` - zdjęcie przedstawiające mapę ciepła z długościami przedziałów ufności dla t-Studenta z poprawką oraz, dla _b_ znajdującego się pod _\*_, przedziału bootstrapowego, a nie t-Studenta, zaś dla _exp_ znajdującego się pod _^_ oznacza to, że populacja nie pochodzi z rozkadu normalnego, tylko z wykładniczego,
    - `t*_diff_mu_matrix^.png` - zdjęcie przedstawiające mapę ciepła z różnicami prawdopodobieństwa pokrycia przedziałów ufności dla t-Studenta z poprawką oraz, dla _b_ znajdującego się pod _\*_ przedziału bootstrapowego, a nie t-Studenta, zaś dla _exp_ znajdującego się pod _^_ oznacza to, że populacja nie pochodzi z rozkadu normalnego, tylko z wykładniczego.
- `projekt_symulacja_średnie.R`
  - zwraca wyniki związane z średnimi metod przedziałowych,
  - w środowisku RStudio wyniki umieszczone są zbiorczo w zmiennej `srednie_N_u_*.csv`, gdzie _N_ oznacza wielkość populacji, _u_ udział próby w populacji, a dla _exp_ znajdującego się pod _\*_ oznacza to, że populacja nie pochodzi z rozkadu normalnego, tylko z wykładniczego
  - pliki z wynikami zostają umieszczone w katalogu _wyniki\srednie_, który zostanie utworzony w tej samej lokalizacji, co skrypt,
  - zostają one wyeksportowane w odpowiednim formacie do następujących plików:
    - `srednie_N_u_*.csv`, gdzie _N_ oznacza wielkość populacji, _u_ udział próby w populacji, a dla _exp_ znajdującego się pod _\*_ oznacza to, że populacja nie pochodzi z rozkadu normalnego, tylko z wykładniczego - zbiorcze wyniki dla poszczególnej pod-symulacji,
    - `dl_przedzial_N_u.png` - zdjęcie przedstawiające wiele wykresów (histogramy i boxploty) rozkładu średnich długości przedziałów dla symulacji dla obydwu rozkładów dla _N_ - wielkości populacji i _u_ - udziału próby w populacji,
    - `pr_pokrycia_N_u.png` - zdjęcie przedstawiające wiele wykresów (histogramy i boxploty) rozkładu średnich prawdopodobieństw pokrycia przedziałów dla symulacji dla obydwu rozkładów dla _N_ - wielkości populacji i _u_ - udziału próby w populacji.
- `testy.R`
  - zwraca wyniki związane z testami,
  - pliki z wynikami zostają umieszczone w katalogu _wyniki\testy_, który zostanie utworzony w tej samej lokalizacji, co skrypt,
  - zostają one wyeksportowane w odpowiednim formacie do następujących plików:
    - `wykresy_normalny.png` - zdjęcie przedstawiające wiele wykresów liniowych odsetku odrzuceń w zależności od przyjętej wartości parametru delta dla rozkładu normalnego i danych wartości parametrów _N_ - wielkości populacji i _n_ wielkości próby,
    - `wykresy_wykladniczy.png` - zdjęcie przedstawiające wiele wykresów liniowych odsetku odrzuceń w zależności od przyjętej wartości parametru delta dla rozkładu wykładniczego i danych wartości parametrów _N_ - wielkości populacji i _n_ wielkości próby,
    - `tabelki_wynikow.pdf` - dokument przedstawiający wynikowe tabelki odsetków odrzuceń w zależności od przyjętej wartości parametru delta dla rozkładu wykładniczego i danych wartości parametrów _N_ - wielkości populacji i _n_ wielkości próby.

**Uwaga!** Ze względu na używanie pakietu `parallel` przed każdym uruchomieniem należy na wszelki wypadek wyczyścić pozostałe obiekty w środowisku RStudio. Ponadto w przypadku wcześniejszego przerwania kodu w trakcie jego wykonywania mogą wystąpić ostrzeżenia związane z niezamkniętymi klastrami, **również w przypadku uruchomienia innego pliku**. Należy wtedy uruchomić linijkę `stopCluster(cl)`.

### Czas symulacji

Ze względu na użyte do symulacji Metod Monte Carlo wymagających odpowiedniego rzędu liczby powtórzeń, symulacje mogą potrwać stosunkowo długi czas. Jeżeli czas wykonania kodu ma większy priorytet niż dokładność symulacji, można zmienić następujące linijki kodu w odpowiednich plikach:

- `projekt_symulacja.R` - należy zmienić w linijce 60 wartości domyślne parametrów `M` i `B` funkcji `simulation` przyjmując wartości mniejsze od zadanych przez autorki (`M` = 10000, `B` = 1000),
- `projekt_symulacja_średnie.R` - należy zmienić w linijce 120 oraz 166 kod `results <- simulation(cl, N[i], n, alpha, distribution)` na `results <- simulation(cl, N[i], n, alpha, distribution, M, m, B)` przyjmując wartości `M`, `m` i `B` za mniejsze od zadanych przez autorki (`M` = 1000, `m` = 100, `B` = 1000),
- `testy.R` - należy zmienić w linijkach 129-132 oraz 145-148 kod `results_exp_N_10 <- tests_sim(N=10, n = 8, delta = delta, m = 50000, distribution = "exponential")` na `results_exp_N_10 <- tests_sim(N=10, n = 8, delta = delta, m = m, distribution = "exponential", M)` zmieniając wartości `m` oraz przyjmując wartości za mniejsze od zadanych przez autorki (`m` = 50000, `M` = 50000)
