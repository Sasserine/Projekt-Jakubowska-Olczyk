# Projekt inżynierski Małgorzaty Jakubowskiej i Aleksandry Olczyk

## Wstęp

Repozytorium zawiera pliki związane z projektem Małgorzaty Jakubowskiej oraz Aleksandry Olczyk w ramach przedmiotu Projekt Tematyczny realizowanego w semestrze Zimowym 26/27.

Opracowanie projektu znajduje się na stronie https://www.overleaf.com/project/6af48c2d9b02f9243b4f5945

Najważniejszymi plikami znajdującymi się w repozytorium są pliki `.R` zawierające kody wykorzystywane w symulacjach, a także pliki w katalogu _wyniki_ zawierające otrzymane przez autorki wyniki, które zostały przedstawione w opracowaniu.

## Wymagania

Aby otrzymać wyniki na własnej maszynie, należy mieć skonfigurowane środowisko RStudio w wersji co najmniej 2024.12.1 (lub korzystać z alternatywnego środowiska programistycznego przystosowanego do pracy z językiem R - bez gwarancji wykonywalności kodu) oraz zainstalowane następujące biblioteki:

- `parallel`,
- `ggplot2`,

## Postępowanie

Należy uruchomić lokalnie, w dowolnym katalogu, następujące pliki

- `projekt_symulacja.R`
  - zwraca wyniki związane z metodami przedziałowymi,
  - w środowisku RStudio wyniki umieszczone są zbiorczo w zmiennej `vectors_array`,
  - zostają one również wyeksportowane w odpowiednim formacie do następujących plików w katalogu wyniki:
    - `vectors_array.csv` - łączna tabela zawierająca wyniki wszystkich przeprowadzonych symulacji
    - `t_diff_length_matrix.csv` - tabela zawierająca różnicę długości przedziałów ufności odpowiednio t-Studenta z poprawką oraz t-Studenta dla wszystkich przeprowadzonych symulacji,
    - `t_diff_mu_matrix.csv` - tabela zawierająca różnicę prawdopodobieństwa pokrycia odpowiednio t-Studenta z poprawką oraz t-Studenta dla wszystkich przeprowadzonych symulacji,
    - `tb_diff_length_matrix.csv` - tabela zawierająca różnicę długości przedziałów ufności odpowiednio t-Studenta z poprawką oraz bootstrapowego dla wszystkich przeprowadzonych symulacji,
    - `tb_diff_mu_matrix.csv` - tabela zawierająca różnicę prawdopodobieństwa pokrycia odpowiednio t-Studenta z poprawką oraz bootstrapowego dla wszystkich przeprowadzonych symulacji,
