# Wyszukiwanie gwiazdy w podciągach nukleotydowych

![C++](https://img.shields.io/badge/C++-00599C?style=for-the-badge&logo=cplusplus&logoColor=white)
![Bioinformatics](https://img.shields.io/badge/Bioinformatics-228B22?style=for-the-badge)
![Graph Theory](https://img.shields.io/badge/Graph_Theory-orange?style=for-the-badge)
![Algorithms](https://img.shields.io/badge/Algorithms-purple?style=for-the-badge)
![GCC](https://img.shields.io/badge/GCC-C++17-blue?style=for-the-badge)

## Opis 

Projekt bioinformatyczny poświęcony wyszukiwaniu wspólnych motywów nukleotydowych z wykorzystaniem teorii grafów, ocen jakości sekwencjonowania oraz algorytmów kombinatorycznych.

Głównym założeniem projektu jest przekształcenie problemu wyszukiwania wspólnych podciągów nukleotydowych w problem grafowy, a następnie znalezienie struktury gwiazdy reprezentującej wspólny motyw występujący we wszystkich analizowanych sekwencjach po filtracji jakościowej.

Program został zaimplementowany w języku C++ w ramach zajęć z algorytmów kombinatorycznych na kierunku Bioinformatyka na Politechnice Poznańskiej.

Projekt łączy zagadnienia z zakresu biologii molekularnej, przetwarzania danych sekwencyjnych, matematyki dyskretnej oraz projektowania i analizy algorytmów.

## Cele projektu

- Przetwarzanie sekwencji nukleotydowych w formacie FASTA.
- Przetwarzanie ocen jakości nukleotydów w formacie QUAL.
- Filtracja jakościowa danych pochodzących z sekwencjonowania.
- Zachowanie informacji o oryginalnych pozycjach nukleotydów.
- Generowanie k-merów metodą przesuwnego okna.
- Konstrukcja grafu nieskierowanego.
- Reprezentacja grafu za pomocą listy sąsiedztwa.
- Wyszukiwanie struktury gwiazdy obejmującej wszystkie analizowane sekwencje.
- Zastosowanie struktury gwiazdy jako heurystycznego uproszczenia problemu wyszukiwania kliki.

## Dane wejściowe

Program wykorzystuje dwa odpowiadające sobie pliki wejściowe:

| Format | Zawartość |
|---|---|
| FASTA | Sekwencje nukleotydowe wraz z ich identyfikatorami |
| QUAL | Liczbowe oceny jakości poszczególnych nukleotydów |

Każdemu nukleotydowi w pliku FASTA musi odpowiadać dokładnie jedna ocena jakości w pliku QUAL.

Rekordy w obu plikach muszą występować w tej samej kolejności.

Repozytorium zawiera dane pochodzące z sekwenatora oraz zmodyfikowane instancje testowe przygotowane w celu sprawdzenia poprawności działania algorytmu dla różnych parametrów wejściowych.

### Parametry algorytmu

| Parametr | Znaczenie |
|---|---|
| Q | Minimalny akceptowalny próg jakości nukleotydu |
| k | Długość wyszukiwanego motywu, od 4 do 9 nukleotydów |
| 10k | Maksymalna dopuszczalna różnica oryginalnych pozycji początkowych dwóch sąsiadujących wierzchołków |
| N | Liczba analizowanych sekwencji |

## Schemat działania algorytmu

```mermaid
flowchart TD
    A["Plik FASTA"] --> C["Walidacja danych"]
    B["Plik QUAL"] --> C

    C --> D{"Zgodna liczba rekordów i długości?"}

    D -->|Nie| E["Zakończenie programu"]
    D -->|Tak| F["Filtracja jakościowa sekwencji"]

    F --> G["Zachowanie oryginalnych pozycji"]
    G --> H["Generowanie k-merów"]
    H --> I["Konstrukcja grafu nieskierowanego"]
    I --> J["Wybór potencjalnego centrum gwiazdy"]

    J --> K{"Czy reprezentowane są wszystkie sekwencje?"}

    K -->|Tak| L["Zwrócenie motywu i jego pozycji"]
    K -->|Nie| M["Kontynuacja przeszukiwania"]

    M --> N{"Czy istnieją kolejne centra?"}
    N -->|Tak| J
    N -->|Nie| O["Brak pełnej gwiazdy"]
```

## Podstawy matematyczne i bioinformatyczne

### 1. Filtracja jakościowa sekwencji nukleotydowych

Niech dana będzie sekwencja nukleotydowa:

$$
S_i=(s_{i,1},s_{i,2},\ldots,s_{i,n_i})
$$

oraz odpowiadający jej wektor ocen jakości:

$$
Q_i=(q_{i,1},q_{i,2},\ldots,q_{i,n_i})
$$

gdzie:

- $S_i$ oznacza i-tą sekwencję nukleotydową,
- $n_i$ oznacza długość sekwencji,
- $s_{i,j}$ oznacza nukleotyd na pozycji j,
- $q_{i,j}$ oznacza ocenę jakości tego nukleotydu.

Nukleotyd zostaje zachowany, jeżeli spełnia warunek:

$$
q_{i,j}\geq Q_{\min}
$$

Nukleotydy o jakości niższej od ustalonego progu zostają usunięte z analizowanej sekwencji.

Jednocześnie program przechowuje oryginalne pozycje zachowanych nukleotydów oraz odpowiadające im oceny jakości.

#### Przykład filtracji

```text
Sekwencja oryginalna: A  C  G  T  T  G  A  C
Pozycje:              1  2  3  4  5  6  7  8
Oceny jakości:       31 12 29 30  8 32 27 31

Próg jakości: Q = 25

Sekwencja wynikowa:   A  G  T  G  A  C
Oryginalne pozycje:   1  3  4  6  7  8
Oceny jakości:      31 29 30 32 27 31
```

Usunięte zostały nukleotydy znajdujące się na pozycjach 2 oraz 5.

Zachowanie oryginalnych pozycji ma kluczowe znaczenie podczas późniejszego konstruowania krawędzi grafu.

Należy zwrócić uwagę, że po filtracji mogą powstawać podciągi złożone z nukleotydów, które pierwotnie nie sąsiadowały ze sobą w sekwencji DNA.

### 2. Generowanie k-merów

K-mer jest fragmentem sekwencji o ustalonej długości k.

Program wykorzystuje metodę przesuwnego okna (*sliding window*), które przesuwane jest o jedną pozycję wzdłuż przefiltrowanej sekwencji.

Liczba k-merów wygenerowanych z sekwencji o długości m wynosi:

$$
N_k=\max(0,m-k+1)
$$

#### Przykład dla k = 4

```text
Sekwencja po filtracji: AGTGAC

Okno 1: AGTG
Okno 2:  GTGA
Okno 3:   TGAC
```

Otrzymujemy trzy k-mery:

| K-mer | Oryginalna pozycja początkowa |
|---|---:|
| AGTG | 1 |
| GTGA | 3 |
| TGAC | 4 |

Każde wystąpienie k-meru staje się osobnym wierzchołkiem grafu.

Dwa identyczne k-mery występujące na różnych pozycjach lub w różnych sekwencjach stanowią odrębne wierzchołki.

### 3. Reprezentacja danych w postaci grafu

Algorytm konstruuje graf nieskierowany:

$$
G=(V,E)
$$

gdzie:

- V oznacza zbiór wierzchołków,
- E oznacza zbiór krawędzi.

Każdy wierzchołek reprezentuje pojedynczy k-mer i zawiera trzy informacje:

- indeks sekwencji, z której pochodzi k-mer,
- oryginalną pozycję początkową k-meru,
- ciąg nukleotydów o długości k.

W implementacji wykorzystano następującą strukturę:

```cpp
struct Wierzcholek
{
    int ID_seq;
    int org_pos;
    string kmer;
};
```

Graf reprezentowany jest za pomocą listy sąsiedztwa:

```cpp
typedef vector<vector<int>> Graf;
```

Element `graf[i]` przechowuje indeksy wszystkich wierzchołków sąsiadujących z wierzchołkiem i.

### 4. Warunki tworzenia krawędzi

Pomiędzy dwoma wierzchołkami u oraz v istnieje krawędź wtedy i tylko wtedy, gdy jednocześnie spełnione są trzy warunki.

#### Warunek 1 — różne sekwencje źródłowe

$$
ID_u\neq ID_v
$$

Wierzchołki nie mogą pochodzić z tej samej sekwencji.

Graf jest zatem wielodzielny względem przynależności wierzchołków do sekwencji źródłowych.

#### Warunek 2 — identyczny motyw nukleotydowy

$$
kmer_u=kmer_v
$$

Ciągi nukleotydów reprezentowane przez oba wierzchołki muszą być identyczne.

#### Warunek 3 — dopuszczalna różnica pozycji

$$
|p_u-p_v|\leq 10k
$$

Bezwzględna różnica oryginalnych pozycji początkowych k-merów nie może przekraczać dziesięciokrotności długości motywu.

Ostatecznie:

$$
\{u,v\}\in E
\iff
\begin{cases}
ID_u\neq ID_v\\
kmer_u=kmer_v\\
|p_u-p_v|\leq 10k
\end{cases}
$$

Za sprawdzanie powyższych warunków odpowiada funkcja `Czy_jest_krawedz()`.

Graf jest nieskierowany, dlatego po wykryciu krawędzi informacja o sąsiedztwie zapisywana jest w obu kierunkach:

```cpp
graf[i].push_back(j);
graf[j].push_back(i);
```

### 5. Algorytm wyszukiwania gwiazdy

Gwiazda jest strukturą grafową składającą się z jednego centralnego wierzchołka oraz pozostałych wierzchołków połączonych z centrum.

Dla N sekwencji poszukiwana jest struktura:

$$
K_{1,N-1}
$$

Algorytm rozpatruje kolejno każdy wierzchołek grafu jako potencjalne centrum gwiazdy.

Następnie analizowana jest lista sąsiedztwa centrum w celu znalezienia po jednym reprezentancie każdej pozostałej sekwencji.

Do przechowywania kandydatów wykorzystywany jest wektor:

```cpp
vector<int> candidates(liczbaSeq, -1);
```

Wartość `-1` oznacza, że dla danej sekwencji nie znaleziono jeszcze odpowiedniego wierzchołka.

Jeżeli znaleziony zostanie sąsiad pochodzący z dotychczas niereprezentowanej sekwencji, jego indeks zostaje zapisany w wektorze kandydatów.

Gwiazda zostaje odnaleziona, gdy liczba reprezentowanych sekwencji jest równa całkowitej liczbie sekwencji wejściowych:

```cpp
if (znalezione == liczbaSeq)
{
    wynikowe_indeksy = candidates;
    znaleziony_motyw = centrum.kmer;

    return true;
}
```

#### Pseudokod algorytmu

```text
DLA każdego wierzchołka v:

    Utwórz wektor kandydatów wypełniony -1
    Wybierz v jako centrum gwiazdy
    Zapisz centrum jako reprezentanta jego sekwencji
    Ustaw licznik znalezionych sekwencji na 1

    DLA każdego sąsiada u wierzchołka v:

        JEŻELI sekwencja sąsiada nie jest reprezentowana:

            Zapisz u jako reprezentanta tej sekwencji
            Zwiększ licznik znalezionych sekwencji

    JEŻELI wszystkie sekwencje są reprezentowane:

        Zwróć znalezione wierzchołki
        Zwróć wspólny motyw nukleotydowy

Zwróć informację o braku rozwiązania
```

### 6. Gwiazda a klika

Klika jest podzbiorem wierzchołków grafu, w którym każda para różnych wierzchołków jest połączona krawędzią.

W przypadku gwiazdy wymagane jest jedynie połączenie każdego wybranego wierzchołka z centrum.

<p align="center">
    <img src="figures/star_vs_clique.png"
         alt="Porównanie gwiazdy i grafu pełnego"
         width="750">
</p>

<p align="center">
    <em>Rysunek 1. Porównanie gwiazdy K1,4 oraz grafu pełnego K5.</em>
</p>

Dla N wierzchołków liczba krawędzi gwiazdy wynosi:

$$
|E_{\text{star}}|=N-1
$$

Natomiast liczba krawędzi kliki wynosi:

$$
|E_{\text{clique}}|=\frac{N(N-1)}{2}
$$

| Właściwość | Gwiazda | Klika |
|---|---|---|
| Liczba wierzchołków | N | N |
| Liczba wymaganych krawędzi | N − 1 | N(N − 1)/2 |
| Połączenie wszystkich wierzchołków z centrum | Tak | Tak |
| Połączenie każdej pary wierzchołków | Niewymagane | Wymagane |

Zastosowany algorytm dokładnie rozwiązuje problem istnienia gwiazdy reprezentującej wszystkie sekwencje, ponieważ sprawdza wszystkie potencjalne centra.

Jednocześnie stanowi heurystyczne uproszczenie problemu wyszukiwania kliki.

Znalezienie gwiazdy nie gwarantuje bowiem, że wybrane wierzchołki tworzą klikę. Mogą jednak występować między nimi dodatkowe krawędzie, niewymagane podczas wyszukiwania gwiazdy.

## Implementacja programu

Program został podzielony na funkcje odpowiadające poszczególnym etapom przetwarzania danych.

| Funkcja | Zadanie |
|---|---|
| `Wczytaj_Faste()` | Wczytywanie sekwencji nukleotydowych i ich identyfikatorów |
| `Wczytaj_Qual()` | Wczytywanie ocen jakości |
| `Sprawdz_Dlugosci_Fasta_Qual()` | Kontrola liczby rekordów i długości danych |
| `Filtruj_seq()` | Filtracja nukleotydów na podstawie ocen jakości |
| `ZbudujWierzcholki()` | Generowanie k-merów i wierzchołków grafu |
| `Czy_jest_krawedz()` | Sprawdzanie warunków sąsiedztwa |
| `ZbudujGraf()` | Konstrukcja grafu nieskierowanego |
| `Find_Star()` | Wyszukiwanie gwiazdy |
| `WypiszPoFiltracji()` | Wyświetlanie przefiltrowanych sekwencji i jakości |
| `main()` | Sterowanie przebiegiem programu |

Implementacja wykorzystuje standardowe struktury danych języka C++, przede wszystkim `string`, `vector` oraz dwuwymiarowe wektory reprezentujące listy sąsiedztwa i oceny jakości.

## Wyniki eksperymentalne

### Eksperyment 1 — wyszukiwanie wspólnego motywu

#### Parametry wejściowe

| Parametr | Wartość |
|---|---|
| Plik FASTA | Inst1.fasta |
| Plik QUAL | Inst1.qual |
| Liczba sekwencji | 5 |
| Minimalna jakość Q | 24 |
| Długość motywu k | 7 |
| Maksymalna różnica pozycji | 70 |

#### Znaleziony motyw

```text
GTTGACC
```

| Sekwencja | Identyfikator | Oryginalna pozycja | Motyw |
|---|---|---:|---|
| S1 | DOJHLOP02IXR45 | 83 | GTTGACC |
| S2 | DOJHLOP02FQ7C9 | 41 | GTTGACC |
| S3 | DOJHLOP01BS77S | 70 | GTTGACC |
| S4 | DOJHLOP02GXCIY | 76 | GTTGACC |
| S5 | DOJHLOP02IZYN7 | 28 | GTTGACC |

<p align="center">
    <img src="figures/star_graph.png"
         alt="Gwiazda dla motywu GTTGACC"
         width="500">
</p>

<p align="center">
    <em>Rysunek 2. Wybrane krawędzie gwiazdy dla motywu GTTGACC, odnalezionego w pięciu sekwencjach nukleotydowych po filtracji jakościowej.</em>
</p>

Centrum przedstawionej gwiazdy stanowi wierzchołek pochodzący z pierwszej sekwencji, znajdujący się na oryginalnej pozycji 83.

Dopuszczalna różnica pozycji wynosi:

$$
10k=10\cdot7=70
$$

| Para wierzchołków | Różnica pozycji | Warunek sąsiedztwa |
|---|---:|---|
| S1 – S2 | 42 | Spełniony |
| S1 – S3 | 13 | Spełniony |
| S1 – S4 | 7 | Spełniony |
| S1 – S5 | 55 | Spełniony |

Wszystkie sekwencje zostały reprezentowane w znalezionej gwieździe.

Dodatkowo maksymalna różnica pozycji pomiędzy dowolną parą wybranych wierzchołków wynosi:

$$
p_{\max}-p_{\min}=83-28=55
$$

Zatem:

$$
55\leq70
$$

W tym konkretnym eksperymencie wybrane wierzchołki tworzą również pełną klikę K5.

### Eksperyment 2 — gwiazda bez pełnej kliki

#### Parametry wejściowe

| Parametr | Wartość |
|---|---|
| Plik FASTA | Inst3.fasta |
| Plik QUAL | Inst3.qual |
| Liczba sekwencji | 5 |
| Minimalna jakość Q | 26 |
| Długość motywu k | 6 |
| Maksymalna różnica pozycji | 60 |

#### Znaleziony motyw

```text
CATCGA
```

| Sekwencja | Identyfikator | Oryginalna pozycja |
|---|---|---:|
| S1 | DOJHLOP01CRQND | 29 |
| S2 | DOJHLOP01CIBTP | 95 |
| S3 | DOJHLOP01DTQIX | 38 |
| S4 | DOJHLOP01ELVJP | 30 |
| S5 | DOJHLOP01ER5J9 | 67 |

Centrum przykładowej gwiazdy stanowi wierzchołek S3, znajdujący się na pozycji 38.

| Para wierzchołków | Różnica pozycji | Warunek sąsiedztwa |
|---|---:|---|
| S3 – S1 | 9 | Spełniony |
| S3 – S2 | 57 | Spełniony |
| S3 – S4 | 8 | Spełniony |
| S3 – S5 | 29 | Spełniony |

Wszystkie wybrane wierzchołki są połączone z centrum.

Jednak pomiędzy wierzchołkami S1 i S2 nie istnieje krawędź, ponieważ:

$$
|95-29|=66>60
$$

Analogicznie pomiędzy S2 i S4 różnica pozycji wynosi:

$$
|95-30|=65>60
$$

Znaleziony zbiór wierzchołków zawiera zatem gwiazdę, ale nie jest pełną kliką.

Eksperyment ten demonstruje ograniczenie zastosowanej heurystyki w odniesieniu do problemu wyszukiwania kliki.

## Dodatkowe testy algorytmu

Implementacja została skompilowana za pomocą kompilatora GCC z wykorzystaniem standardu C++17.

Przeprowadzono dodatkowe testy dla siedmiu par plików FASTA i QUAL oraz dwóch zestawów parametrów.

| Instancja | Q = 23, k = 4 | Q = 26, k = 6 |
|---|---|---|
| Fasta1 / Qual1 | AATC | Brak rozwiązania |
| Fasta2 / Qual2 | TTGA | Brak rozwiązania |
| Fasta3 / Qual3 | CTTG | Brak rozwiązania |
| Fasta4 / Qual4 | Brak rozwiązania | Brak rozwiązania |
| Fasta5 / Qual5 | AAGA | Brak rozwiązania |
| inst1_fasta / inst1_qual | TGAC | TGACCT |
| inst2_fasta / inst2_qual | AGTT | Brak rozwiązania |

Wszystkie 14 uruchomień zakończyło się poprawnie.

Brak znalezionej gwiazdy nie oznacza błędu programu, lecz brak rozwiązania spełniającego warunki przy zadanych parametrach.

Przeprowadzono również test negatywny wykorzystujący wcześniejszą, niekompletną wersję pliku QUAL. Program prawidłowo wykrył niezgodność długości sekwencji i ocen jakości, a następnie zakończył działanie.

## Analiza złożoności obliczeniowej

Przyjmijmy następujące oznaczenia:

| Symbol | Znaczenie |
|---|---|
| L | Łączna długość sekwencji wejściowych |
| V | Liczba wygenerowanych wierzchołków grafu |
| E | Liczba krawędzi grafu |
| N | Liczba sekwencji wejściowych |
| k | Długość k-meru |

### 1. Wczytywanie i filtracja danych

Każdy nukleotyd oraz odpowiadająca mu ocena jakości są przetwarzane podczas wczytywania i filtrowania danych.

Dla typowych poprawnych danych wejściowych złożoność wynosi:

$$
O(L)
$$

### 2. Generowanie wierzchołków

Dla każdej przefiltrowanej sekwencji generowane są wszystkie możliwe k-mery.

Utworzenie pojedynczego k-meru wymaga skopiowania k znaków.

Złożoność tego etapu wynosi:

$$
O(Vk)
$$

### 3. Konstrukcja grafu

Funkcja `ZbudujGraf()` sprawdza każdą nieuporządkowaną parę różnych wierzchołków.

Liczba analizowanych par wynosi:

$$
\binom{V}{2}=\frac{V(V-1)}{2}
$$

Sprawdzenie identyczności dwóch k-merów wymaga w najgorszym przypadku porównania k znaków.

Złożoność czasowa konstrukcji grafu wynosi więc:

$$
O(V^2k)
$$

Jest to najbardziej kosztowny obliczeniowo etap algorytmu dla rozbudowanych instancji.

### 4. Wyszukiwanie gwiazdy

Dla każdego potencjalnego centrum tworzony jest wektor kandydatów o długości N.

Następnie analizowana jest lista sąsiedztwa tego wierzchołka.

Ponieważ suma stopni wierzchołków grafu nieskierowanego wynosi:

$$
\sum_{v\in V}\deg(v)=2|E|
$$

złożoność czasowa wyszukiwania gwiazdy wynosi:

$$
O(VN+E)
$$

Dla ustalonej liczby sekwencji można ją uprościć do:

$$
O(V+E)
$$

### Zestawienie złożoności

| Etap algorytmu | Złożoność czasowa |
|---|---|
| Wczytywanie i walidacja danych | O(L) dla typowych danych wejściowych |
| Filtracja jakościowa | O(L) |
| Generowanie k-merów | O(Vk) |
| Konstrukcja grafu | O(V²k) |
| Wyszukiwanie gwiazdy | O(VN + E) |

Całkowita złożoność czasowa w najgorszym przypadku wynosi:

$$
O(L+V^2k+VN+E)
$$

Złożoność pamięciowa:

$$
O(L+Vk+V+E+N)
$$

Wykorzystanie listy sąsiedztwa pozwala uniknąć konieczności przechowywania pełnej macierzy sąsiedztwa o rozmiarze V × V, co ma szczególne znaczenie dla grafów rzadkich.

## Kompilacja i uruchomienie

Program wykorzystuje wyłącznie standardowe biblioteki języka C++.

Nie wymaga instalowania dodatkowych bibliotek bioinformatycznych.

### Pobranie repozytorium

```bash
git clone https://github.com/werner2011/Wyszukiwanie-gwiazdy-w-podciagach-nukleotydowych.git
```

Następnie należy przejść do katalogu zawierającego plik `Zad III.cpp` oraz instancje testowe.

### Windows — PowerShell i GCC

Kompilacja:

```powershell
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic "Zad III.cpp" -o star.exe
```

Uruchomienie:

```powershell
.\star.exe
```

### Linux / WSL

```bash
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic "Zad III.cpp" -o star

./star
```

### Visual Studio 2022

Repozytorium zawiera pliki projektu Visual Studio.

Program można skompilować i uruchomić bezpośrednio za pomocą środowiska Visual Studio.

### Przykład uruchomienia

```text
Podaj nazwe pliku FASTA: Inst1.fasta
Podaj nazwe pliku QUAL: Inst1.qual
Podaj minimalny prog wiarygodnosci: 24
Podaj dlugosc podciagu k z przedzialu <4,9>: 7
```

Oczekiwany wynik:

```text
Znaleziono strukture gwiazdy.
Podciag (motyw): GTTGACC
```

Program wyświetla również przefiltrowane sekwencje, odpowiadające im oceny jakości oraz oryginalne pozycje znalezionych motywów.

### Problemy z kompilacją w środowisku MSYS2 i Conda

W przypadku konfliktu ścieżek do bibliotek Conda oraz MSYS2 kompilator GCC może zakończyć działanie bez utworzenia pliku wykonywalnego.

Zalecane jest korzystanie z terminala MSYS2 UCRT64 lub odpowiednie skonfigurowanie środowiska PowerShell.


## Kontekst naukowy

Projekt łączy zagadnienia z następujących dziedzin:

- bioinformatyka,
- analiza sekwencji DNA,
- ocena jakości danych sekwencyjnych,
- genomika obliczeniowa,
- teoria grafów,
- optymalizacja kombinatoryczna,
- wyszukiwanie wzorców,
- analiza złożoności algorytmów.

Implementacja stanowi przykład transformacji biologicznego problemu wyszukiwania wspólnych motywów nukleotydowych w problem matematyczny rozwiązywany za pomocą struktur grafowych.


## Autor

**Maksymilian Korbik**

Bioinformatyka — Politechnika Poznańska.

Projekt akademicki z zakresu algorytmiki bioinformatycznej, teorii grafów oraz przetwarzania danych sekwencyjnych.

GitHub: [werner2011](https://github.com/werner2011)