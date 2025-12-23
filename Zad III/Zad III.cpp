#include <iostream>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cmath>
#include <algorithm>

using namespace std;

// Wierzcholek grafu = jeden k-mer po filtracji
// Po odfiltrowaniu s³abych pozycji (o niskiej jakosci) tworzymy
//k-mery z pozostalych fragmentow. Kazdy taki k-mer to jeden wierzcholek

struct Wierzcholek {
    int ID_seq;  //indeks sekwencji, z ktorej pochodzi dany k-mer 
    int org_pos; //oryginalna pozycja w sekwencji przed filtracja 
    string kmer; //k-mer (przechowuje ciag nukleotydow o dlugosci k) 
    //int filt_pos; //jakosc po filtracji 
};
//Alias dla grafu
/* vector<vector<int>> to lista sasiedztwa
* Typ Graf reprezentuje graf nieskierowany w postaci listy sasiedztwa, gdzie graf [i]
* zawiera liste indeksow wierzcholkow sasiadujacych z wierzcholkiem i.
*/
typedef vector<vector<int>> Graf;
/* Funkcja boolowska do wczytywania pliku FASTA, zwraca wartosc typu logicznego (true, false)
* const string&Nazwa_pliku - nazwa pliku FASTA, z ktorego czytamy plik - sekwencje
* vector<string>&IDs wektor, do ktorego wpiszemy identyfikatory sekwencji (>DO..)
* vector<string>&sekwencje - wektor, do ktorego wpiszemy sekwencje nukleotydowe
*/
bool Wczytaj_Faste(const string& Nazwa_pliku,
    vector<string>& IDs,
    vector<string>& sekwencje) {
    /* Otwarcie pliku
    * ifstream plik(Nazwa_pliku) - tworzy strumien wejsciowy z pliku o podanej nazwie
    * probujemy otworzyc plik do czytania
    */
    ifstream plik(Nazwa_pliku);
    //sprawdza czy strumien jest w dobrym stanie 
    // !plik.good() - plik nie istnieje, brak uprawnien, zwracamy false 
    if (!plik.good()) {
        return false;
    }
    //Jesli nie da sie otworzyc pliku FASTA, przerywamy funkcje

    /*Zmienne pomocnicze:
    * linia - tu przechowujemy kazda kolejna linie tekstu wczytana z pliku
    * id - aktualnie przetwarzany identyfikator sekwencji (bez >)
    * seq - aktualnie budowana sekwencja nukleotydow (³¹czymy kolejne linie z literami {A,C,G,T}
    */
    string linia;
    string id;
    string seq;
    /* petla while czytajaca plik linia po linii:
    * - petla dzia³a dopoki odaje sie odczytac nowa linie
    * - czytamy kolejne linie z pliku do zmiennej linia
    */
    while (getline(plik, linia)) {
        //Jesli linia jest pusta "" to ignorujemy ja i przechodzimy do kolejnej iteracji petli while 
        if (linia.empty()) {
            continue;
        }
        //Sprawdzenie czy linia to naglowek, w formacie FASTA linie zaczynajace sie od > to naglowki (identyfikatory sekwencji)
        // linie bez > to fragmenty sekwencji nukleotydowej 
        if (linia[0] == '>') {
            // Zapisz poprzednia sekwencje (jesli byla)
            /* Gdy natrafiamy na nowy nag³ówek > oznacza to, ¿e:
            * - dotychczas odczytywaliœmy jak¹œ sekwencjê (linie bez >) i ta sekwencja w³aœnie siê skoñczy³a
            * warunek (!seq.empty()) - sprawdza czy mamy ju¿ zbudowan¹ jak¹œ sekwencje w seq.
            * Dla pierwszego nag³ówka seq jest jeszcze puste
            * IDs.push_back(id) - dokladamy aktualny identyfikator do wektora IDs
            * sekwencje.push_back(seq) - dodajemy zbudowana sekwencje do wektora sekwencje
            * seq.clear() - czyscimy seq, zeby zaczac budowac nastepna sekwencje od pustego stringa
            */
            if (!seq.empty()) {
                IDs.push_back(id);
                sekwencje.push_back(seq);
                seq.clear();
            }
            // Wyciagniecie ID z naglowka:
            /* id = linia.substr(1); - substr(1) - tworzy podciag od znaku o indeksie 1 do konca
            * int spacja - id.find(' ') - szukamy pierwszej spacji w id,
            * jesli naglowek ma dodatkowe informacje po ID, to po pierwszej spacji zaczyna sie reszta
            * Warunek if (spacja != string::npos) - string::npos oznacza, ze nie znaleziono spacji
            * Jesli spacja zosta³a znaleziona, bierzemy tylko fragment id od poczatku do tej spacji
            * czyli z DOJHLOP01D9IBA length=93 zostaje DOJHLOP01D9IBA
            */
            id = linia.substr(1);
            int spacja = id.find(' ');
            if (spacja != string::npos) {
                id = id.substr(0, spacja);
            }
        }
        /*Jesli linia NIE zaczyna sie od >:
        * traktujemy j¹ jako fragment sekwencji nukleotydowej i dopisujemy j¹ na koniec aktualnie budowanej sekwencji
        * W FASTA sekwencja mo¿e byæ rozbita na kilka linii:
        * ACGTACGTAC
          GTACGT
          dzieki seq+=linia z kilku linii robi sie jeden ciag:
          ACGTACGTACGTACGT
        */
        else {
            // Fragment sekwencji
            seq += linia;
        }
    }

    // Ostatnia sekwencja
    //Koniec pliku po while, dla ostaniej sekwencji w pliku nie pojawia sie naglowek, wiec nie zosta³a jeszcze zapisana
    //Jesli seq nie jest puste dopisujemy aktualna sekwencje seq do sekwencje i aktualny id do IDs 
    if (!seq.empty()) {
        IDs.push_back(id);
        sekwencje.push_back(seq);
    }
    return true;
}
/* Naglowek funkcji:
* -const string& nazwa_pliku: nazwa pliku QUAL, który wczytujemy
* -vector<vector<int>>& jakosci: tu zapisujemy wynik
* jakosci.size() - liczba sekwencji
* jakosci [i] - wektor liczb jakosci dla i-tej sekwencji
* jakosci [i][j] - jakosc j-tego nukleotydu w sekwencji i
*/
bool Wczytaj_Qual(const string& nazwa_pliku,
    vector<vector<int>>& jakosci) {
    //Otwarcie pliku - tworzy strumien do czytania z pliku 
    ifstream plik(nazwa_pliku);
    //sprawdza czy strumien jest w dobrym stanie 
    //gdy nie uda³o sie otworzyc pliku, zwraca false 
    if (!plik.good()) {
        return false;
    }

    string linia; //zmienna przechowuj¹ca aktualnie wczytan¹ liniê tekstu z pliku 
    vector<int> ObecneQ; //tymczasowy wektor na liczby jakosci dla jednej sekwencji 
    //W wektorze zbieramy liczby a¿ do kolejnego nag³ówka > 
    //Flaga logiczna - dotyczy tego czy funckja jest w trybie czytania liczb jakosci 
    // czytam liczby=true, gdy zobaczymy naglowek > 
    bool czytam_liczby = false;
    //Petla while czytajaca plik linia po linii 
    while (getline(plik, linia)) { //czytamy kolejne linie z pliku do zmiennej linia 
        if (linia.empty()) { //linia pusta, przechodzimy do kolejnej iteracji 
            continue;
        }
        /*Sprawdzenie pierwszego znaku linii, nag³ówki rozpoczynaj¹ siê od >
        * Jeœli pierwszy znak linii to nag³ówek to zapisujemy poprzedni blok jakoœci
        */
        if (linia[0] == '>') {
            // Zapisz poprzedni blok jakosci
            if (!ObecneQ.empty()) {
                //Zapisz iczby jakosci dla zakonczonej sekwencji 
                jakosci.push_back(ObecneQ);
                //czyœcimy tymczasowy wektor, ¿eby zacz¹æ zbieraæ liczby dla kolejnej sekwencji 
                ObecneQ.clear();
            }
            //Tryb czytania liczb - linia interpretowana jako zestaw liczb jakosci 
            czytam_liczby = true;
        }
        //Linia nie zaczyna sie od >  (sygnalizuje to flaga)
        else if (czytam_liczby) {
            //Utworzenie strumienia tekstowego z linii 
            stringstream ss(linia);
            int q; //zmienna na czytana liczbe 
            while (ss >> q) { //Czytanie kolejnych liczb z linii 
                //Dodanie kolejnej liczby jakosci do listy dla bie¿¹cej sekwencji 
                ObecneQ.push_back(q);
            }
        }
    }
    //Po wyjsciu z pêtli - koniec pliku 
    //Dopisanie ostatnich elementow do wektora jakosci - bez tracenia jakosci dla ostatniej sekwencji 
    if (!ObecneQ.empty()) {
        jakosci.push_back(ObecneQ);
    }

    return true;
}
//Filtracja sekwencji po jakosci 
//Argumenty:
/* const vector<string>& sekwencje - sekwencje nukleotydowe wczytane z FASTA
*  const vector<vector<int>>& jakosci - jakosci z pliku QUAL, jakosci[i][j] - jakosc pozycji j w sekwencji i
* int minQuality - minimalny prog jakosci (pozycje z jakoscia <minQuality s¹ odrzucane, z jakoscia >= zachowywane)
* vector<string>& przefiltrowane - zapis przefiltrowanych sekwencji
* vector<vector<int>>& org_pos - mapowanie: nowa sekwencja --> pozycje w starej
* org_pos[i][k] - oryginalna pozycja od(1) k-tego znaku w przefiltrowane [i]
* vector<vector<int>> &przefiltrowane jakosci - jakosci odpowiadaj¹ce tylko pozostawionym znakom 
*/
void Filtruj_seq(const vector<string>& sekwencje,
    const vector<vector<int>>& jakosci,
    int minQuality,
    vector<string>& przefiltrowane,
    vector<vector<int>>& org_pos, 
    vector<vector<int>>&przefiltrowane_jakosci) {
    //ustalenie ile mamy sekwencji (ile sekwencji filtrujemy) 
    int liczbaSeq = sekwencje.size(); //ile sekwencji filtruje? 
    if (jakosci.size() != liczbaSeq) {
        cerr << "Blad liczba sekwencji w FASTA " << liczbaSeq
            << " != liczby sekwencji w QUAL " << jakosci.size() <<endl;
        return;
    }
    // Przygotuj wektory wynikowe: 
    przefiltrowane.assign(liczbaSeq, string()); //ustawia rozmiar przefiltrowane na liczbaSeq, kazdy element to pusty string 
    org_pos.assign(liczbaSeq, vector<int>()); //kazdy element to pusty wektor vector<int> 
    przefiltrowane_jakosci.assign(liczbaSeq, vector<int>()); //ustawienie pustego wektora na przefiltrowane jakosci 
    /*Petla zewnêtrzna iteruj¹ca po ka¿dej sekwencji 
    */
    for (int i = 0; i < liczbaSeq; ++i) {
        if (sekwencje[i].size() != jakosci[i].size()) {
            cerr << "BLAD: niezgodna dlugosc dla sekwencji i=" << (i + 1)
                << " seq=" << sekwencje[i].size()
                << " qual=" << jakosci[i].size() << ".\n";
            cerr << "Instancja jest bledna: QUAL musi miec tyle liczb, co FASTA ma znakow.\n";
            return;
        }
        //bezpieczne czytanie, nie wyjdzie poza zakres 
        /* usuwa problemy np. z bialymi znakami 
        * wczeœniej mog³y istnieæ rozbie¿noœci 
        */
        //int len = min(sekwencje[i].size(), jakosci[i].size());
        //petla po pozycjach (do len - minimum z dwóch d³ugoœci) 
        int dlugoscSeq = sekwencje[i].size(); 
        for (int j = 0; j < dlugoscSeq; ++j) {
            if (jakosci[i][j] >= minQuality) {
                przefiltrowane[i].push_back(sekwencje[i][j]); //dodanie przefiltrowanych nukleotydów do wynikowego wektora 
                org_pos[i].push_back(j + 1); //zapamiêtanie oryginalnej pozycji 
                przefiltrowane_jakosci[i].push_back(jakosci[i][j]); //dodanie do wynikowego wektora przefiltrowanych jakoœci nukleotydów 
            }
        }
    }
}
//Argumenty: 
/*const vector<string>& przefiltrowane - sekwencje po filtracji
* const vector<vector<int>>& oryginalne_pozycje-oryginalny numer pozycji w nieprzefiltrowanej sekwencji, z ktorej pochodzi j-ty znak
* int k - dlugosc k-meru
* vector<Wierzcholek>& wierzcholki - wektor, do ktorego zapisujemy wszystkie zbudowane k-mery jako wierzcholki grafu
*/
void ZbudujWierzcholki(const vector<string>& przefiltrowane,
    const vector<vector<int>>& oryginalne_pozycje, int k,
    vector<Wierzcholek>& wierzcholki) {

    wierzcholki.clear(); //wyczyszczenie wektora wynikowego
    int liczbaSeq = przefiltrowane.size(); //ile mamy sekwencji

    for (int i = 0; i < liczbaSeq; ++i) { //pêtla zewnetrzna po sekwencjach
        const string& seq = przefiltrowane[i]; //referencja na aktualnie analizowana sekwencje nukleotydow
        const vector<int>& poz = oryginalne_pozycje[i]; //wektor oryginalnych pozycji dla konkretnej sekwencji 

        int dlugosc = seq.size();
        if (dlugosc < k) { //gdy dlugosc mniejsza niz k przerwij iteracje 
            continue;
        }
        /* Okno przesuwne
        * przesuwamy okno od poczatku sekwencji do ostatniej mozliwej pozycji k-mera
        * 
        */
        for (int j = 0; j <= dlugosc - k; ++j) {

            Wierzcholek w; //utworzenie pustej struktury wierzcholek 
            w.ID_seq = i; //k-mer pochodzi z sekwencji i-tej 
           // w.filt_pos = j; //w przefiltrowanej sekwencji zaczyna sie na indeksie j 
            w.org_pos = poz[j]; //oryginalna pozycja pierwszego nukleotydu w FASTA
            w.kmer = seq.substr(j, k); //wycinanie - pobranie seq i wyciecie fragmentu od pozycji j na k-znaków
            wierzcholki.push_back(w);//wypelniony danymi wierzcholek wrzucony do wektora wierzcholki
        }
    }
}

bool Czy_jest_krawedz(const Wierzcholek& a, const Wierzcholek& b, int k) {
    // Nie laczymy k-merow z tej samej sekwencji
    if (a.ID_seq == b.ID_seq) {
        return false;
    }
    // Musza miec identyczny k-mer
    if (a.kmer != b.kmer) {
        return false;
    }
    // Pozycje w sekwencjach nie moga byc za daleko
   // abs - wartosc bezwglêdna
    int roznica = abs(a.org_pos - b.org_pos);
    //Roznica pozycji jest wieksza ni¿ 10*k, odrzucamy 
    if (roznica > 10 * k) {
      return false;
    }
    return true;
}
//Argumenty: 
// - const vector<Wierzcholek>& wierzcholki - gotowa lista werzcholkow 
// - int k - dlugosc k-meru 
// - Graf& graf - struktura, w ktorej zbudujemy listê s¹siedztwa 
void ZbudujGraf(const vector<Wierzcholek>& wierzcholki, int k, Graf& graf) {
    //Liczba wierzcholkow 
    int n = wierzcholki.size();
    //inicjalizacja grafu w postaci listy sasiedztwa 
    graf.assign(n, vector<int>()); //rozmiar grafu na n, ka¿dy element pocz¹tkowo pustym wektorem 

    //Ka¿da para wierzcho³ków przejrzana tylko raz 
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            //Sprawdzanie, czy jest krawêdŸ miêdzy par¹ 
            if (Czy_jest_krawedz(wierzcholki[i], wierzcholki[j], k)) {
                //Dodanie krawedzi do listy sasiedztwa 
                graf[i].push_back(j);
                graf[j].push_back(i);
            }
        }
    }
}

// --- Szukanie gwiazdy ---
// Szukamy wierzcholka, ktory jest centrum i jest polaczony
// (przez identyczny k-mer) z wierzcholkami z kazdej sekwencji.
/* const vector<Wierzcholek>& wierzcholki - liczba wszystkich wierzcholkow (k-merow)
* const Graf& graf - graf w postaci listy sasiedztwa
* int liczbaSeq - ile mamy sekwencji (czyli liczba wierzcholkow gwiazdy)
* vector<int>& wynikowe_indeksy - zapisujemy, które wierzcho³ki wesz³y do gwiazdy
* string& znaleziony_motyw - w tej zmiennej zapisujemy tekst k-meru, który definiuje gwiazdê
*/
bool Find_Star(const vector<Wierzcholek>& wierzcholki, const Graf& graf, int liczbaSeq, vector<int>& wynikowe_indeksy,
    string& znaleziony_motyw) {

    //liczba wszystkich wierzcho³ków w grafie (k-merów) 
    int n = wierzcholki.size(); //Usuniecie inta 
    //czyszczenie wektora i stringa wynikowego 
    wynikowe_indeksy.clear();
    znaleziony_motyw.clear();

    //Petla for po wszystkich wierzcholkach w grafie 
    //zalozenie, ze jakis wierzcholek i bedzie centrum gwiazdy 
    for (int i = 0; i < n; ++i) {
        //Pobranie referencji do i-tego wierzcholka i nazwanie go centrum 
        const Wierzcholek& centrum = wierzcholki[i];
        /* z wierzcholka centrum odczytujemy:
        * centrum.ID_seq - z której sekwencji pochodzi
        * centrum.kmer - tekst motywu
        */

        // Tworzenie tablicy candidates - kto bedzie w gwie¿dzie 
        vector<int> candidates(liczbaSeq, -1); //utworzenie wektora o dlugosci liczbaSeq, kazdy element ma wartosc -1 na pocz¹tku 
        candidates[centrum.ID_seq] = i; // centrum jest pierwszym wierzcholkiem gwiazdy 
        int znalezione = 1; // jedna sekwencja znaleziona do gwiazdy 
        /*Zaczynamy budowaæ gwiazdê od centrum: na razie gwiazda ma tylko jeden wierzcho³ek – samo centrum.
        Teraz bêdziemy dok³adaæ do niej s¹siadów z innych sekwencji.
        */

        // Przegladamy sasiadow centrum
        for (int j : graf[i]) {
            //graf[i] - lista sasiadow wierzcholka i 
            //int j : graf[i] - dla kazdego indeksu j znajdujacego siê w liœcie sasiadow wierzcholka i 
            //Bierzemy wszystkie wierzcholki po³¹czone krawêdzi¹ z centrum 

            //Odczyt informacji o s¹siedzie 
            const Wierzcholek& sasiad = wierzcholki[j]; //bierzemy referencjê do wierzcholka o indeksie j - jest to sasiad centrum 
            int idSeq = sasiad.ID_seq; // zapisujemy, z której sekwencji pochodzi ten s¹siad 

            //Czy sekwencja tego s¹siada jest ju¿ reprezentowana w gwieŸdzie? 
            //1. Sprawdzamy czy w tablicy candidates dla sekwencji idSeq mamy wybrany jakiœ wierzcho³ek 
            // -1 oznacza, ¿e jeszcze nie mamy nic z tej sekwencji 
            // Gdy nie wybrano ¿adnego wierzcho³ka z tej sekwencji 
            // candidates[idSeq] = j; -> zapisujemy indeks j jako reprezentanta sekwencji idSeq w gwiedzie 
            if (candidates[idSeq] == -1) {
                candidates[idSeq] = j;
                ++znalezione; //zwiekszenie licznika, ile sekwencji mamy pokrytych gwiazd¹ 
            }
        }
        //Jesli liczba sekwencji reprezentowanych w potencjalnej gwieŸdzie jest rowna ca³kowitej liczbie sekwencji w danych 
        // to mamy po jednym wierzcholku z kazdej sekwencji i wszystkie one s¹ po³¹czone z centrum 
        /* Warunek spe³niony:
        * - kopiujemy wektor candidates do wynikowe_indeksy
        * - znaleziony_motyw z centrum zapisany
        * Krawêdzie ³¹cz¹ tylko k-mery o identycznym podci¹gu, wiêc wszystkie wierzcho³ki gwiazdy maj¹ ten sam motyw, co centrum
        */
        if (znalezione == liczbaSeq) {
            wynikowe_indeksy = candidates;
            znaleziony_motyw = centrum.kmer;

            //Sygna³, ¿e znaleziono gwiazdê  
            return true;
        }
    }

    return false;
}
void WypiszPoFiltracji(const vector<string>& IDs,
    const vector<string>& przefiltrowane,
    const vector<vector<int>>& przefiltrowane_jakosci) {
    cout << "\nSekwencje po filtracji: \n";
    for (int i = 0; i < IDs.size(); ++i) {
        cout << "\nSekwencja " << i+1 << " ID=" << IDs[i] << endl;
        cout << "Nukleotydy  = " << przefiltrowane[i] << "\n";
        cout << "Jakosci = ";
        for (int j = 0; j < przefiltrowane_jakosci[i].size(); ++j) {
            cout << przefiltrowane_jakosci[i][j] << " "; 
        }
        cout << endl;
    }
}

void Sprawdz_Dlugosci_Fasta_Qual(const vector<string>& IDs,
    const vector<string>& sekwencje,
    const vector<vector<int>>& jakosci) {
    cout << "\nKontrola dlugosci plikow fasta i qual\n";
    cout << " Warunek: len(FASTA) == len(QUAL)\n\n";

    for (int i = 0; i < IDs.size(); ++i) {
        int lenF = sekwencje[i].size();
        int lenQ = jakosci[i].size();

        cout << "SEQ " << i+1 << " ID=" << IDs[i]
            << " dlugosc FASTA=" << lenF
            << " dlugosc QUAL=" << lenQ;

        if (lenF == lenQ) {
            cout << "  OK\n";
        }
        else {
            cout << "  BLAD roznica=" << (lenF - lenQ) <<endl;
        }
    }
    cout <<endl;
}
/* void Sprawdz_Dlugosci_Fasta_Qual(const vector<string>& IDs,
	const vector<string>& sekwencje, const vector<vector<int>>& jakosci) {
	cout << "\nKontrola dlugosci plikow fasta i qual \n"; 
	cout << "Warunek: len(FASTA) == len(QUAL)\n\n";
	for (int i = 0; i < IDs.size(); ++i) {
		int lenF = sekwencje[i].size(); 
		int lenQ = jakosci[i].size(); 
		cout << "SEQ " << (i + 1) << " ID=" << IDs[i] << " lenFasta= " << lenF << "lenQual=" << lenQ;
		if (lenF == lenQ) {
			cout << " OK\n";
		}
		else {
			int roznica = (lenF - lenQ);
			cout << "Blad (roznica " << roznica << "\n";
		}
	}
	cout << endl;
}
*/

int main(void) {
    string plikFasta; //zmienna na nazwe pliku FASTA
    string plikQual; //Zmienna na nazwe pliku QUAl
    int minQuality; //minimalny próg wiarygodnoœci 
    int k = 0; //dlugosc k-meru (pocz¹tkowo 0) 

    //Wczytanie nazw plikow do programu 
    cout << "Podaj nazwe pliku FASTA: ";
    cin >> plikFasta;
    cout << "Podaj nazwe pliku QUAL: ";
    cin >> plikQual;
    // Wczytanie jakosci 
    cout << "Podaj minimalny prog wiarygodnosci: ";
    cin >> minQuality;
    //Wczytanie dlugosci k-meru 
    while (k < 4 || k > 9) {
        cout << "Podaj dlugosc podciagu k z przedzialu <4,9>: ";
        cin >> k;
    }
    //Przygotowanie struktur na dane:
    /* IDs - tu bêd¹ identyfikatory sekwencji z pliku FASTA
    * sekwencje - same ci¹gi nukleotydów z FASTA
    * jakosci - tu bêd¹ listy wartosci jakosci z QUAL,
    * jakosci[i] odpowiada sekwencji sekwencje[i]
    */
    vector<string> IDs;
    vector<string> sekwencje;
    vector<vector<int>> jakosci;

    vector<int> jakosci_inst1 = {
        22, 14, 31 ,28 ,22 ,30 ,31, 23 ,15, 27 ,27 ,27, 26, 13, 24, 29 ,28, 16, 31, 31,
        27 ,28, 32 ,24 ,31, 25, 29, 28, 24 ,24 ,18 ,19, 28, 27 ,18 ,29, 25, 24 ,30, 24,
        27, 32 ,26 ,27 ,24 ,24, 18 ,26 ,25 ,22 ,10 ,27 ,26, 12, 32 ,30 ,25 ,28 ,31, 31,
        26, 26 ,24 ,26, 31, 27 ,31, 27 ,12 ,29 ,28 ,28 ,30 ,31, 30 ,33, 34 ,31 ,34 ,33,
        28 ,29 ,31, 35 ,34 ,33 ,27 ,24 ,16, 20 ,32, 32, 25 ,26 ,29 ,26, 25 ,30 ,27, 26,
        12 ,30, 31, 27 ,23, 31, 30, 26
    }; 
    cout << "Dlugosc jakosci :" << endl;
    cout << jakosci_inst1.size(); 
    //Zabezpieczenia 
    if (!Wczytaj_Faste(plikFasta, IDs, sekwencje)) {
        cerr << "Blad: nie udalo sie wczytac pliku FASTA: " << plikFasta << endl;
        return 1;
    }
    if (!Wczytaj_Qual(plikQual, jakosci)) {
        cerr << "Blad: nie udalo sie wczytac pliku QUAL: " << plikQual << endl;
        return 1;
    }
    if (sekwencje.size() != jakosci.size()) {
        cerr << "Blad: rozna liczba sekwencji w FASTA i QUAL!" << endl;
        return 1;
    }

    Sprawdz_Dlugosci_Fasta_Qual(IDs, sekwencje, jakosci);

    //Zapisanie ile mamy sekwencji 
    int liczbaSeq = sekwencje.size(); //usuniecie inta 

    // 1. Filtracja po jakosci
    vector<string> przefiltrowane; //wektor na sekwencje po filtracji jakosciowej 
    vector<vector<int>> oryginalnePozycje; //wektor na pozycje w oryginalnych sekwencjach 
    vector<vector<int>>przefiltrowane_jakosci; 
    Filtruj_seq(sekwencje, jakosci, minQuality, przefiltrowane, oryginalnePozycje, przefiltrowane_jakosci);
    //Trzeba zapisaæ do pliku nowe wartosci po filracji (qual), ¿eby k-mery by³y budowane z odpowiednio przygotowanych wierzcholow

    bool Verbose = true; 
    if (Verbose) {
        WypiszPoFiltracji(IDs, przefiltrowane, przefiltrowane_jakosci);
    }

    vector<Wierzcholek> wierzcholki;

    ZbudujWierzcholki(przefiltrowane, oryginalnePozycje, k, wierzcholki);


    if (wierzcholki.empty()) {
        cout << "BLAD: Brak wierzcholkow!" << endl;
        cout << "Zmniejsz k lub obniz prog jakosci." << endl;
        return 0;
    }

    Graf graf;
    ZbudujGraf(wierzcholki, k, graf);


    vector<int> wynikowe_indeksy;
    string znaleziony_motyw;
    bool sukces = Find_Star(wierzcholki, graf, liczbaSeq, wynikowe_indeksy, znaleziony_motyw);

    if (sukces) {
        cout << "Znaleziono strukture gwiazdy." << endl;
        cout << "Podciag (motyw): " << znaleziony_motyw << endl;
        cout << "------------------------------------" << endl;

        for (int s = 0; s < wynikowe_indeksy.size(); ++s) {
            int idx = wynikowe_indeksy[s];
            const Wierzcholek& w = wierzcholki[idx];

            cout << "Sekwencja ID: " << IDs[w.ID_seq] << endl;
            cout << "Pozycja w sekwencji: " << w.org_pos << endl;
            cout << "Podciag: " << w.kmer << endl;
            cout << "------------------------------------" << endl;
        }
    }
    else {
        cout << "Nie znaleziono struktury gwiazdy spelniajacej warunki." << endl;
    }
    return 0;
}

