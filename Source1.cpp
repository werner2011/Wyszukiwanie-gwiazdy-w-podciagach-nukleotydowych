#include <iostream>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <cstdlib>
using namespace std;
//Struktura opisuj¹ca wierzcho³ek grafu 
/* int ID_seq - numer sekwencji
* int org_pos - oryginalna pozycja w sekwencji (od 1)
* kmer - string opisuj¹cy kmer utworzony w trakcie budowy grafu (podci¹g)
*/
struct Wierzcholek {
    int ID_seq;
    int org_pos;
    string kmer;
};
// Prosta reprezentacja grafu: lista sasiedztwa
// graf[i] zawiera indeksy wierzcholkow, z ktorymi i-ty wierzcholek jest polaczony krawedzia
//typedef definiuje alias Graf 
typedef vector< vector<int> > Graf;
/* IDs - referencja do wektora, do którego dopiszemy identyfikatory sekwencji
* sekwencje - referencja do wektora, do którego dopiszemy sekwencje nukleotydowe
*/
bool Wczytaj_Faste(const string& Nazwa_pliku, vector<string>& IDs, vector<string>& sekwencje) {
    //strumien wejsciowy z pliku *
    ifstream plik(Nazwa_pliku);
    //good - przeæwiczyæ 
    if (!plik.good()) {
        return false;
    }
    string linia;
    string id = "";
    string seq = "";

    while (getline(plik, linia)) {
        if (linia.size() == 0) {
            continue;
        }

        if (linia[0] == '>') {
            // zapisz poprzednia sekwencje (jesli byla)
            if (seq.size() > 0) {
                IDs.push_back(id);
                sekwencje.push_back(seq);
                seq.clear();
            }

            // usun znak '>' i obetnij po spacji
            id = linia.substr(1);
            int spacja = id.find(' ');
            if (spacja != string::npos) {
                id = id.substr(0, spacja);
            }
        }
        else {
            // linia z nukleotydami
            seq = seq + linia;
        }
    }
    if (seq.size() > 0) {
        IDs.push_back(id);
        sekwencje.push_back(seq);
    }
    return true;
}
//Wektor wektor - budowa macierzy - * 
bool Wczytaj_Qual(const string& nazwa_pliku, vector< vector<int> >& jakosci) {
    ifstream plik(nazwa_pliku);
    if (!plik.good()) {
        return false;
    }
    string linia;
    //Tymczasowy wektor na liczby jakoœci dla aktualnej sekwencji 
    vector<int> ObecneQ;
    bool czytam_liczby = false;
    while (getline(plik, linia)) {
        if (linia.size() == 0) {
            continue;
        }
        if (linia[0] == '>') {
            // napotkalismy nowy naglowek, zapisz dotychczasowe jakosci
            if (!ObecneQ.empty()) {
                jakosci.push_back(ObecneQ);
                ObecneQ.clear();
            }
            czytam_liczby = true;
        }
        else if (czytam_liczby) {
            // linia z liczbami jakosci
            stringstream ss(linia);
            int q;
            while (ss >> q) {
                ObecneQ.push_back(q);
            }
        }
    }
    if (!ObecneQ.empty()) {
        jakosci.push_back(ObecneQ);
    }
    return true;
}
void FiltrujIStworzWierzcholki(const vector<string>& sekwencje, const vector< vector<int> >& jakosci, int minQuality, int k, vector<Wierzcholek>& wierzcholki) {
    wierzcholki.clear();
    int liczbaSeq = sekwencje.size();

    for (int i = 0; i < liczbaSeq; i++) {

        string PrzefiltrowaneSeq = "";
        vector<int> oryginalnePozycje;

        int dlugoscSeq = sekwencje[i].size();
        int dlugoscQual = jakosci[i].size();
        int len;

        if (dlugoscSeq < dlugoscQual) {
            len = dlugoscSeq;
        }
        else {
            len = dlugoscQual;
        }

        // filtracja wedlug jakosci i zapamietanie pozycji
        for (int j = 0; j < len; j++) {
            if (jakosci[i][j] >= minQuality) {
                PrzefiltrowaneSeq = PrzefiltrowaneSeq + sekwencje[i][j];
                oryginalnePozycje.push_back(j + 1); // pozycja od 1
            }
        }

        int dlugoscFiltr = PrzefiltrowaneSeq.size();

        // tworzenie k-merow z przefiltrowanej sekwencji
        if (dlugoscFiltr >= k) {
            for (int j = 0; j <= dlugoscFiltr - k; j++) {
                Wierzcholek w;
                w.ID_seq = i;
                w.org_pos = oryginalnePozycje[j];
                w.kmer = PrzefiltrowaneSeq.substr(j, k);
                wierzcholki.push_back(w);
            }
        }
    }
}
// Dwa wierzcholki sa polaczone krawedzia, jesli:
// - pochodza z roznych sekwencji
// - maja ten sam k-mer
// - roznica pozycji w sekwencjach nie wieksza niz 10 * k
bool JestKrawedz(const Wierzcholek& a,
    const Wierzcholek& b,
    int k)
{
    if (a.ID_seq == b.ID_seq) {
        return false;
    }
    if (a.kmer != b.kmer) {
        return false;
    }

    int roznica = a.org_pos - b.org_pos;
    if (roznica < 0) {
        roznica = -roznica;
    }

    if (roznica > 10 * k) {
        return false;
    }

    return true;
}
void ZbudujGraf(const vector<Wierzcholek>& wierzcholki,
    int k,
    Graf& graf)
{
    int n = wierzcholki.size();
    graf.clear();
    graf.resize(n);
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (JestKrawedz(wierzcholki[i], wierzcholki[j], k)) {
                // graf nieskierowany: dodajemy "w obie strony"
                graf[i].push_back(j);
                graf[j].push_back(i);
            }
        }
    }
}

// ================== Heurystyka gwiazdy ==================
//
// Szukamy struktury typu gwiazda:
// - wybieramy wierzcholek jako centrum
// - staramy sie dobrac po jednym sasiadzie z kazdej sekwencji
//   (korzystamy z listy sasiedztwa graf[centrum])
//
// Funkcja zwraca true, jesli znalazla strukture gwiazdy
// wynikowe_indeksy[s] = indeks wierzcholka reprezentujacego sekwencje s
// znaleziony_motyw = k-mer centrum gwiazdy
//
bool ZnajdzGwiazde(const vector<Wierzcholek>& wierzcholki,
    const Graf& graf,
    int liczbaSeq,
    vector<int>& wynikowe_indeksy,
    string& znaleziony_motyw)
{
    int n = wierzcholki.size();
    wynikowe_indeksy.clear();
    znaleziony_motyw = "";

    for (int i = 0; i < n; i++) {
        const Wierzcholek& centrum = wierzcholki[i];

        // candidates[s] = indeks wierzcholka z sekwencji s (lub -1)
        vector<int> candidates(liczbaSeq, -1);
        candidates[centrum.ID_seq] = i;
        int znalezione = 1;

        // przechodzimy po sasiedztwie centrum w grafie
        const vector<int>& sasiedzi = graf[i];

        for (int t = 0; t < sasiedzi.size(); t++) {
            int j = sasiedzi[t];              // indeks sasiada
            const Wierzcholek& sasiad = wierzcholki[j];

            int idSeq = sasiad.ID_seq;
            if (candidates[idSeq] == -1) {
                candidates[idSeq] = j;
                znalezione++;
            }
        }

        if (znalezione == liczbaSeq) {
            wynikowe_indeksy = candidates;
            znaleziony_motyw = centrum.kmer;
            return true; // znaleziono gwiazde
        }
    }

    // nie znaleziono zadnego centrum, ktore tworzy gwiazde
    return false;
}
int main(void)
{
    int minQuality;
    int k = 0;
    string plikFasta;
    string plikQual;

    cout << "Podaj nazwe pliku Fasta: ";
    cin >> plikFasta;
    cout << "Podaj nazwe pliku Qual: ";
    cin >> plikQual;

    cout << "Podaj minimalny prog jakosci: ";
    cin >> minQuality;

    while (k < 4 || k > 9) {
        cout << "Podaj dlugosc podciagu k <4,9>: ";
        cin >> k;
    }

    // Wczytanie sekwencji i jakosci
    vector<string> IDs;
    vector<string> sekwencje;
    vector< vector<int> > jakosci;

    if (!Wczytaj_Faste(plikFasta, IDs, sekwencje)) {
        cerr << "Blad: nie udalo sie wczytac pliku FASTA!" << endl;
        return 1;
    }

    if (!Wczytaj_Qual(plikQual, jakosci)) {
        cerr << "Blad: nie udalo sie wczytac pliku QUAL!" << endl;
        return 1;
    }

    if (sekwencje.size() != jakosci.size()) {
        cerr << "Blad: rozna liczba sekwencji w FASTA i QUAL!" << endl;
        return 1;
    }

    int liczbaSeq = sekwencje.size();

    // Filtracja wg progu jakosci i budowa wierzcholkow (k-merow)
    vector<Wierzcholek> wierzcholki;
    FiltrujIStworzWierzcholki(sekwencje, jakosci, minQuality, k, wierzcholki);

    if (wierzcholki.empty()) {
        cout << "Brak wierzcholkow po filtracji. Zmien parametry lub instancje." << endl;
        return 0;
    }

    cout << "Utworzono " << wierzcholki.size() << " wierzcholkow." << endl;

    // Budowa grafu (lista sasiedztwa)
    Graf graf;
    ZbudujGraf(wierzcholki, k, graf);
    cout << "Zbudowano graf na podstawie krawedzi (warunek z zadania)." << endl;

    // Szukanie struktury gwiazdy
    vector<int> wynikowe_indeksy;
    string znaleziony_motyw;
    bool sukces = ZnajdzGwiazde(wierzcholki, graf, liczbaSeq,
        wynikowe_indeksy, znaleziony_motyw);

    if (sukces) {
        cout << "\n== ZNALEZIONO STRUKTURE GWIAZDY ==" << endl;
        cout << "Wspolny podciag (k-mer): " << znaleziony_motyw << endl;

        for (int s = 0; s < wynikowe_indeksy.size(); s++) {
            int idx = wynikowe_indeksy[s];
            const Wierzcholek& w = wierzcholki[idx];

            cout << "Sekwencja ID: " << IDs[w.ID_seq] << endl;
            cout << "Pozycja w sekwencji (oryginalna): " << w.org_pos << endl;
            cout << "Podciag (k-mer): " << w.kmer << endl;
            cout << "-------------------------------------" << endl;
        }
    }
    else {
        cout << "Nie znaleziono struktury gwiazdy spelniajacej warunki." << endl;
        cout << "Sprobuj zmienic prog jakosci lub dlugosc k." << endl;
    }
    return 0;
}
