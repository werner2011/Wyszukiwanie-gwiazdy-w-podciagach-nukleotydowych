#include <iostream>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <cmath>

using namespace std;

struct Wierzcholek {
    int ID_seq;
    int org_pos;
    string kmer;
};

// Funkcja wczytuj¹ca dane FASTA - uproszczona logika
bool Wczytaj_Faste(const string& nazwa, vector<string>& IDs, vector<string>& sekwencje) {
    ifstream plik(nazwa);
    if (!plik) return false;

    string linia, id, seq;
    while (getline(plik, linia)) {
        if (linia.empty()) {
            continue;
        }
        if (linia[0] == '>') {
            if (!seq.empty()) {
                IDs.push_back(id);
                sekwencje.push_back(seq);
                seq.clear();
            }
            id = linia.substr(1, linia.find(' ') - 1); // Krótsze wyci¹ganie ID
        }
        else {
            seq += linia;
        }
    }
    if (!seq.empty()) {
        IDs.push_back(id);
        sekwencje.push_back(seq);
    }
    return true;
}

// Funkcja wczytuj¹ca dane QUAL - uproszczona logika
bool Wczytaj_Qual(const string& nazwa, vector<vector<int>>& jakosci) {
    ifstream plik(nazwa);
    if (!plik) {
        return false;
    }
    string linia;
    vector<int> obecneQ;
    bool czytam_liczby = false;

    while (getline(plik, linia)) {
        if (linia.empty()) {
            continue;
        }
        if (linia[0] == '>') {
            if (!obecneQ.empty()) {
                jakosci.push_back(obecneQ);
                obecneQ.clear();
            }
            czytam_liczby = true;
        }
        else if (czytam_liczby) {
            stringstream ss(linia);
            int q;
            while (ss >> q) obecneQ.push_back(q);
        }
    }
    if (!obecneQ.empty()) {
        jakosci.push_back(obecneQ);
    }
    return true;
}

// Scalona funkcja: Filtruje i od razu tworzy wierzcho³ki (bez zbêdnych buforów)
vector<Wierzcholek> StworzWierzcholki(const vector<string>& sekwencje,
    const vector<vector<int>>& jakosci,
    int minQuality, int k) {
    vector<Wierzcholek> wierzcholki;

    for (int i = 0; i < sekwencje.size(); i++) {
        string czystaSeq = "";
        vector<int> pozycje;

        // Krok 1: Filtracja (tylko dobre nukleotydy)
        int len = min(sekwencje[i].size(), jakosci[i].size());
        for (int j = 0; j < len; j++) {
            if (jakosci[i][j] >= minQuality) {
                czystaSeq += sekwencje[i][j];
                pozycje.push_back(j + 1); // Pozycja od 1
            }
        }

        // Krok 2: Tworzenie k-merów z przefiltrowanej sekwencji
        if (czystaSeq.length() >= k) {
            for (int j = 0; j <= czystaSeq.length() - k; j++) {
                wierzcholki.push_back({
                    (int)i,
                    pozycje[j],
                    czystaSeq.substr(j, k)
                    });
            }
        }
    }
    return wierzcholki;
}

// Sprawdzenie warunków krawêdzi (zgodnie z zadaniem)
bool Czy_krawedz(const Wierzcholek& a, const Wierzcholek& b, int k) {
    if (a.ID_seq == b.ID_seq) return false;      // Ró¿ne sekwencje
    if (a.kmer != b.kmer) return false;          // Ten sam k-mer
    if (abs(a.org_pos - b.org_pos) > 10 * k) return false; // Bliskoœæ
    return true;
}

// Budowa grafu - lista s¹siedztwa
vector<vector<int>> ZbudujGraf(const vector<Wierzcholek>& wierzcholki, int k) {
    int n = wierzcholki.size();
    vector<vector<int>> graf(n);

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (Czy_krawedz(wierzcholki[i], wierzcholki[j], k)) {
                graf[i].push_back(j);
                graf[j].push_back(i);
            }
        }
    }
    return graf;
}

// Heurystyka gwiazdy
bool ZnajdzGwiazde(const vector<Wierzcholek>& wierzcholki,
    const vector<vector<int>>& graf,
    int liczbaSeq,
    vector<int>& wynik) {

    for (size_t i = 0; i < wierzcholki.size(); i++) {
        // Kandydaci na ramiona gwiazdy (zainicjowane -1)
        vector<int> kandydaci(liczbaSeq, -1);

        // Centrum gwiazdy
        kandydaci[wierzcholki[i].ID_seq] = i;
        int znalezione = 1;

        // Przegl¹d s¹siadów
        for (int sasiad_idx : graf[i]) {
            int idSeq = wierzcholki[sasiad_idx].ID_seq;
            if (kandydaci[idSeq] == -1) {
                kandydaci[idSeq] = sasiad_idx;
                znalezione++;
            }
        }

        // Sukces - mamy reprezentanta z ka¿dej sekwencji
        if (znalezione == liczbaSeq) {
            wynik = kandydaci;
            return true;
        }
    }
    return false;
}

int main() {
    string plikFasta, plikQual;
    int minQuality, k;

    cout << "Podaj pliki (FASTA QUAL): ";
    cin >> plikFasta >> plikQual;
    cout << "Podaj min. jakosc i dlugosc k (4-9): ";
    cin >> minQuality >> k;

    if (k < 4 || k > 9) {
        cout << "Niepoprawne k!" << endl;
        return 1;
    }

    vector<string> IDs, sekwencje;
    vector<vector<int>> jakosci;

    if (!Wczytaj_Faste(plikFasta, IDs, sekwencje) || !Wczytaj_Qual(plikQual, jakosci)) {
        cerr << "Blad odczytu plikow!" << endl;
        return 1;
    }

    // Scalony krok: filtracja + tworzenie wierzcho³ków
    vector<Wierzcholek> wierzcholki = StworzWierzcholki(sekwencje, jakosci, minQuality, k);

    if (wierzcholki.empty()) {
        cout << "Brak wierzcholkow po filtracji." << endl;
        return 0;
    }

    auto graf = ZbudujGraf(wierzcholki, k);
    vector<int> wynik;

    if (ZnajdzGwiazde(wierzcholki, graf, sekwencje.size(), wynik)) {
        cout << "\n== ZNALEZIONO MOTYW: " << wierzcholki[wynik[0]].kmer << " ==" << endl; // Centrum ma poprawny kmer
        for (int idx : wynik) {
            const auto& w = wierzcholki[idx];
            cout << "Seq: " << IDs[w.ID_seq] << " | Poz: " << w.org_pos
                << " | Podciag: " << w.kmer << endl;
        }
    }
    else {
        cout << "Nie znaleziono motywu." << endl;
    }

    return 0;
}