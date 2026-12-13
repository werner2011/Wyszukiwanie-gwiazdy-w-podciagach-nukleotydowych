# Nucleotide Motif Star Search

![C++](https://img.shields.io/badge/C++-00599C?style=for-the-badge&logo=cplusplus&logoColor=white)
![Bioinformatics](https://img.shields.io/badge/Bioinformatics-228B22?style=for-the-badge)
![Graph Theory](https://img.shields.io/badge/Graph_Theory-orange?style=for-the-badge)
![Algorithms](https://img.shields.io/badge/Algorithms-purple?style=for-the-badge)
![GCC](https://img.shields.io/badge/GCC-C++17-blue?style=for-the-badge)

## Overview

An academic bioinformatics project focused on nucleotide motif discovery using graph theory, sequencing quality scores and combinatorial algorithms.

The implementation searches for a star structure in an undirected graph constructed from nucleotide subsequences extracted from quality-filtered DNA sequences.

The project was developed as part of university coursework in bioinformatics and combines biological sequence processing with discrete mathematics and algorithm design.

## Objectives

- Processing nucleotide sequences in FASTA format.
- Processing nucleotide quality scores in QUAL format.
- Quality-based filtering of sequencing data.
- Preserving original nucleotide positions.
- Generating k-mers using a sliding window.
- Constructing undirected graphs using adjacency lists.
- Searching for a complete star containing one vertex from each sequence.
- Exploring star-based heuristics for clique discovery.

## Input Data

The algorithm requires two corresponding input files:

| Format | Description |
|---|---|
| FASTA | Nucleotide sequences and their identifiers |
| QUAL | Numerical quality scores assigned to individual nucleotides |

Each nucleotide must have exactly one corresponding quality score. FASTA and QUAL records must be provided in the same order.

The repository contains sequencing datasets and modified benchmark instances designed to evaluate the algorithm under different quality thresholds and motif lengths.

### Algorithm Parameters

| Parameter | Description |
|---|---|
| Q | Minimum accepted nucleotide quality score |
| k | Length of the nucleotide motif, from 4 to 9 |
| 10k | Maximum allowed difference between original motif starting positions for adjacent vertices |

## Algorithm Workflow

```mermaid
flowchart TD
    A["FASTA file"] --> C["Input validation"]
    B["QUAL file"] --> C
    C --> D{"Matching record counts and lengths?"}
    D -->|No| E["Terminate program"]
    D -->|Yes| F["Quality-based sequence filtering"]
    F --> G["Preserve original nucleotide positions"]
    G --> H["Generate k-mers"]
    H --> I["Construct undirected graph"]
    I --> J["Search for star center"]
    J --> K{"All sequences represented?"}
    K -->|Yes| L["Return motif and original positions"]
    K -->|No| M["Continue searching"]
    M --> N{"More candidate centers?"}
    N -->|Yes| J
    N -->|No| O["No complete star found"]
```

## Mathematical Foundations

### 1. Quality-Based Filtering

Let a nucleotide sequence be represented as:

$$
S_i = (s_{i,1},s_{i,2},\ldots,s_{i,n_i})
$$

with the corresponding quality vector:

$$
Q_i = (q_{i,1},q_{i,2},\ldots,q_{i,n_i})
$$

A nucleotide is retained if its quality score satisfies:

$$
q_{i,j} \geq Q_{\min}
$$

The resulting sequence contains only retained nucleotides, together with their original positions and quality scores.

Example:

```text
Original sequence:    A C G T T G A C
Quality scores:      31 12 29 30  8 32 27 31
Quality threshold:   Q = 25

Filtered sequence:    A G T G A C
Original positions:   1 3 4 6 7 8
```

### 2. K-mer Generation

A sliding window of length k is applied to each filtered sequence.

For a filtered sequence of length m, the number of generated k-mers is:

$$
N_k = \max(0,m-k+1)
$$

Example for k = 4:

```text
Filtered sequence: AGTGAC

AGTG
 GTGA
  TGAC
```

Each generated k-mer becomes a graph vertex.

### 3. Graph Representation

The algorithm constructs an undirected graph:

$$
G=(V,E)
$$

Each vertex stores:

- Source sequence index.
- Original nucleotide starting position.
- Nucleotide subsequence of length k.

The following C++ structure is used:

```cpp
struct Wierzcholek
{
    int ID_seq;
    int org_pos;
    string kmer;
};
```

The graph is represented using an adjacency list:

```cpp
typedef vector<vector<int>> Graf;
```

Two vertices are connected if all three conditions are satisfied:

$$
ID_u \neq ID_v
$$

$$
kmer_u = kmer_v
$$

$$
|p_u-p_v| \leq 10k
$$

Therefore, adjacent vertices represent identical nucleotide motifs originating from different sequences and occurring within the permitted positional distance.

### 4. Star Search Algorithm

The algorithm considers every graph vertex as a potential star center.

For each candidate center, its adjacency list is traversed to select one representative vertex from each remaining sequence.

A complete star is found when every input sequence is represented.

```text
FOR each vertex v in graph:

    Initialize candidate vector with -1
    Select v as the star center

    FOR each neighbor u of v:

        IF the source sequence of u is not represented:
            Select u
            Increase the number of represented sequences

    IF all sequences are represented:
        Return the selected vertices and nucleotide motif

Return no solution
```

For N input sequences, a successful result contains a spanning star of the form:

$$
K_{1,N-1}
$$

The selected vertices may also contain additional edges.

### Star Structure vs. Clique

A clique requires every pair of selected vertices to be adjacent. A star only requires each selected vertex to be connected to the center.

```mermaid
flowchart LR
    subgraph Star["Star K1,4"]
        C((Center))
        C --- A((S1))
        C --- B((S2))
        C --- D((S3))
        C --- E((S4))
    end
    subgraph Clique["Clique K5"]
        V1((1)) --- V2((2))
        V1 --- V3((3))
        V1 --- V4((4))
        V1 --- V5((5))
        V2 --- V3
        V2 --- V4
        V2 --- V5
        V3 --- V4
        V3 --- V5
        V4 --- V5
    end
```

The implemented algorithm exhaustively examines potential star centers. It is exact for detecting a complete star under the defined graph model, but serves as a heuristic relaxation of the clique discovery problem.

Finding a star does not necessarily guarantee that the selected vertices form a clique.

## Implementation

| Function | Description |
|---|---|
| `Wczytaj_Faste()` | Reads nucleotide sequences and identifiers from FASTA files |
| `Wczytaj_Qual()` | Reads nucleotide quality scores |
| `Sprawdz_Dlugosci_Fasta_Qual()` | Validates record counts and sequence lengths |
| `Filtruj_seq()` | Filters nucleotides according to the quality threshold |
| `ZbudujWierzcholki()` | Generates k-mers and graph vertices |
| `Czy_jest_krawedz()` | Evaluates graph adjacency conditions |
| `ZbudujGraf()` | Constructs the undirected graph |
| `Find_Star()` | Searches for a complete star |
| `WypiszPoFiltracji()` | Displays filtered sequences and quality scores |
| `main()` | Controls input, execution and result presentation |

## Example Results

### Experiment 1 — Successful Motif Discovery

Input parameters:

| Parameter | Value |
|---|---|
| FASTA | Inst1.fasta |
| QUAL | Inst1.qual |
| Number of sequences | 5 |
| Quality threshold | 24 |
| Motif length | 7 |
| Maximum edge distance | 70 |

Identified nucleotide motif:

```text
GTTGACC
```

| Sequence identifier | Original position | Motif |
|---|---:|---|
| DOJHLOP02IXR45 | 83 | GTTGACC |
| DOJHLOP02FQ7C9 | 41 | GTTGACC |
| DOJHLOP01BS77S | 70 | GTTGACC |
| DOJHLOP02GXCIY | 76 | GTTGACC |
| DOJHLOP02IZYN7 | 28 | GTTGACC |

The result can be represented as the following star structure:

```mermaid
flowchart TD
    C["S1: GTTGACC, p=83"]
    C ---|"42"| A["S2: p=41"]
    C ---|"13"| B["S3: p=70"]
    C ---|"7"| D["S4: p=76"]
    C ---|"55"| E["S5: p=28"]

    style C fill:#d97706,color:#ffffff
```

All five sequences contain the identified motif after quality filtering.

Furthermore, the maximum pairwise positional difference is:

$$
83-28=55 \leq 70
$$

In this particular experiment, the selected vertices also form a complete clique.

### Experiment 2 — Star Without a Complete Clique

| Parameter | Value |
|---|---|
| FASTA | Inst3.fasta |
| QUAL | Inst3.qual |
| Quality threshold | 26 |
| Motif length | 6 |
| Maximum edge distance | 60 |

Identified motif:

```text
CATCGA
```

| Sequence identifier | Original position |
|---|---:|
| DOJHLOP01CRQND | 29 |
| DOJHLOP01CIBTP | 95 |
| DOJHLOP01DTQIX | 38 |
| DOJHLOP01ELVJP | 30 |
| DOJHLOP01ER5J9 | 67 |

```mermaid
flowchart TD
    C["S3: CATCGA, p=38"]
    C ---|"9"| A["S1: p=29"]
    C ---|"57"| B["S2: p=95"]
    C ---|"8"| D["S4: p=30"]
    C ---|"29"| E["S5: p=67"]

    style C fill:#d97706,color:#ffffff
```

Although all vertices are connected to the center, the positional difference between S1 and S2 is:

$$
|95-29|=66>60
$$

Consequently, the result satisfies the star search conditions but does not constitute a complete clique.

## Additional Testing

The implementation was compiled using GCC with the C++17 standard and tested on seven additional FASTA/QUAL dataset pairs.

| Dataset | Q = 23, k = 4 | Q = 26, k = 6 |
|---|---|---|
| Fasta1 / Qual1 | AATC | No solution |
| Fasta2 / Qual2 | TTGA | No solution |
| Fasta3 / Qual3 | CTTG | No solution |
| Fasta4 / Qual4 | No solution | No solution |
| Fasta5 / Qual5 | AAGA | No solution |
| inst1_fasta / inst1_qual | TGAC | TGACCT |
| inst2_fasta / inst2_qual | AGTT | No solution |

All 14 executions completed successfully.

An additional negative test using an archived incomplete QUAL file confirmed that the program terminates when sequence and quality lengths differ.

## Computational Complexity

Let:

- L denote the total length of the input nucleotide sequences.
- V denote the number of generated graph vertices.
- E denote the number of graph edges.
- N denote the number of input sequences.
- k denote the motif length.

| Algorithm stage | Time complexity |
|---|---|
| Input processing and validation | O(L) for typical valid inputs |
| Quality filtering | O(L) |
| K-mer generation | O(Vk) |
| Graph construction | O(V²k) |
| Star search | O(VN + E) |

Graph construction dominates the computational cost because all unordered pairs of vertices are examined.

Total worst-case time complexity:

$$
O(L+V^2k+VN+E)
$$

Memory complexity:

$$
O(L+Vk+V+E+N)
$$

The adjacency list provides a compact representation when the graph is sparse.

## Compilation and Execution

The project uses the C++ Standard Library and does not require external bioinformatics libraries.

### Windows — PowerShell with GCC

Clone the repository:

```bash
git clone https://github.com/werner2011/Wyszukiwanie-gwiazdy-w-podciagach-nukleotydowych.git
```

Navigate to the repository and then to the directory containing `Zad III.cpp` and the benchmark instances.

Compile:

```powershell
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic "Zad III.cpp" -o star.exe
```

Run:

```powershell
.\star.exe
```

### Linux / WSL

```bash
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic "Zad III.cpp" -o star
./star
```

### Visual Studio 2022

The repository includes Visual Studio project files.

Open the solution or project, build the application and execute it.

### Example Input

```text
Podaj nazwe pliku FASTA: Inst1.fasta
Podaj nazwe pliku QUAL: Inst1.qual
Podaj minimalny prog wiarygodnosci: 24
Podaj dlugosc podciagu k z przedzialu <4,9>: 7
```

Expected result:

```text
Znaleziono strukture gwiazdy.
Podciag (motyw): GTTGACC
```

The application also displays the original positions of the identified motif in every sequence.

### MSYS2 / Conda Compatibility

If GCC terminates without creating an executable in PowerShell, check for conflicts between Conda and MSYS2 library paths.

Using the native MSYS2 UCRT64 terminal is recommended in such cases.

## Scientific and Computational Context

The project combines concepts from:

- Bioinformatics.
- DNA sequence analysis.
- Sequencing quality assessment.
- Computational genomics.
- Graph theory.
- Combinatorial optimization.
- Pattern matching.
- Algorithm complexity analysis.

The implementation demonstrates how a biological sequence analysis problem can be transformed into a mathematical graph problem and solved using graph-theoretical methods.

## Current Limitations

- FASTA and QUAL records are assumed to occur in the same order.
- QUAL record identifiers are not independently validated by the application.
- Input parsers do not provide comprehensive validation of malformed records.
- Quality filtering may create k-mers from nucleotides that were not adjacent in the original sequence.
- Only exact motif matches are considered.
- Only the first complete star is returned.
- The algorithm does not guarantee discovery of a complete clique.
- Graph construction has quadratic complexity with respect to the number of vertices.
- Automated regression tests are not yet included.


## Author

**Maksymilian Korbik**

Bioinformatics student at Poznan University of Technology.

Academic project in bioinformatics, graph theory and computational algorithms.

GitHub: [werner2011](https://github.com/werner2011)