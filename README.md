# nucplot-pipeline

Automated pipeline for running **NUCPLOT** on protein–nucleic acid crystal structures (PDB files).  
Compiles HBPLUS + NUCPLOT from source, runs both hydrogen-bond and non-bonded contact calculations, generates PostScript/PDF diagrams, and exports all contacts to Excel.

---

## What it does

```
PDB file
   │
   ├─► hbplus -h 2.7 -d 3.35 -a 0   →  .hb2  (hydrogen bonds)
   ├─► hbplus -h 2.9 -d 3.9  -N     →  .nb2  (non-bonded contacts)
   └─► nucplot <pdb>                 →  nucplot.ps + <stem>.bond
                                         │
                                         ├─► ps2pdf → <stem>_nucplot.pdf
                                         └─► parse_bonds.py → contacts.xlsx
```

---

## Repository structure

```
nucplot-pipeline/
├── run_nucplot.sh          # single PDB pipeline
├── run_nucplot_batch.sh    # batch runner for multiple PDBs
├── scripts/
│   └── parse_bonds.py      # parse .bond files → Excel
├── src/
│   ├── hbplus/             # HBPLUS v3.2 source (place here)
│   └── nucplot/            # NUCPLOT v1.0 source (place here)
├── data/                   # put your .pdb files here
├── results/                # output goes here (auto-created)
└── README.md
```

---

## Setup

### 1. Clone the repo

```bash
git clone https://github.com/<you>/nucplot-pipeline.git
cd nucplot-pipeline
```

### 2. Add source code

HBPLUS and NUCPLOT source must be placed in `src/`:

```
src/hbplus/   ← contents of hbplus.tar.gz
src/nucplot/  ← contents of nucplot.tar.gz
```

> Download from: https://www.ebi.ac.uk/thornton-srv/software/NUCPLOT/

The pipeline compiles them automatically on first run.

### 3. Install dependencies

| Tool | Purpose | Install |
|------|---------|---------|
| `gcc` / `make` | compile HBPLUS | `sudo apt install build-essential` |
| `ghostscript` | PS → PDF | `sudo apt install ghostscript` |
| `python3` + `openpyxl` | Excel export | `pip install openpyxl` |

---

## Usage

### Single PDB

```bash
chmod +x run_nucplot.sh
./run_nucplot.sh data/8EXA.pdb
# output → results/8EXA/
```

### Multiple PDBs

```bash
chmod +x run_nucplot_batch.sh
./run_nucplot_batch.sh data/8EXA.pdb data/9LIR.pdb data/9NVU.pdb
# or
./run_nucplot_batch.sh data/*.pdb
```

### Parse bond files → Excel

```bash
# single structure
python scripts/parse_bonds.py results/8EXA/8EXA.bond

# all results at once
python scripts/parse_bonds.py results/*/
python scripts/parse_bonds.py results/*/*.bond --out all_contacts.xlsx

# print summary only, no Excel
python scripts/parse_bonds.py results/*/*.bond --no-excel
```

---

## Output files (per structure)

| File | Description |
|------|-------------|
| `<stem>.hb2` | HBPLUS hydrogen bonds |
| `<stem>.nb2` | HBPLUS non-bonded contacts |
| `<stem>.bond` | NUCPLOT bond file (human-readable contact list) |
| `nucplot.ps` | NUCPLOT PostScript diagram |
| `<stem>_nucplot.pdf` | PDF version of the diagram |
| `hb2.log` / `nb2.log` | HBPLUS run logs |
| `nucplot.log` | NUCPLOT run log |

---

## HBPLUS parameters

The pipeline runs HBPLUS **twice**, matching the criteria in the original `nucplot.scr`:

| Run | Flags | Output | Purpose |
|-----|-------|--------|---------|
| H-bonds | `-h 2.7 -d 3.35 -a 0` | `.hb2` | Strict distance, relaxed angle |
| Non-bonded | `-h 2.9 -d 3.9 -N` | `.nb2` | Loose — van der Waals neighbours |

Key flags:

| Flag | Meaning |
|------|---------|
| `-h <Å>` | Maximum H–A (hydrogen–acceptor) distance |
| `-d <Å>` | Maximum D–A (donor–acceptor) distance |
| `-a <°>` | Minimum D–H–A angle (0 = no angle constraint) |
| `-N` | Generate neighbour list → writes `.nb2` instead of `.hb2` |

---

## Structures used in this project

| PDB | Protein | Organism |
|-----|---------|---------|
| 8EXA | IsDra2 (TnpB) | *Deinococcus radiodurans* |
| 9LIR | enIscB | Synthetic construct |
| 8IAZ | IS200/IS605 transposase | *Firmicutes bacterium* AM43-11BH |
| 9NVU | OruFIscB | Metagenome |
| 7XHT | OgeuIscB | Metagenome |

---

## Requirements summary

```
gcc >= 7
make
ghostscript (ps2pdf)
python >= 3.8
openpyxl >= 3.0   (pip install openpyxl)
```

---

## License

Scripts in this repo: MIT.  
HBPLUS and NUCPLOT are © their respective authors — see `src/hbplus/confid.txt` and `src/nucplot/confid.txt`.
