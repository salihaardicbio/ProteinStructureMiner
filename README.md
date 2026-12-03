# ProteinStructureMiner

**Protein structure retrieval and prediction pipeline for mature proteins.**

Finds or predicts a 3D structure for the **mature form** (signal peptide removed) of every protein in a FASTA file: SignalP 6.0 → RCSB PDB → AlphaFold DB → ColabFold.

```bash
git clone https://github.com/salihaardicbio/ProteinStructureMiner.git
```

## Pipeline

```mermaid
flowchart TD
    IN[/"Input protein FASTA"/]

    subgraph PC["structure_cascade.py · your PC"]
        direction TB
        V["1 · Validate<br/>20 canonical amino acids,<br/>exact duplicates removed"]
        O["2 · Origin<br/>header IDs → UniProt / NCBI / RCSB<br/>fallback: UniParc exact sequence"]
        OK{"Origin found?"}
        SP["3 · SignalP 6.0<br/>eukarya or other setting<br/>→ signalp_results.xlsx"]
        CUT["Remove Sec/SPI and Tat/SPI only<br/>eukarya: only Sec/SPI is predicted<br/>other: Sec/SPII, Tat/SPII, Sec/SPIII kept"]
        FULL["Keep full sequence<br/>not suitable for SignalP"]
        MAT[/"&lt;input&gt;_signal_sequence_cleaved.fasta<br/>mature sequences"/]
        PDB["4a · RCSB PDB entry must have:<br/>• 100% identity over the whole mature sequence <br/>• coordinates for every mature residue <br/>• overall resolution ≤ 2.5 Å <br/>• the same species <br/>extra residues: reported, known tags named"]
        PDBOK{"Accepted?"}
        AF["4b · AlphaFold DB model must have:<br/>• the mature sequence 100% identical in it <br/>• mean pLDDT of the mature part ≥ 75"]
        AFOK{"Accepted?"}
        ERR["Lookup failed - re-run<br/>not sent to ColabFold"]
        CFIN[/"colabfold_input.fasta"/]
    end

    subgraph HPC["4c · ColabFold on the HPC · run_pipeline.sh"]
        direction TB
        HEAD["Head node<br/>install LocalColabFold + weights,<br/>01_prepare_fasta.py,<br/>MSAs from ColabFold MMseqs2 server"]
        ARR["SLURM array · 02_predict_array.slurm<br/>one task per protein, GPU first, CPU fallback:<br/>AlphaFold2 ptm, 5 models, 3 recycles,<br/>AMBER relax of top-ranked model"]
        SUM["Summary job · summarize_colabfold.py<br/>mean pLDDT, pTM, max PAE"]
        RUN[/"~/af_runs/&lt;run&gt;/<br/>predicted_relaxed_structures/<br/>summary.tsv · colabfold_raw/"/]
    end

    READ["structure_cascade.py --colabfold-dir<br/>reads models back,<br/>flags mean pLDDT &lt; 70 as low confidence"]
    OUT[/"final_report.xlsx<br/>structures/ · structures.tar.gz"/]

    IN --> V --> O --> OK
    OK -- "eukarya / other" --> SP --> CUT --> MAT
    OK -- "unknown" --> FULL --> MAT
    MAT --> PDB --> PDBOK
    PDBOK -- "yes" --> OUT
    PDBOK -- "no" --> AF --> AFOK
    AFOK -- "yes" --> OUT
    AFOK -- "no" --> CFIN
    PDBOK -. "lookup error" .-> ERR
    AFOK -. "lookup error" .-> ERR
    CFIN --> HEAD --> ARR --> SUM --> RUN
    RUN -- "copy back to PC" --> READ --> OUT

    classDef file fill:#eef4ff,stroke:#4a6fa5,color:#1a1a1a
    classDef decision fill:#fff6e0,stroke:#c08a00,color:#1a1a1a
    classDef warn fill:#fdecea,stroke:#b3261e,color:#1a1a1a
    class IN,MAT,CFIN,RUN,OUT file
    class OK,PDBOK,AFOK decision
    class ERR warn
```

Steps 1–4b and reading the ColabFold results back run on your PC (`structure_cascade.py`); step 4c runs on the HPC (`run_pipeline.sh`), or locally with `run_local_colabfold.sh`.

Each protein stops at the first structure source that meets the criteria below.

## Repository contents

| File | Runs on | Purpose |
|---|---|---|
| `structure_cascade.py` | your PC (Windows/Linux) | Steps 1–4: validation, origin, SignalP, PDB and AlphaFold DB search; writes `colabfold_input.fasta` and reads ColabFold results back |
| `run_pipeline.sh` | HPC head node (SLURM) | Step 4c on the cluster: installs LocalColabFold if needed, fetches MSAs, submits one SLURM task per protein, summarizes the results |
| `02_predict_array.slurm` | HPC compute nodes | One prediction per array task, on a GPU when the job has one, otherwise on CPU; submitted by `run_pipeline.sh` |
| `run_local_colabfold.sh` | Ubuntu / WSL2 with a GPU or CPU | Step 4c on your own machine instead of the HPC; uses the GPU automatically when one is found |
| `00_install_localcolabfold.sh` | Linux / HPC head node | Installs LocalColabFold (pixi-based installer) in `~/software/localcolabfold` |
| `01_prepare_fasta.py` | anywhere | Cleans a FASTA for ColabFold (safe IDs, removes `*`, length filter 30–1500 aa) |
| `summarize_colabfold.py` | anywhere | One-row-per-protein summary (mean pLDDT, pTM, max PAE) of a ColabFold run |
| `requirements.txt` | – | Python packages for `structure_cascade.py` |

---

## Methodology

### 1. Validation
- Only sequences made of the 20 canonical amino acids are kept. A terminal `*` is removed first; use `--keep-stop` to reject such records instead.
- Exact duplicate sequences are removed, and the first occurrence is kept.
- **Original FASTA IDs are kept.** Characters that cannot appear in file names (`|`, `/`, spaces) are replaced by `_` in file names only. The cleaved FASTA keeps the exact original ID.

### 2. Origin (eukarya / other)
SignalP 6.0 needs to know whether a protein comes from a eukaryote (`eukarya`) or from bacteria/archaea (`other`). The origin is taken from the FASTA header and checked in this order. The first source that gives a clear answer wins.

| Source in header | Example | Looked up with |
|---|---|---|
| UniProt accession | `sp\|P11111\|…`, `AF-Q9X0Z3-F1` | UniProt REST (organism lineage) |
| NCBI protein accession | `WP_…`, `XP_…`, `ACF95883.1` | NCBI Entrez (TaxId → Taxonomy) |
| GenBank/ENA nucleotide accession | `AF144089.1`, `FR727681.1` | NCBI Entrez nucleotide (TaxId → Taxonomy) |
| Taxon ID | `OX=169388` | NCBI Taxonomy |
| Species name | `[Pseudomonas putida]`, `OS=Fusarium solani` | NCBI Taxonomy |
| PDB ID | `4EB0`, `4EB0_1`, `8s7z` | RCSB source organism; if not classifiable, the organism of the UniProt entry linked to the PDB entry (RCSB and PDBe SIFTS) |

The NCBI lineage decides the label: **Eukaryota → `eukarya`**, **Bacteria or Archaea → `other`**. Viruses, metagenomes and unresolved names give no label.

If the header gives no answer, the script checks **[UniParc](https://www.uniprot.org/help/uniparc)** next. UniParc lists every database record (UniProtKB, PDB, RefSeq, EMBL, …) that holds exactly this sequence. The organisms of those records decide the origin if they all agree. The lookup uses the sequence checksum on rest.uniprot.org, and the script confirms the entry's sequence is identical. If that service fails, it falls back to EBI's Proteins API.

A protein whose origin cannot be found this way is labelled **`unknown`** and reported as **not suitable for SignalP analysis**. This mostly concerns MGnify `MGYP…` metagenome proteins, proteins whose only record is a metagenome, and headers without IDs. Such proteins are listed in the `not_suitable_for_signalp` sheet and in `run.log`. **SignalP is not run for them, and their full sequence is kept** for the structure search. (BLAST was tried for this, but remote NCBI searches could take an hour per protein, so it was removed.)

> **Tip:** if you know a protein's origin from the literature, add the organism to its header, e.g. `>UMG-SP-1 8s7z [uncultured bacterium]`. The script then uses it.

### 3. Signal peptides (SignalP 6.0)
- SignalP runs with each protein's organism setting (`eukarya` or `other`). Proteins of `unknown` origin are not analysed (see above).
- > **Only secretory signal peptides are removed: Sec/SPI (`SP`) and Tat/SPI (`TAT`).**
  > Lipoprotein signal peptides (Sec/SPII `LIPO`, Tat/SPII `TATLIPO`) and pilin-like signal peptides (Sec/SPIII `PILIN`) are **predicted and reported but kept in the sequence**. These proteins are searched with their full sequence.
- The sequence is cut at SignalP's predicted cleavage site. The cleavage-site probability (`CS Pr`) is reported. There is no probability cut-off.
- **eukarya vs other:** the removal rule is the same for both, but SignalP 6.0 predicts different classes. In `eukarya` mode it only predicts Sec/SPI or no signal peptide (Tat, lipoprotein and pilin-like signal peptides are not known in eukaryotes), so every predicted signal peptide is removed. In `other` mode it predicts all five types; Sec/SPI and Tat/SPI are removed, Sec/SPII, Tat/SPII and Sec/SPIII are kept.
- **Output: `signalp_results.xlsx`**: one row per protein with the likelihood of every class, SignalP's prediction, the cleavage site and its probability, the removed signal peptide, and what was done to the sequence (see *Output files*).
- **Output: `<input name>_signal_sequence_cleaved.fasta`**
  - It contains **all** proteins, with the same IDs and with the signal peptide removed where one was predicted.
  - Each header is tagged `[signal_peptide=1-35_removed (Sec/SPI)]`, `[no_signal_peptide_removed]` or `[signalp_not_run_origin_unknown]`.

All structure searches below use these mature sequences.

### 4a. RCSB PDB (experimental structures)
A PDB structure is accepted only if **all** of these hold:
1. **100 % identity, no substitutions and no gaps**, over the **whole mature sequence**. No residue of the mature protein may be missing from the crystallised construct. Extra residues in the construct, such as a His-tag, are fine.
2. **Every residue has coordinates.** The mmCIF file is downloaded and each mature residue must have a Cα atom. This catches loops or termini that were disordered in the crystal. For multi-chain entries, the most complete chain is used and reported.
3. **Resolution ≤ 2.5 Å** (`--max-resolution`). Entries without a resolution, such as NMR structures, are rejected.
4. **Same species.** The source organism of the PDB entity, taken from the mmCIF file, must match the protein's own organism (genus and species; strains and subspecies are ignored, and `Genus sp.` matches any species of that genus). The protein's organism comes from the origin step and the header. If either side has no usable name (e.g. "uncultured bacterium", "metagenome"), the entry is accepted and the report says the species was not compared.

Candidate entries come from the RCSB sequence search **and from UniParc**. UniParc candidates are PDB entries recorded with exactly the mature sequence, or with the full sequence including the signal peptide. They pass through the same checks.

**Extra residues are reported, not rejected.** Residues the PDB construct has before or after the mature sequence (taken from the full construct sequence in the mmCIF file) do not decide whether an entry is accepted. They are listed in the report (`extra_residues`, e.g. `N-terminal MGSSHHHHHHSSGLVPRGSH (20 aa: His-tag + thrombin site)`), and the script says what they are:
- **known tags and protease sites**, named in `known_tags`: His-tag (≥ 5 H), Strep-tag II, FLAG, Myc, HA, Avi, S-tag, T7-tag, TEV, thrombin and PreScission site; up to 12 other (linker) residues around them still count as explained;
- **short cloning or protease-site remnants**, e.g. N-terminal `M`, `GS`, `GSH`, `SNA`, `GPLGS`; C-terminal `LE`, `KLAAALE`;
- at the N-terminus, **the end of the protein's own removed signal peptide**;
- anything else is reported as `unknown, not a known tag`, e.g. native residues of a longer isoform or a fusion partner.

`extra_residues_explained` is `yes` when everything extra is one of the first three, `no (unknown residues)` otherwise, and `no extra residues` when the construct is exactly the mature protein. Check entries with `no` before using them: the structure may be of a longer construct whose extra part influences the fold.

Up to 10 entries per protein are checked, best resolution first (`--max-pdb-checks`), so a rejected entry does not stop the search: the next one is tried. If none passes, the reason for the closest one is noted, e.g. `11 residues without coordinates (100-110)`, and the protein goes to AlphaFold DB.

### 4b. AlphaFold DB (predicted models)
- **Candidate models** come from:
  - UniProt accessions of records with **exactly** the mature or full sequence (UniParc), tried first, Swiss-Prot before TrEMBL
  - UniProt accessions in the header
  - RefSeq/GenBank protein and nucleotide accessions mapped to UniProt
  - UniProt accessions linked to PDB IDs in the header and to the protein's PDB hits (RCSB and [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/4eb0), following [pdb2uniprot](https://github.com/johnnytam100/pdb2uniprot))
  - an exact-sequence lookup by MD5 checksum
- **Acceptance:** the **mature sequence must occur 100 % identical, as one continuous stretch, in the model**. AlphaFold DB models are full UniProt sequences, so they often still contain the signal peptide. Such models are accepted and **labelled**:

| Status | Meaning |
|---|---|
| `Accepted` | model sequence = mature sequence |
| `Accepted (model includes signal peptide)` | model = removed signal peptide + mature sequence |
| `Accepted (model includes extra residues)` | model has other extra residues (e.g. a propeptide or a different start) |

  The note gives the model residues that make up the mature protein, e.g. `mature protein = model residues 36-293`.
- **Confidence:** mean pLDDT of the **mature part** must be ≥ 75 (`--min-plddt`). The whole-model pLDDT is also reported.

### 4c. ColabFold (prediction)
- Everything still without a structure is written to `colabfold_input.fasta`, as mature sequences. You can predict them on the HPC (`run_pipeline.sh`), on your own Linux/WSL2 machine (`run_local_colabfold.sh`), or directly from the cascade (`--run-colabfold`). The results are read back with `--colabfold-dir`.
- ColabFold settings used by the HPC pipeline: AlphaFold2 (`alphafold2_ptm`), 5 models, 3 recycles, MSAs from the public ColabFold MMseqs2 server, AMBER relaxation of the top-ranked model only.
- The cascade uses the relaxed top-ranked model when it exists, otherwise the unrelaxed one.
- Models with mean pLDDT < 70 are flagged `Accepted (low confidence)`.
- Proteins whose database lookups failed because of network or server errors are **not** sent to ColabFold, because a structure may exist. They are marked `Lookup failed - re-run`.

---

## Installation

### structure_cascade.py
```bat
pip install -r requirements.txt
```

#### SignalP 6.0
SignalP is licensed separately and is free for academic use. Request it from [DTU Health Tech](https://services.healthtech.dtu.dk/services/SignalP-6.0/).
- **Mode must match the package:** the **fast** package runs only `--signalp-mode fast`. For `slow` or `slow-sequential`, download the slow_sequential package.
- **Python version:** SignalP 6 needs PyTorch < 2, which is not available for Python ≥ 3.12. Install it in its own Python 3.10 environment.

On Windows (Command Prompt):
```bat
winget install Python.Python.3.10
py -3.10 -m venv C:\Users\<you>\signalp_env
C:\Users\<you>\signalp_env\Scripts\python -m pip install "torch==1.13.1" "numpy<2"
C:\Users\<you>\signalp_env\Scripts\python -m pip install "<path>\signalp6_fast\signalp-6-package"
C:\Users\<you>\signalp_env\Scripts\python -c "import signalp, os; print(os.path.dirname(signalp.__file__))"
xcopy /E /I "<path>\signalp6_fast\signalp-6-package\models" "<printed path>\model_weights"
```
Then give the script `C:\Users\<you>\signalp_env\Scripts\signalp6.exe`. You can enter it at the interactive prompt or pass it with `--signalp-bin`.

### LocalColabFold (HPC or Linux/WSL2)
`run_pipeline.sh` installs it automatically on the first run. To install it by hand (no sudo needed):
```bash
bash 00_install_localcolabfold.sh
```
It goes to `~/software/localcolabfold`. The AlphaFold2 weights (~3.5 GB) are downloaded on the head node by `run_pipeline.sh`, because compute nodes may have no internet.

---

## Usage

### structure_cascade.py
**Interactive:** run without arguments and answer the questions. Defaults are shown in `[brackets]`.
```bat
python structure_cascade.py
```

**With arguments:**
```bat
python structure_cascade.py proteins.fasta -o results --email you@uni.edu ^
    --signalp-bin C:\Users\<you>\signalp_env\Scripts\signalp6.exe --signalp-mode fast
```
NCBI requires an email address for Entrez lookups. It is not stored in the report.

Re-running into the same output folder is fast, because origin lookups, UniParc results, SignalP results and database searches are cached.

**Speed:** most of the run time is spent waiting for web services. `--workers N` (default 4, also asked interactively) processes N proteins at the same time: origin lookups, PDB searches and file checks, AlphaFold DB lookups and PDBe SIFTS mappings. Results are identical to a run with `--workers 1`; only the order of the progress lines changes. 4–8 workers is reasonable; more mainly increases the load on the servers.
- NCBI allows only 3 requests per second in total, shared by all workers. With a free NCBI API key (`--ncbi-api-key`, created in your NCBI account settings) it allows 10.
- SignalP runs once per organism group on all sequences. `--signalp-threads N` sets the CPU threads it may use.

**Stopping:** press **Ctrl+C** at any point. The script stops immediately. Cache files are written safely, so running again with the same output folder continues from where it stopped.

#### Main options
| Option | Default | Meaning |
|---|---|---|
| `--email` | – | required for origin lookups |
| `--signalp-bin` / `--signalp-mode` | `signalp6` / `fast` | SignalP executable and mode |
| `--no-signalp` | off | skip origin + SignalP and search with full sequences |
| `--no-uniparc` | off | skip UniParc exact-sequence lookups |
| `-w` / `--workers` | 4 | proteins processed at the same time |
| `--ncbi-api-key` | – | NCBI API key: 10 instead of 3 NCBI requests per second |
| `--signalp-threads` | SignalP default | CPU threads for SignalP |
| `--max-resolution` | 2.5 | max PDB resolution (Å) |
| `--max-pdb-checks` / `--max-pdb-downloads` | 10 / 1 | PDB files checked / complete entries kept per protein |
| `--min-plddt` | 75 | min mean pLDDT of the mature part (AlphaFold DB) |
| `--colabfold-dir` / `--run-colabfold` | – | read ColabFold results / run ColabFold now |
| `--colabfold-low-confidence` | 70 | flag ColabFold models below this pLDDT |

`python structure_cascade.py --help` lists all options.

### ColabFold on the HPC (step 4c)
1. Copy `results/colabfold_input.fasta` and the scripts to the cluster, then on the **head node**:
   ```bash
   tmux new -s colabfold
   bash run_pipeline.sh -i colabfold_input.fasta -t     # timing test: first protein only
   bash run_pipeline.sh -i colabfold_input.fasta        # all proteins
   ```
   Results go to `~/af_runs/colabfold_input/`. The jobs keep running after you close tmux. Run the same command again to retry failed proteins; finished MSAs and predictions are skipped.

   | Option | Default | Meaning |
   |---|---|---|
   | `-n` | FASTA file name | run name (folder in `~/af_runs/`) |
   | `-m` / `-r` | 5 / 3 | models per protein / recycles |
   | `-x` | off | skip AMBER relaxation (then `predicted_relaxed_structures/` is not made) |
   | `-p` / `-c` | 8 / 16 | proteins at the same time / CPU cores per protein |
   | `-g` | `auto` | GPU use: `auto` requests 1 GPU per protein when the partition has GPUs, `yes` always requests one, `no` runs on CPU only |
   | `-P` | `debug` | SLURM partition (GPU nodes are often in their own partition, e.g. `-P gpu`) |
   | `-t` | off | test mode: first protein only |

   **GPU first, CPU fallback.** AlphaFold is many times faster on a GPU. With the default `-g auto`, `run_pipeline.sh` checks the partition with `sinfo` and adds `--gres=gpu:1` to every prediction job if GPUs are listed. Each task then checks that JAX can really use the GPU; if not (no GPU, or a CUDA/driver mismatch), it prints a warning and runs on CPU. The device each task used is the first line of its log (`colabfold_raw/logs/predict_*.out`). AMBER relaxation stays on CPU by default, because GPU relaxation can fail with `Minimization failed after 100 attempts`; start with `GPU_RELAX=1 bash run_pipeline.sh ...` to run it on the GPU as well.

   Memory (`--mem=32G` in `02_predict_array.slurm`) is set at the top of the script; change it for your cluster if needed.

2. Copy the run folder back to your PC and read it into the report:
   ```bash
   scp -r <user>@<hpc>:~/af_runs/colabfold_input results/colabfold
   python structure_cascade.py proteins.fasta -o results --email you@uni.edu --colabfold-dir results/colabfold
   ```
   The cascade only needs `predicted_relaxed_structures/` and the `*_scores_rank_001_*.json` files in `colabfold_raw/`, if you want to copy less.

### ColabFold on your own machine (Ubuntu / WSL2)
```bash
bash run_local_colabfold.sh -i results/colabfold_input.fasta -o results/colabfold
```
The top-ranked model is AMBER-relaxed by default, as on the HPC. `-x` skips relaxation; then `predicted_relaxed_structures/` is not made and the top-ranked unrelaxed models stay in `colabfold_raw/`. `-t` uses PDB templates. `bash run_local_colabfold.sh -h` lists all options.

---

## Output files

### structure_cascade.py (in the `-o` output folder)

#### Main results
| File | What it contains | Why it is useful |
|---|---|---|
| `final_report.xlsx` | The full report, one sheet per topic (see below). | The one file to open after a run: every protein, where its structure came from, and why other sources were rejected. |
| `structures/` | Every accepted structure, named `<protein>__<source>_<id>`: `__RCSB_<PDB ID>.cif` (experimental, mmCIF), `__AFDB_<model ID>.pdb` (AlphaFold DB), `__ColabFold_rank001.pdb` (own prediction). | All final structures in one folder, ready for docking, MD or motif scanning, with the source visible in the file name. For AlphaFold DB and ColabFold models the B-factor column holds pLDDT. |
| `structures.tar.gz` | The `structures/` folder as one archive. | Easy to move to the HPC, share with the group, or attach to a report. |
| `signalp_results.xlsx` | Sheet `signalp`: one row per protein with the SignalP setting (eukarya / other / not run), the likelihood of each class (Other, Sec/SPI, Sec/SPII, Tat/SPI, Tat/SPII, Sec/SPIII; eukarya mode reports only Other and Sec/SPI, the rest are marked `not predicted in this mode`), the prediction, cleavage site (`between pos. 24 and 25`) and its probability, the removed signal peptide sequence, the action taken (removed / kept / no signal peptide / not run), full and mature length, and the mature sequence. Sheet `notes` explains every column. | The same information as the SignalP web server, for all proteins in one table, plus what the cascade did with it. Use it to check uncertain predictions (similar likelihoods, low cleavage-site probability) and to report the signal peptide analysis. Written right after SignalP, before the structure search. |
| `<input>_signal_sequence_cleaved.fasta` | All proteins with their original IDs, as mature sequences (signal peptide removed where one was predicted). Each header is tagged `[signal_peptide=1-35_removed (Sec/SPI)]`, `[no_signal_peptide_removed]` or `[signalp_not_run_origin_unknown]`. | The exact sequences the structures belong to. Use it for any later sequence analysis of the mature proteins, and to check residue numbering against the structures. |
| `colabfold_input.fasta` | Mature sequences of the proteins that found no PDB or AlphaFold DB structure (file-safe names). Removed when nothing is left to predict. | Input for `run_pipeline.sh` or `run_local_colabfold.sh`; it shows at a glance how many proteins still need prediction. |

#### `final_report.xlsx` sheets
| Sheet | What it contains | Why it is useful |
|---|---|---|
| `structure_summary` | One row per protein: origin, removed signal peptide, full and mature length, source (RCSB-PDB / AlphaFold-DB / ColabFold), structure ID, chain, identity, coverage, resolution or pLDDT, pTM, and for PDB structures the extra residues of the construct, the known tags found (`known_tags`), whether all extra residues are explained (`extra_residues_explained`) and the species check; status and notes. | The main table. Filter by `status` to find proteins that are done, `Pending ColabFold`, `Accepted (low confidence)` or `Lookup failed - re-run`. The notes say why PDB or AlphaFold DB hits were rejected. |
| `origin` | Origin (eukarya / other / unknown), the source that decided it, the organism, the IDs found in the header, and every lookup tried. | SignalP's organism setting comes from here; a wrong origin can give a wrong signal peptide. The organism is also used for the PDB species check. |
| `signal_peptides` | The same table as the `signalp` sheet of `signalp_results.xlsx`. | Keeps the signal peptide results next to the structure results. Check proteins with a low cleavage-site probability: the mature sequence, and therefore the structure, depends on the predicted cleavage site. |
| `not_suitable_for_signalp` | Proteins whose origin could not be found, with the lookups tried. | These proteins were searched with their full sequence, so their structure may still include a signal peptide. Adding the organism to the header (see the tip above) fixes this on the next run. |
| `uniparc` | For the mature and full sequence of each protein: the UniParc ID and the UniProtKB, PDB, RefSeq and EMBL records with exactly that sequence, plus their organisms. | Shows whether the identical protein is already known in other databases, and supports the origin and the structure candidates. |
| `validation_log` | Every input record: kept, duplicate (and of which record) or rejected (and why), and the file-safe name used. | Explains why a protein from your FASTA is missing from the results. |
| `rcsb_hits_all` | Every PDB hit with alignment, resolution, unmodelled residues, extra N- and C-terminal residues, what they are (`extra_residues`, `known_tags`, `extra_residues_explained`), species check and decision. | Audit trail for step 4a: shows the closest experimental structure even when it was rejected, e.g. a 2.8 Å entry or one with a missing loop. |
| `afdb_hits_all` | Every AlphaFold DB model checked, where the mature sequence sits in it, pLDDT of the mature part and of the whole model, and decision. | Audit trail for step 4b: shows models rejected for low pLDDT or a sequence difference. |
| `run_parameters` | All settings of the run and the run date (email and API key are left out). | Reproducibility: report these thresholds in the methods section. |

#### Supporting files
| File / folder | What it contains | Why it is useful |
|---|---|---|
| `clean_proteins.fasta` | Validated, deduplicated **full-length** sequences (before signal peptide removal), with file-safe names. | The cleaned input; useful if you want to compare full-length and mature results. |
| `id_mapping.tsv` | Original FASTA ID ↔ name used in file names. | Characters like `\|` or `/` are replaced by `_` in file names; this table links every file back to the original ID. |
| `validation_report.tsv` | The `validation_log` sheet as a tab-separated file. | Readable without Excel, e.g. on the HPC. |
| `signalp/eukarya/`, `signalp/other/` | For each organism setting: SignalP input (`input.fasta`), raw output (`output/`), `signalp.log` and `run_settings.json`. | The raw SignalP predictions, for checking or citing them. `run_settings.json` lets a re-run reuse the results if the input did not change. |
| `cache/` | Saved answers of the web services: origin lookups, UniParc, RCSB searches, AlphaFold DB lookups, PDBe SIFTS and UniProt ID mappings (JSON). | Makes re-runs fast and lets an interrupted run continue. Delete it to force fresh lookups, e.g. after a database update. |
| `tmp_downloads/` | Every mmCIF and AlphaFold DB file downloaded during the checks, including rejected ones. | Lets you look at a rejected candidate. Safe to delete after the run. |
| `colabfold/` | Only with `--run-colabfold`: the raw ColabFold output. | Same content as `colabfold_raw/` below. |
| `run.log` | Full log of the run. | First place to look when something looks wrong; it also shows what each web service returned. |

### ColabFold run folder (`run_pipeline.sh`: `~/af_runs/<run name>/`; `run_local_colabfold.sh`: the `-o` folder)

| File / folder | What it contains | Why it is useful |
|---|---|---|
| `predicted_relaxed_structures/` | **Only** the AMBER-relaxed top-ranked model of each protein, e.g. `WP_034161278_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb`. The name gives the AlphaFold2 model (1–5) and seed that ranked best. | The final predicted structures. Relaxation removes steric clashes and fixes bond geometry, which matters for docking and MD. pLDDT is in the B-factor column. |
| `summary.tsv`, `summary.xlsx` | One row per protein, sorted by mean pLDDT: original header, length, mean pLDDT, pTM, max PAE, confidence band, path of the best model. | Quick quality overview. Mean pLDDT ≥ 90 very high, 70–90 confident, 50–70 low, < 50 very low; pTM > 0.5 suggests a correct overall fold. |
| `pipeline.log` (HPC) / `run.log` (local) | Everything the script printed. | Shows what was submitted or run, with job IDs and settings. |
| `colabfold_raw/` | Everything else (below). | Kept so that nothing is lost; the summary and the cascade read the scores from here. |

Inside `colabfold_raw/` (exact file names can differ slightly between ColabFold versions):
| File | Why it is useful |
|---|---|
| `<id>_scores_rank_00N_*.json` | Per-residue pLDDT, PAE matrix and pTM of each model. Needed by `summarize_colabfold.py` and by `structure_cascade.py --colabfold-dir`. |
| `<id>_unrelaxed_rank_00N_*.pdb` | All 5 models before relaxation. If the 5 models agree, the prediction is more trustworthy. |
| `<id>_pae.png`, `<id>_plddt.png`, `<id>_coverage.png` | Plots of the predicted aligned error, pLDDT per residue, and MSA coverage. A shallow MSA (low coverage) often explains low pLDDT. |
| `<id>_predicted_aligned_error_v1.json`, `config.json`, `log.txt`, `cite.bibtex` | Raw PAE, ColabFold settings, ColabFold log, and the references to cite. |
| `<id>.done.txt` | Marks a finished protein, so re-runs skip it. |
| `msas/*.a3m` (HPC) | The MSAs from the ColabFold server, fetched once on the head node and reused on re-runs. |
| `logs/predict_<job>_<task>.out/.err`, `logs/summary_<job>.out` (HPC) | SLURM output per protein. Check the `.err` file of any protein that has no model. |
| `cleaned.fasta`, `cleaned_id_map.tsv` | FASTA after `01_prepare_fasta.py`, and the table linking cleaned IDs to the original headers. |
| `a3m_list.txt`, `msa_missing.fasta` (HPC) | Which MSA each array task predicts; which sequences still needed an MSA in the last run. |

---

## Notes and limitations
- **Thresholds are choices, not standards:** 2.5 Å, pLDDT 75 and 70, and the list of recognised tags were chosen for this project. Report them as such.
- **Signal peptides are predictions.** Proteins are cut at SignalP's predicted site, and a wrong prediction changes the mature sequence that is searched. Check `signalp_results.xlsx`, especially low cleavage-site probabilities.
- **AlphaFold DB covers UniProt sequences only.** MGnify metagenome proteins usually have no AlphaFold DB model and go to ColabFold.
- **ColabFold length filter:** `01_prepare_fasta.py` skips sequences shorter than 30 or longer than 1500 aa (`--min-len`, `--max-len`). Such proteins stay `Pending ColabFold` in the report.
- **MSAs use the public ColabFold server:** the sequences are sent to api.colabfold.com, which is rate-limited.
- **Not yet tested against the live services:** the web-service fields used for the coordinate check, the PDB source organism, the AlphaFold DB MD5 lookup and the SignalP output format were built from documentation and examples. If something looks wrong, `run.log` and the raw files in `signalp/` and `cache/` show what was received.

---

## License
MIT, see [LICENSE](LICENSE). SignalP 6.0 is not included and has its own academic license from DTU Health Tech. LocalColabFold and ColabFold are installed separately and keep their own licenses.
