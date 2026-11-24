#!/usr/bin/env python3
"""
structure_cascade.py  (ProteinStructureMiner)

Find or predict a 3D structure for the MATURE form (signal peptide removed) of
every protein in a FASTA file. See README.md for the full methodology.

Workflow
  1. Validate     only the 20 canonical amino acids, exact duplicates removed,
                  original FASTA IDs kept
  2. Origin       eukaryote ("eukarya") or bacteria/archaea ("other") for each
                  protein, from its FASTA header: UniProt accession, NCBI
                  accession, taxon ID (OX=), species name ([...] or OS=) or PDB
                  ID, resolved with UniProt, NCBI Taxonomy, RCSB/PDBe SIFTS,
                  or from UniParc records with exactly the same sequence.
                  Proteins whose origin stays unknown are reported as NOT
                  SUITABLE FOR SIGNALP ANALYSIS and keep their full sequence.
  3. SignalP 6.0  run with the organism setting from step 2. ONLY secretory
                  signal peptides (Sec/SPI and Tat/SPI) are removed; lipoprotein
                  (Sec/SPII, Tat/SPII) and pilin-like (Sec/SPIII) signal
                  peptides are reported but kept in the sequence.
                  -> <input name>_signal_sequence_cleaved.fasta
  4. Structures   searched with the cleaved (mature) sequences:
     Tier 1  RCSB PDB      100 % identity over the whole mature sequence (no
                           substitutions, no gaps), every residue with
                           coordinates, resolution <= --max-resolution (2.5 A)
     Tier 2  AlphaFold DB  the mature sequence must occur 100 % identical in the
                           model; models with extra residues (e.g. the signal
                           peptide) are accepted and labelled; mean pLDDT of the
                           mature part >= --min-plddt (75)
     Tier 3  ColabFold     prediction of the mature sequence for the rest

Interactive use: run it without arguments and answer the questions
(defaults in [brackets]).

    python structure_cascade.py

With arguments (e.g. ColabFold on an HPC cluster):

    python structure_cascade.py proteins.fasta -o results --email you@uni.edu
    bash run_pipeline.sh -i results/colabfold_input.fasta        # on the HPC head node
    # copy ~/af_runs/colabfold_input/ back to results/colabfold, then:
    python structure_cascade.py proteins.fasta -o results --email you@uni.edu \\
        --colabfold-dir results/colabfold

Outputs in --outdir:
    clean_proteins.fasta                    validated, deduplicated sequences
    id_mapping.tsv                          original ID -> name used in files
    validation_report.tsv                   per-record validation outcome
    signalp_results.xlsx                    SignalP likelihoods, prediction, cleavage site
                                            and action taken, one row per protein
    <input>_signal_sequence_cleaved.fasta   mature sequences used for the search
    colabfold_input.fasta                   sequences that still need prediction
    structures/  structures.tar.gz          every accepted structure file
    final_report.xlsx                       structure_summary, origin,
                                            signal_peptides, validation_log,
                                            rcsb_hits_all, afdb_hits_all,
                                            run_parameters
    signalp/  cache/  run.log

Requirements: python >= 3.8, biopython, pandas, openpyxl, requests; SignalP 6.0
(licensed separately by DTU Health Tech) for step 3.
"""

import argparse
import hashlib
import json
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import threading
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import pandas as pd
import requests
from Bio import Entrez, SeqIO
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from Bio.SeqUtils.CheckSum import crc64
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

CANONICAL_AA = set("ACDEFGHIKLMNPQRSTVWY")

RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_GRAPHQL_URL = "https://data.rcsb.org/graphql"
RCSB_DOWNLOAD_URL = "https://files.rcsb.org/download/{entry_id}.cif"
AFDB_SEQUENCE_SUMMARY_URL = "https://alphafold.ebi.ac.uk/api/sequence/summary"
AFDB_PREDICTION_URL = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"
UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
UNIPROT_IDMAPPING_URL = "https://rest.uniprot.org/idmapping"
# PDBe SIFTS residue-level PDB -> UniProt mapping (method from github.com/johnnytam100/pdb2uniprot)
PDBE_SIFTS_URL = "https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb_id}"

log = logging.getLogger("structure_cascade")

# protein_id -> error message for API lookups that failed (network, server).
# These proteins are NOT sent to ColabFold, because a structure may exist.
LOOKUP_ERRORS = {}

# protein_id -> why its PDB hits were not used (shown in the report if it ends elsewhere)
PDB_REJECTION_NOTES = {}

# protein_id -> why its AlphaFold DB models were not used
AFDB_REJECTION_NOTES = {}

# protein_id -> origin result (filled during the run; used for the species check)
ORIGIN_INFO = {}

# protein_id -> IDs and species parsed from its FASTA header
HEADER_IDS = {}


# --------------------------------------------------------------------------- #
# Generic helpers
# --------------------------------------------------------------------------- #
@dataclass
class Protein:
    name: str
    original_id: str
    description: str
    sequence: str            # sequence used for the structure search (mature after step 3)
    full_sequence: str = ""  # sequence as given in the input FASTA
    sp_end: int = 0          # last residue of the removed signal peptide (0 = nothing removed)

    def __post_init__(self):
        if not self.full_sequence:
            self.full_sequence = self.sequence

    @property
    def length(self) -> int:
        return len(self.sequence)


# Proteins processed at the same time (set with --workers)
WORKERS = 1


class Progress:
    """Thread-safe 1, 2, 3 ... counter for progress messages."""

    def __init__(self):
        self.n, self.lock = 0, threading.Lock()

    def next(self) -> int:
        with self.lock:
            self.n += 1
            return self.n


def parallel_map(func, items) -> list:
    """func(item) for every item, WORKERS at a time; results keep the input order."""
    items = list(items)
    if WORKERS <= 1 or len(items) <= 1:
        return [func(item) for item in items]
    with ThreadPoolExecutor(max_workers=min(WORKERS, len(items))) as pool:
        return list(pool.map(func, items))


class ThreadLocalSession:
    """Behaves like a requests.Session, but each worker thread gets its own session."""

    def __init__(self):
        self._local = threading.local()

    def _session(self) -> requests.Session:
        session = getattr(self._local, "session", None)
        if session is None:
            session = self._local.session = _new_session()
        return session

    def get(self, *args, **kwargs):
        return self._session().get(*args, **kwargs)

    def post(self, *args, **kwargs):
        return self._session().post(*args, **kwargs)


def make_session() -> ThreadLocalSession:
    """HTTP access with automatic retries, safe to share between worker threads."""
    return ThreadLocalSession()


def _new_session() -> requests.Session:
    """HTTP session with automatic retries for transient server errors."""
    session = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=1.5,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET", "POST"]),
    )
    session.mount("https://", HTTPAdapter(max_retries=retry))
    session.headers["User-Agent"] = "ProteinStructureMiner/1.0 (academic research)"
    return session


def sequence_md5(sequence: str) -> str:
    return hashlib.md5(sequence.encode("ascii")).hexdigest()


def write_atomic(path: Path, data):
    """
    Write text or bytes via a temporary file, so stopping the script (Ctrl+C) never
    leaves a half-written file, and two workers writing the same file cannot mix it.
    """
    tmp = path.with_name(f"{path.name}.{threading.get_ident()}.tmp")
    if isinstance(data, bytes):
        tmp.write_bytes(data)
    else:
        tmp.write_text(data)
    try:
        tmp.replace(path)
    except PermissionError:  # Windows: another worker is reading the same, identical file
        tmp.unlink(missing_ok=True)
        if not path.exists():
            raise


def cached_json(path: Path, compute):
    """Return cached JSON from `path`, or compute it, store it and return it."""
    if path.exists():
        try:
            return json.loads(path.read_text())
        except ValueError:
            log.warning("Ignoring unreadable cache file %s", path.name)
    value = compute()
    write_atomic(path, json.dumps(value))
    return value


def download(session: requests.Session, url: str, dest: Path) -> Path:
    """Download `url` to `dest` unless the file already exists."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    response = session.get(url, timeout=300)
    response.raise_for_status()
    write_atomic(dest, response.content)
    return dest


def structure_sequence_and_plddt(path: Path):
    """
    Return (sequence, mean CA B-factor, number of chains) for the first model.
    For AlphaFold DB and ColabFold models the B-factor column holds pLDDT.
    Hetero residues and waters are skipped.
    """
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    model = next(parser.get_structure(path.stem, str(path)).get_models())
    sequence, bfactors, n_chains = [], [], 0
    for chain in model:
        n_chains += 1
        for residue in chain:
            if residue.id[0] != " ":
                continue
            sequence.append(seq1(residue.get_resname()))
            if "CA" in residue:
                bfactors.append(residue["CA"].get_bfactor())
    mean_b = round(sum(bfactors) / len(bfactors), 2) if bfactors else None
    return "".join(sequence), mean_b, n_chains



# --------------------------------------------------------------------------- #
# Step 1: validation, deduplication (original IDs are kept)
# --------------------------------------------------------------------------- #
def file_safe_name(identifier: str, used: set) -> str:
    """
    The original FASTA ID, made safe for file names: characters other than
    letters, digits, '.', '_' and '-' become '_'. A suffix (_2, _3, ...) is added
    only when two different sequences share the same ID.
    """
    base = re.sub(r"[^A-Za-z0-9._-]+", "_", identifier).strip("_") or "protein"
    name, i = base, 2
    while name in used:
        name, i = f"{base}_{i}", i + 1
    used.add(name)
    return name


def validate_and_deduplicate(fasta_path: Path, strip_stop: bool):
    """
    Keep only sequences made of the 20 canonical amino acids and drop exact
    duplicates (first occurrence wins). Sequences keep their original FASTA IDs.
    """
    log_rows, kept, first_seen = [], [], {}

    for index, record in enumerate(SeqIO.parse(str(fasta_path), "fasta"), start=1):
        sequence = re.sub(r"\s+", "", str(record.seq)).upper()
        notes = []
        if strip_stop and sequence.endswith("*"):
            sequence = sequence[:-1]
            notes.append("terminal '*' removed")

        row = {
            "record_index": index,
            "original_id": record.id,
            "description": record.description,
            "length": len(sequence),
            "status": "",
            "reason": "",
            "name": "",
            "duplicate_of": "",
        }
        invalid = sorted(set(sequence) - CANONICAL_AA)
        if not sequence:
            row.update(status="rejected", reason="empty sequence")
        elif invalid:
            row.update(status="rejected", reason="non-canonical characters: " + "".join(invalid))
        elif sequence in first_seen:
            row.update(status="duplicate", reason="identical sequence to an earlier record")
            row["_first"] = first_seen[sequence]
        else:
            row["status"] = "kept"
            first_seen[sequence] = row
            kept.append((row, record, sequence))
        if notes:
            row["reason"] = "; ".join(filter(None, [row["reason"]] + notes))
        log_rows.append(row)

    proteins, used = [], set()
    for row, record, sequence in kept:
        row["name"] = file_safe_name(record.id, used)
        if row["name"] != record.id:
            row["reason"] = "; ".join(filter(None, [row["reason"], f"used as '{row['name']}'"]))
        proteins.append(Protein(row["name"], record.id, record.description, sequence))

    for row in log_rows:
        first = row.pop("_first", None)
        if first is not None:
            row["duplicate_of"] = first["name"]

    return proteins, pd.DataFrame(log_rows)



# --------------------------------------------------------------------------- #
# UniParc: every database record that holds exactly this sequence
# --------------------------------------------------------------------------- #
UNIPARC_SEARCH_URL = "https://rest.uniprot.org/uniparc/search"
UNIPARC_ENTRY_URL = "https://rest.uniprot.org/uniparc/{upi}"
PROTEINS_API_UNIPARC_URL = "https://www.ebi.ac.uk/proteins/api/uniparc/sequence"

# Set to False with --no-uniparc
UNIPARC_ENABLED = True


def _uniparc_xref(database, identifier, active, organism="", taxid=None):
    return {"database": database or "", "id": identifier or "", "active": bool(active),
            "organism": organism or "", "taxid": str(taxid) if taxid else None}


def _uniparc_rest(session, sequence):
    """rest.uniprot.org: find the UPI by checksum, check the sequence, read the cross-references."""
    upi = None
    for checksum in (crc64(sequence).replace("CRC-", ""), sequence_md5(sequence).upper()):
        response = session.get(UNIPARC_SEARCH_URL, timeout=60, params={
            "query": f"checksum:{checksum}", "fields": "upi", "format": "json", "size": 5})
        if response.status_code == 400:
            continue
        response.raise_for_status()
        for result in response.json().get("results") or []:
            candidate = result.get("uniParcId")
            if not candidate:
                continue
            entry = session.get(UNIPARC_ENTRY_URL.format(upi=candidate), params={"format": "json"}, timeout=60)
            entry.raise_for_status()
            entry = entry.json()
            if (entry.get("sequence") or {}).get("value", sequence) == sequence:
                upi = candidate
                break
        if upi:
            break
    if not upi:
        return {"upi": None, "xrefs": [], "via": "rest.uniprot.org"}

    raw = entry.get("uniParcCrossReferences")
    if raw is None:  # newer releases list cross-references on a separate, paginated endpoint
        raw, url, params = [], UNIPARC_ENTRY_URL.format(upi=upi) + "/databases", {"format": "json", "size": 500}
        while url:
            response = session.get(url, params=params, timeout=120)
            response.raise_for_status()
            raw += response.json().get("results") or []
            url, params = response.links.get("next", {}).get("url"), None
    xrefs = [_uniparc_xref(x.get("database"), x.get("id"), x.get("active"),
                           (x.get("organism") or {}).get("scientificName"),
                           (x.get("organism") or {}).get("taxonId")) for x in raw]
    return {"upi": upi, "xrefs": xrefs, "via": "rest.uniprot.org"}


def _uniparc_proteins_api(session, sequence):
    """EBI Proteins API: exact-sequence lookup by posting the sequence itself."""
    response = session.post(PROTEINS_API_UNIPARC_URL, data=sequence, timeout=120,
                            headers={"Content-Type": "text/plain", "Accept": "application/json"})
    if response.status_code == 404:
        return {"upi": None, "xrefs": [], "via": "Proteins API"}
    response.raise_for_status()
    data = response.json() if response.text.strip() else {}
    if isinstance(data, list):
        data = data[0] if data else {}
    if not data.get("accession"):
        return {"upi": None, "xrefs": [], "via": "Proteins API"}
    xrefs = []
    for ref in data.get("dbReference") or []:
        props = {p.get("type"): p.get("value") for p in ref.get("property") or []}
        xrefs.append(_uniparc_xref(ref.get("type"), ref.get("id"), ref.get("active") in ("Y", True, "true"),
                                   props.get("organism") or props.get("NCBI_organism"),
                                   props.get("NCBI_taxonomy_id")))
    return {"upi": data["accession"], "xrefs": xrefs, "via": "Proteins API"}


def uniparc_lookup(session, sequence: str, cache_dir: Path) -> dict:
    """
    {'upi', 'xrefs': [{'database', 'id', 'active', 'organism', 'taxid'}], 'via'} for an exact
    sequence; upi is None when UniParc has no identical sequence. Cached per sequence.
    Raises RuntimeError when both services fail.
    """
    def fetch():
        errors = []
        for service in (_uniparc_rest, _uniparc_proteins_api):
            try:
                return service(session, sequence)
            except (requests.RequestException, ValueError, KeyError, TypeError) as err:
                errors.append(f"{service.__name__.split('_', 2)[-1]}: {err}")
        raise RuntimeError("UniParc lookup failed (" + "; ".join(errors) + ")")
    return cached_json(cache_dir / f"uniparc_{sequence_md5(sequence)}.json", fetch)


def uniparc_for_protein(session, protein, cache_dir: Path) -> list:
    """UniParc results for the mature and (if different) the full sequence: [(label, entry), ...]."""
    if not UNIPARC_ENABLED:
        return []
    out = []
    for label, seq in (("mature", protein.sequence), ("full", protein.full_sequence)):
        if label == "full" and seq == protein.sequence:
            continue
        try:
            out.append((label, uniparc_lookup(session, seq, cache_dir)))
        except RuntimeError as err:
            log.warning("%s (%s sequence): %s", protein.name, label, err)
    return out


def uniparc_ids(entries, kind: str) -> list:
    """Active cross-reference IDs of one kind ('uniprot', 'pdb', 'refseq', 'embl'), most reliable first."""
    wanted = []
    for _, entry in entries:
        for x in sorted(entry.get("xrefs") or [], key=lambda x: (not x["active"], "TrEMBL" in x["database"])):
            db = x["database"].upper()
            match = {"uniprot": db.startswith("UNIPROTKB"), "pdb": db == "PDB",
                     "refseq": db == "REFSEQ", "embl": db.startswith("EMBL")}[kind]
            if match and x["active"]:
                value = x["id"].split("-")[0] if kind == "uniprot" else x["id"]
                value = value.split("_")[0].upper() if kind == "pdb" else value
                if value and value not in wanted:
                    wanted.append(value)
    return wanted


# --------------------------------------------------------------------------- #
# Step 2: origin (eukarya / other)
# --------------------------------------------------------------------------- #
TOKEN_SPLIT_RE = re.compile(r"[\s|,;=:()\[\]{}\"'/]+")
UNIPROT_TOKEN_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")
REFSEQ_TOKEN_RE = re.compile(r"^(?:NP|XP|WP|YP|AP)_\d+(?:\.\d+)?$")
GENBANK_PROTEIN_TOKEN_RE = re.compile(r"^[A-Z]{3}(?:\d{5}|\d{7})(?:\.\d+)?$")
# GenBank / ENA / DDBJ nucleotide accessions, e.g. AF144089.1, FR727681.1, X12345
GENBANK_NUCLEOTIDE_TOKEN_RE = re.compile(r"^(?:[A-Z]\d{5}|[A-Z]{2}\d{6}|[A-Z]{2}\d{8})(?:\.\d+)?$")
PDB_TOKEN_RE = re.compile(r"^(?:pdb_0000)?([1-9][A-Za-z0-9]{3})(?:[_.\-][A-Za-z0-9]{1,4})?$", re.I)
MGNIFY_RE = re.compile(r"MGYP\d{6,}")


def parse_header(header: str) -> dict:
    """UniProt / NCBI / PDB / MGnify IDs, taxon ID and species name in a FASTA header."""
    ids = {"uniprot": [], "refseq": [], "genbank": [], "genbank_nt": [], "pdb": [], "mgnify": [],
           "taxid": None, "species": None}

    def add(kind, value):
        if value not in ids[kind]:
            ids[kind].append(value)

    m = re.match(r"^(?:sp|tr)\|([^|]+)\|", header)
    if m:
        add("uniprot", m.group(1).split("-")[0])
    for m in re.finditer(r"AF-([A-Z0-9]+)-F\d+", header):
        add("uniprot", m.group(1))
    for m in MGNIFY_RE.finditer(header):
        add("mgnify", m.group(0))
    m = re.search(r"\bOX=(\d+)", header)
    if m:
        ids["taxid"] = m.group(1)
    m = re.search(r"\bOS=(.+?)(?=\s+(?:OX|GN|PE|SV)=|$)", header)
    brackets = re.findall(r"\[([^\[\]]+)\]", header)
    if m:
        ids["species"] = m.group(1).strip()
    elif brackets and not brackets[-1].strip().isdigit():
        ids["species"] = brackets[-1].strip()

    for token in TOKEN_SPLIT_RE.split(header):
        if not token or token.startswith(("AF-", "MGYP")):
            continue
        base = re.sub(r"-\d+$", "", token)
        if UNIPROT_TOKEN_RE.match(base):
            add("uniprot", base)
        elif REFSEQ_TOKEN_RE.match(token):
            add("refseq", token)
        elif GENBANK_PROTEIN_TOKEN_RE.match(token):
            add("genbank", token)
        elif GENBANK_NUCLEOTIDE_TOKEN_RE.match(token):
            add("genbank_nt", token)
        else:
            m = PDB_TOKEN_RE.match(token)
            # require a letter so that years or numbers are not taken as PDB IDs
            if m and re.search(r"[A-Za-z]", m.group(1)):
                add("pdb", m.group(1).upper())
    return ids


def classify_lineage(names) -> str:
    """'eukarya', 'other' (Bacteria/Archaea) or '' (viruses, metagenomes, unknown)."""
    names = {n.strip() for n in names if n}
    if "Eukaryota" in names:
        return "eukarya"
    if names & {"Bacteria", "Archaea"}:
        return "other"
    return ""


# NCBI E-utilities: at most 3 requests per second (10 with an API key), shared by all workers
ENTREZ_LOCK = threading.Lock()
ENTREZ_STATE = {"last": 0.0, "interval": 0.34}


class OriginResolver:
    """Looks up the origin of proteins; every lookup is cached in cache/origin_cache.json."""

    def __init__(self, session, email, cache_dir: Path):
        self.session = session
        self.cache_dir = cache_dir
        self.cache_file = cache_dir / "origin_cache.json"
        self.cache = {k: {} for k in ("uniprot", "ncbi_protein", "ncbi_nucleotide", "species", "taxid", "pdb")}
        if self.cache_file.exists():
            try:
                self.cache.update(json.loads(self.cache_file.read_text()))
            except ValueError:
                log.warning("Ignoring unreadable cache file %s", self.cache_file.name)
        Entrez.email = email
        Entrez.tool = "structure_cascade"
        self.lock = threading.Lock()

    def _save(self):
        write_atomic(self.cache_file, json.dumps(self.cache))

    def _cached(self, kind, key, compute):
        with self.lock:
            if key in self.cache[kind]:
                return self.cache[kind][key]
        value = compute()
        with self.lock:
            self.cache[kind][key] = value
            self._save()
        return value

    @staticmethod
    def _entrez(func, **kwargs):
        last = None
        for attempt in range(3):
            with ENTREZ_LOCK:
                wait = ENTREZ_STATE["last"] + ENTREZ_STATE["interval"] - time.time()
                if wait > 0:
                    time.sleep(wait)
                ENTREZ_STATE["last"] = time.time()
            try:
                handle = func(**kwargs)
                try:
                    return Entrez.read(handle)
                finally:
                    handle.close()
            except Exception as err:  # network and parsing errors from Entrez
                last = err
                time.sleep(2 * (attempt + 1))
        raise RuntimeError(f"NCBI {func.__name__} failed: {last}")

    # ---- individual sources (each returns {"origin", "organism"} or None) ----
    def by_taxid(self, taxid):
        def compute():
            record = self._entrez(Entrez.efetch, db="taxonomy", id=str(taxid), retmode="xml")
            if not record:
                return None
            lineage = record[0].get("Lineage", "").split("; ") + [record[0].get("ScientificName", "")]
            return {"origin": classify_lineage(lineage), "organism": record[0].get("ScientificName", "")}
        return self._cached("taxid", str(taxid), compute)

    def by_species(self, species):
        def compute():
            for term in dict.fromkeys([species, species.split()[0]]):
                ids = self._entrez(Entrez.esearch, db="taxonomy", term=term).get("IdList", [])
                if ids:
                    return ids[0]
            return None
        taxid = self._cached("species", species, compute)
        return self.by_taxid(taxid) if taxid else None

    def by_uniprot(self, accession):
        def compute():
            response = self.session.get(UNIPROT_ENTRY_URL.format(accession=accession), timeout=60)
            if response.status_code in (400, 404):
                return None
            response.raise_for_status()
            organism = response.json().get("organism") or {}
            return {"origin": classify_lineage(organism.get("lineage") or []),
                    "organism": organism.get("scientificName", ""),
                    "taxid": organism.get("taxonId")}
        result = self._cached("uniprot", accession, compute)
        if result and not result["origin"] and result.get("taxid"):
            return self.by_taxid(result["taxid"])
        return result

    def by_ncbi_protein(self, accession):
        def compute():
            summary = self._entrez(Entrez.esummary, db="protein", id=accession)
            return str(summary[0]["TaxId"]) if summary and summary[0].get("TaxId") else None
        taxid = self._cached("ncbi_protein", accession, compute)
        return self.by_taxid(taxid) if taxid else None

    def by_ncbi_nucleotide(self, accession):
        def compute():
            summary = self._entrez(Entrez.esummary, db="nuccore", id=accession)
            return str(summary[0]["TaxId"]) if summary and summary[0].get("TaxId") else None
        taxid = self._cached("ncbi_nucleotide", accession, compute)
        return self.by_taxid(taxid) if taxid else None

    def by_pdb(self, pdb_id):
        """Source organism of a PDB entry; if that is not classifiable, the organism of its UniProt entry."""
        def compute():
            query = (
                "query($ids: [String!]!) { entries(entry_ids: $ids) { polymer_entities { "
                "entity_poly { rcsb_entity_polymer_type } "
                "rcsb_polymer_entity_container_identifiers { uniprot_ids } "
                "rcsb_entity_source_organism { ncbi_scientific_name ncbi_taxonomy_id "
                "taxonomy_lineage { name } } } } }"
            )
            response = self.session.post(
                RCSB_GRAPHQL_URL, json={"query": query, "variables": {"ids": [pdb_id]}}, timeout=120
            )
            response.raise_for_status()
            entries = (response.json().get("data") or {}).get("entries") or []
            origins, names, taxids, uniprot = set(), [], [], []
            for entry in filter(None, entries):
                for entity in entry.get("polymer_entities") or []:
                    kind = ((entity.get("entity_poly") or {}).get("rcsb_entity_polymer_type") or "").lower()
                    if kind and kind != "protein":
                        continue
                    ids = (entity.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids")
                    uniprot += [u for u in ids or [] if u not in uniprot]
                    for source in entity.get("rcsb_entity_source_organism") or []:
                        names.append(source.get("ncbi_scientific_name") or "")
                        taxids.append(source.get("ncbi_taxonomy_id"))
                        origins.add(classify_lineage(t.get("name") for t in source.get("taxonomy_lineage") or []))
            origins.discard("")
            return {"origin": origins.pop() if len(origins) == 1 else "",
                    "organism": "; ".join(dict.fromkeys(filter(None, names))),
                    "taxid": next((t for t in taxids if t), None), "uniprot_ids": uniprot}
        with self.lock:
            if pdb_id in self.cache["pdb"] and "uniprot_ids" not in (self.cache["pdb"][pdb_id] or {}):
                del self.cache["pdb"][pdb_id]  # entry cached by an older version, without UniProt links
        result = self._cached("pdb", pdb_id, compute)
        if not result or result["origin"]:
            return result
        if result.get("taxid"):
            found = self.by_taxid(result["taxid"])
            if found and found["origin"]:
                return found
        accessions = list(result.get("uniprot_ids") or [])
        try:
            accessions += [a for a in sifts_uniprot(self.session, pdb_id, self.cache_dir) if a not in accessions]
        except (requests.RequestException, ValueError) as err:
            log.warning("PDBe SIFTS mapping for %s could not be read: %s", pdb_id, err)
        for accession in accessions:
            found = self.by_uniprot(accession)
            if found and found["origin"]:
                return {**found, "organism": f"{found.get('organism', '')} (via UniProt {accession})"}
        if accessions:
            return {**result, "organism": f"{result['organism']}; UniProt {', '.join(accessions)} "
                                          "also not classifiable"}
        return {**result, "organism": f"{result['organism'] or 'organism unknown'}; "
                                      "no UniProt entry linked (RCSB and PDBe SIFTS)"}

    def by_uniparc(self, protein):
        """Organisms of the database records that hold exactly this (full) sequence."""
        entries = [("full", uniparc_lookup(self.session, protein.full_sequence, self.cache_dir))]
        entry = entries[0][1]
        if not entry["upi"]:
            return {"origin": "", "organism": "", "detail": "no identical sequence in UniParc"}
        taxids, names = [], {}
        for x in sorted(entry["xrefs"], key=lambda x: not x["active"]):
            if x["taxid"] and x["taxid"] not in taxids:
                taxids.append(x["taxid"])
                names[x["taxid"]] = x["organism"]
        votes, organisms = Counter(), []
        for taxid in taxids[:10]:
            found = self.by_taxid(taxid)
            if found and found["origin"]:
                votes[found["origin"]] += 1
                organisms.append(found.get("organism") or names[taxid])
        found_in = ", ".join(f"{k} {', '.join(v[:3])}{' ...' if len(v) > 3 else ''}"
                             for k, v in (("UniProtKB", uniparc_ids(entries, "uniprot")),
                                          ("PDB", uniparc_ids(entries, "pdb")),
                                          ("RefSeq", uniparc_ids(entries, "refseq"))) if v)
        detail = f"{entry['upi']}" + (f" (found in {found_in})" if found_in else "")
        if len(votes) == 1:
            return {"origin": next(iter(votes)), "organism": "; ".join(dict.fromkeys(organisms[:3])),
                    "detail": detail}
        reason = "records from both eukarya and other" if votes else "no classifiable organism"
        return {"origin": "", "organism": "", "detail": f"{detail}: {reason}"}

    def resolve_header(self, protein):
        """Origin from the FASTA header only. 'origin' is '' when it could not be resolved."""
        ids = HEADER_IDS[protein.name]
        sources = (
            [("UniProt " + a, lambda a=a: self.by_uniprot(a)) for a in ids["uniprot"]]
            + [("NCBI " + a, lambda a=a: self.by_ncbi_protein(a)) for a in ids["refseq"] + ids["genbank"]]
            + [("NCBI nucleotide " + a, lambda a=a: self.by_ncbi_nucleotide(a)) for a in ids["genbank_nt"]]
            + ([("header taxon ID " + ids["taxid"], lambda: self.by_taxid(ids["taxid"]))] if ids["taxid"] else [])
            + ([("header species", lambda: self.by_species(ids["species"]))] if ids["species"] else [])
            + [("PDB " + p, lambda p=p: self.by_pdb(p)) for p in ids["pdb"]]
        )
        tried = []
        for label, lookup in sources:
            try:
                found = lookup()
            except (requests.RequestException, RuntimeError, ValueError) as err:
                tried.append(f"{label}: lookup failed ({err})")
                continue
            if found and found["origin"]:
                return {"origin": found["origin"], "origin_source": label,
                        "organism": found.get("organism", ""), "detail": "; ".join(tried)}
            tried.append(f"{label}: " + (f"{found['organism']} not classifiable" if found and found.get("organism")
                                         else "not found"))
        if ids["mgnify"]:
            tried.append(f"MGnify {ids['mgnify'][0]}: metagenome protein, no source organism")
        if UNIPARC_ENABLED:
            try:
                found = self.by_uniparc(protein)
                if found["origin"]:
                    return {"origin": found["origin"], "origin_source": f"UniParc {found['detail']}",
                            "organism": found["organism"], "detail": "; ".join(tried)}
                tried.append(f"UniParc: {found['detail']}")
            except RuntimeError as err:
                tried.append(f"UniParc: {err}")
        return {"origin": "", "origin_source": "", "organism": "", "detail": "; ".join(tried)}

# --------------------------------------------------------------------------- #
# Step 3: SignalP 6.0 and signal peptide cleavage
# --------------------------------------------------------------------------- #
SIGNALP_LABELS = {
    "SP": "Sec/SPI", "LIPO": "Sec/SPII", "TAT": "Tat/SPI",
    "TATLIPO": "Tat/SPII", "PILIN": "Sec/SPIII",
}
# Only these (secretory) signal peptide types are removed.
CLEAVED_TYPES = {"SP", "TAT"}


# Class names as SignalP 6.0 writes them in the prediction_results.txt header
SIGNALP_CLASSES = ("OTHER", "SP", "LIPO", "TAT", "TATLIPO", "PILIN")
# Standard column order, used only if the header line is missing
SIGNALP_DEFAULT_COLUMNS = ["ID", "PREDICTION", *SIGNALP_CLASSES, "CS POSITION"]


def parse_signalp_output(out_dir: Path) -> dict:
    """
    Read SignalP 6.0 results: {name: {"prediction", "sp_end", "cs_prob", "likelihoods"}}.
    'sp_end' is the last signal-peptide residue (cleavage between sp_end and sp_end+1).
    'likelihoods' is {class: probability} for the classes SignalP reported
    (eukarya mode reports only OTHER and SP).
    Uses prediction_results.txt; falls back to the GFF3 file for cleavage positions.
    """
    results = {}
    summary = out_dir / "prediction_results.txt"
    if summary.exists():
        columns = None
        for line in summary.read_text().splitlines():
            if not line.strip():
                continue
            if line.startswith("#"):
                # '# ID  Prediction  OTHER  SP(Sec/SPI)  LIPO(Sec/SPII) ...  CS Position'
                header = [c.strip().lstrip("#").strip() for c in line.split("\t")]
                if header and header[0].upper() == "ID":
                    columns = [c.split("(")[0].strip().upper() for c in header]
                continue
            cols = line.split("\t")
            if len(cols) < 2:
                continue
            name = cols[0].split()[0]
            prediction = cols[1].split("(")[0].strip().upper()  # 'SP' or 'SP(Sec/SPI)'
            likelihoods = {}
            for column, value in zip(columns or SIGNALP_DEFAULT_COLUMNS, cols):
                if column in SIGNALP_CLASSES:
                    try:
                        likelihoods[column] = round(float(value), 4)
                    except ValueError:
                        pass
            cs = re.search(r"CS pos:\s*(\d+)-(\d+)\.?\s*Pr:\s*([0-9.]+)", line)
            results[name] = {
                "prediction": prediction,
                "sp_end": int(cs.group(1)) if cs else None,
                "cs_prob": round(float(cs.group(3)), 4) if cs else None,
                "likelihoods": likelihoods,
            }
    for gff in out_dir.glob("*.gff3"):
        for line in gff.read_text().splitlines():
            cols = line.split("\t")
            if line.startswith("#") or len(cols) < 5 or "signal_peptide" not in cols[2]:
                continue
            entry = results.setdefault(cols[0].split()[0], {"prediction": "SP", "sp_end": None, "cs_prob": None,
                                                            "likelihoods": {}})
            if entry["sp_end"] is None:
                entry["sp_end"] = int(cols[4])
    if not results:
        raise RuntimeError(f"no SignalP results could be read from {out_dir}")
    for entry in results.values():
        if entry["prediction"] in ("OTHER", "NO_SP"):
            entry["sp_end"] = None
    return results


def run_signalp(binary: str, proteins, organism: str, work_dir: Path, mode: str, threads=None) -> dict:
    """Run SignalP 6.0 once per organism setting; reuse the results if the input is unchanged."""
    work_dir.mkdir(parents=True, exist_ok=True)
    fasta, out_dir = work_dir / "input.fasta", work_dir / "output"
    text = "".join(f">{p.name}\n{p.full_sequence}\n" for p in proteins)
    stamp = work_dir / "run_settings.json"
    settings = json.dumps({"mode": mode, "organism": organism, "md5": hashlib.md5(text.encode()).hexdigest()})
    if (fasta.exists() and stamp.exists() and stamp.read_text() == settings
            and (out_dir / "prediction_results.txt").exists()):
        log.info("SignalP (%s): reusing earlier results in %s", organism, out_dir)
        return parse_signalp_output(out_dir)
    fasta.write_text(text)
    cmd = [binary, "--fastafile", str(fasta), "--organism", organism,
           "--output_dir", str(out_dir), "--format", "txt", "--mode", mode]
    if threads:
        cmd += ["--torch_num_threads", str(threads)]
    log.info("Running SignalP (%s, %d sequences): %s", organism, len(proteins), " ".join(cmd))
    done = subprocess.run(cmd, capture_output=True, text=True)
    (work_dir / "signalp.log").write_text(done.stdout + "\n" + done.stderr)
    if done.returncode != 0:
        raise RuntimeError(f"SignalP exited with code {done.returncode}; see {work_dir / 'signalp.log'}")
    stamp.write_text(settings)
    return parse_signalp_output(out_dir)


NOT_SUITABLE_NOTE = ("not suitable for SignalP analysis: origin (eukarya / other) could not be "
                     "determined; full sequence kept, nothing removed")


def predict_and_cleave(proteins, origin_info, args, work_dir: Path) -> dict:
    """
    Run SignalP with the organism setting of each protein and remove Sec/SPI and
    Tat/SPI signal peptides in place (protein.sequence becomes the mature
    sequence). Proteins of unknown origin are not analysed and keep their full
    sequence. Returns per-protein details.
    """
    groups = {"eukarya": [], "other": []}
    for protein in proteins:
        origin = origin_info[protein.name]["origin"]
        if origin in groups:
            groups[origin].append(protein)
    predictions = {}
    for setting, members in groups.items():
        if members:
            predictions[setting] = run_signalp(args.signalp_bin, members, setting,
                                               work_dir / setting, args.signalp_mode, args.signalp_threads)

    info = {}
    for protein in proteins:
        origin = origin_info[protein.name]["origin"]
        entry = {"signalp_setting": origin if origin in groups else "not run", "prediction": "",
                 "prediction_code": "", "likelihoods": {}, "signal_peptide": "", "sp_end": None,
                 "cs_prob": None, "removed": False, "not_analysed": False, "note": ""}
        if origin not in groups:
            entry.update(not_analysed=True, note=NOT_SUITABLE_NOTE)
            info[protein.name] = entry
            continue
        pred = predictions.get(origin, {}).get(protein.name)
        if pred is None:
            entry["note"] = "no SignalP result for this sequence"
            info[protein.name] = entry
            continue
        label = SIGNALP_LABELS.get(pred["prediction"], pred["prediction"])
        entry.update(prediction=label, prediction_code=pred["prediction"],
                     likelihoods=pred.get("likelihoods") or {})
        if pred["sp_end"]:
            entry.update(signal_peptide=f"1-{pred['sp_end']}", sp_end=pred["sp_end"], cs_prob=pred["cs_prob"])
            if pred["prediction"] in CLEAVED_TYPES:
                protein.sp_end = pred["sp_end"]
                protein.sequence = protein.full_sequence[pred["sp_end"]:]
                entry["removed"] = True
            else:
                entry["note"] = (f"{label} signal peptide predicted, NOT removed "
                                 "(only Sec/SPI and Tat/SPI signal peptides are removed)")
        info[protein.name] = entry
    n_removed = sum(e["removed"] for e in info.values())
    n_skipped = sum(e["not_analysed"] for e in info.values())
    log.info("SignalP: signal peptide removed from %d / %d proteins%s", n_removed, len(proteins),
             f"; {n_skipped} not suitable for SignalP analysis (origin unknown)" if n_skipped else "")
    for name, entry in info.items():
        if entry["note"] and not entry["removed"] and not entry["not_analysed"]:
            log.info("  %s: %s", name, entry["note"])
    return info


# Names as shown on the SignalP 6.0 web server
SIGNALP_NAMES = {
    "OTHER": "Other",
    "SP": "Signal Peptide (Sec/SPI)",
    "LIPO": "Lipoprotein signal peptide (Sec/SPII)",
    "TAT": "TAT signal peptide (Tat/SPI)",
    "TATLIPO": "TAT Lipoprotein signal peptide (Tat/SPII)",
    "PILIN": "Pilin-like signal peptide (Sec/SPIII)",
}
SIGNALP_NOT_PREDICTED = "not predicted in this mode"


def signalp_table(proteins, origin_info, sp_info) -> pd.DataFrame:
    """
    One row per protein: SignalP setting, likelihood of every class, prediction,
    cleavage site and probability, and what was done to the sequence.
    """
    rows = []
    for protein in proteins:
        entry = sp_info.get(protein.name, {})
        origin = origin_info.get(protein.name, {})
        setting = entry.get("signalp_setting", "not run")
        code = entry.get("prediction_code", "")
        row = {
            "protein_id": protein.name,
            "original_id": protein.original_id,
            "description": protein.description[len(protein.original_id):].strip(),
            "origin": origin.get("origin", ""),
            "organism": origin.get("organism", ""),
            "signalp_organism_setting": setting,
            "prediction": SIGNALP_NAMES.get(code, code) if code else "",
        }
        likelihoods = entry.get("likelihoods") or {}
        for key, name in SIGNALP_NAMES.items():
            if setting == "not run" or not code:
                value = None
            elif setting == "eukarya" and key not in ("OTHER", "SP"):
                value = SIGNALP_NOT_PREDICTED
            elif key in likelihoods:
                value = likelihoods[key]
            else:
                # eukarya mode reports only Other and Sec/SPI
                value = SIGNALP_NOT_PREDICTED
            row[f"likelihood: {name}"] = value
        sp_end = entry.get("sp_end")
        row["cleavage_site"] = f"between pos. {sp_end} and {sp_end + 1}" if sp_end else ""
        row["cleavage_site_probability"] = entry.get("cs_prob")
        row["signal_peptide_sequence"] = protein.full_sequence[:sp_end] if sp_end else ""
        if entry.get("not_analysed"):
            action = "SignalP not run (origin unknown): full sequence kept"
        elif entry.get("removed"):
            action = f"signal peptide removed: residues 1-{sp_end} cut off"
        elif sp_end:
            action = (f"signal peptide kept: {SIGNALP_LABELS.get(code, code)} is not removed "
                      "(only Sec/SPI and Tat/SPI are removed)")
        elif code:
            action = "no signal peptide: full sequence kept"
        else:
            action = entry.get("note") or "no SignalP result: full sequence kept"
        row["action"] = action
        row["full_length"] = len(protein.full_sequence)
        row["mature_length"] = protein.length
        row["mature_N_terminus"] = protein.sequence[:15]
        row["mature_sequence"] = protein.sequence
        rows.append(row)
    return pd.DataFrame(rows)


SIGNALP_NOTES = pd.DataFrame({"column / term": [
    "signalp_organism_setting", "likelihood: ...", SIGNALP_NOT_PREDICTED, "prediction",
    "cleavage_site", "cleavage_site_probability", "action", "mature_N_terminus / mature_sequence",
    "removal rule"], "meaning": [
    "eukarya or other (bacteria/archaea), from the origin step; 'not run' when the origin is unknown",
    "SignalP 6.0 probability of each class; the classes of one protein add up to about 1",
    "eukarya mode predicts only Other and Sec/SPI, so the other classes have no value",
    "the class with the highest likelihood, named as on the SignalP 6.0 web server",
    "SignalP's predicted cleavage site; the signal peptide is residues 1 to the first position",
    "SignalP's probability for that cleavage site (low values = uncertain mature N-terminus)",
    "what was done to the sequence before the structure search",
    "the sequence used for the structure search (first 15 residues / whole sequence)",
    "only Sec/SPI and Tat/SPI signal peptides are removed; Sec/SPII, Tat/SPII (lipoproteins) and "
    "Sec/SPIII (pilin-like) are reported but kept in the sequence",
]})


def write_cleaved_fasta(proteins, sp_info, path: Path):
    """Mature sequences with the original IDs; the header notes what was removed."""
    with path.open("w") as handle:
        for protein in proteins:
            description = protein.description[len(protein.original_id):].strip()
            entry = sp_info.get(protein.name, {})
            if entry.get("removed"):
                tag = f"[signal_peptide={entry['signal_peptide']}_removed ({entry['prediction']})]"
            elif entry.get("not_analysed"):
                tag = "[signalp_not_run_origin_unknown]"
            else:
                tag = "[no_signal_peptide_removed]"
            handle.write(f">{protein.original_id} {description} {tag}".replace("  ", " ") + "\n")
            for i in range(0, protein.length, 60):
                handle.write(protein.sequence[i : i + 60] + "\n")


# --------------------------------------------------------------------------- #
# Tier 1: RCSB PDB (searched with the mature sequences)
# --------------------------------------------------------------------------- #
def _pick(mapping: dict, *keys):
    for key in keys:
        if mapping.get(key) is not None:
            return mapping[key]
    return None


def rcsb_sequence_search(session: requests.Session, sequence: str, evalue: float):
    """
    MMseqs2 search of experimental PDB polymer entities via the RCSB Search API,
    pre-filtered to 100 % identity over the aligned region. Returns one record per
    polymer entity with its longest alignment ('match_context').
    """
    hits, start, rows = [], 0, 100
    while True:
        payload = {
            "query": {
                "type": "terminal",
                "service": "sequence",
                "parameters": {
                    "evalue_cutoff": evalue,
                    "identity_cutoff": 1.0,
                    "sequence_type": "protein",
                    "value": sequence,
                },
            },
            "return_type": "polymer_entity",
            "request_options": {
                "paginate": {"start": start, "rows": rows},
                "results_verbosity": "verbose",
                "results_content_type": ["experimental"],
            },
        }
        response = session.post(RCSB_SEARCH_URL, json=payload, timeout=180)
        if response.status_code == 204:  # RCSB answers 204 when nothing matches
            return hits
        response.raise_for_status()
        data = response.json()
        for result in data.get("result_set", []):
            contexts = [
                ctx
                for service in result.get("services", [])
                for node in service.get("nodes", [])
                for ctx in (node.get("match_context") or [])
            ]
            if not contexts:
                continue
            best = max(contexts, key=lambda c: c.get("alignment_length") or 0)
            identifier = result["identifier"]
            hits.append(
                {
                    "polymer_entity": identifier,
                    "entry_id": identifier.split("_")[0].upper(),
                    "match_context": best,
                }
            )
        start += rows
        if start >= data.get("total_count", 0):
            return hits


def evaluate_rcsb_alignment(ctx: dict, query_length: int) -> dict:
    """Identity / coverage metrics for one RCSB alignment."""
    identity = _pick(ctx, "sequence_identity")
    q_start = _pick(ctx, "query_beg", "query_start")
    q_end = _pick(ctx, "query_end")
    mismatches = _pick(ctx, "mismatches") or 0
    gaps = _pick(ctx, "gaps_opened") or 0
    metrics = {
        "identity": identity,
        "query_start": q_start,
        "query_end": q_end,
        "alignment_length": _pick(ctx, "alignment_length"),
        "mismatches": mismatches,
        "gaps_opened": gaps,
        "subject_length": _pick(ctx, "subject_length"),
        "evalue": _pick(ctx, "evalue"),
        "bitscore": _pick(ctx, "bitscore"),
        "uncovered_query_residues": None,
        "query_coverage": None,
        "exact_alignment": False,
        "full_length_exact": False,
    }
    if identity is None or q_start is None or q_end is None:
        log.warning("RCSB alignment lacks identity/position fields: %s", sorted(ctx))
        return metrics
    uncovered = (q_start - 1) + (query_length - q_end)
    exact = identity >= 0.9999 and mismatches == 0 and gaps == 0
    metrics.update(
        uncovered_query_residues=uncovered,
        query_coverage=round((q_end - q_start + 1) / query_length, 4),
        exact_alignment=exact,
        full_length_exact=exact and uncovered == 0,
    )
    return metrics


def rcsb_entry_metadata(session: requests.Session, entry_ids):
    """Resolution and experimental method for PDB entries (RCSB Data API, GraphQL)."""
    query = (
        "query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id "
        "rcsb_entry_info { resolution_combined experimental_method } exptl { method } } }"
    )
    metadata, ids = {}, sorted(set(entry_ids))
    for i in range(0, len(ids), 100):
        response = session.post(
            RCSB_GRAPHQL_URL,
            json={"query": query, "variables": {"ids": ids[i : i + 100]}},
            timeout=180,
        )
        response.raise_for_status()
        for entry in (response.json().get("data") or {}).get("entries") or []:
            if not entry:
                continue
            info = entry.get("rcsb_entry_info") or {}
            resolutions = [r for r in (info.get("resolution_combined") or []) if r is not None]
            method = info.get("experimental_method") or ";".join(
                e.get("method", "") for e in (entry.get("exptl") or [])
            )
            metadata[entry["rcsb_id"].upper()] = {
                "resolution_A": min(resolutions) if resolutions else None,
                "method": method,
            }
    return metadata


def compress_positions(positions) -> str:
    """[1, 2, 3, 7, 9, 10] -> '1-3, 7, 9-10'."""
    positions, parts = sorted(positions), []
    i = 0
    while i < len(positions):
        j = i
        while j + 1 < len(positions) and positions[j + 1] == positions[j] + 1:
            j += 1
        parts.append(str(positions[i]) if i == j else f"{positions[i]}-{positions[j]}")
        i = j + 1
    return ", ".join(parts)


# --------------------------------------------------------------------------- #
# PDB construct checks: extra residues are described (tags named); species must match
# --------------------------------------------------------------------------- #
# Known expression tags and protease sites, recognized in the extra residues
TAG_MOTIFS = {
    "His-tag": re.compile(r"H{5,}"),
    "Strep-tag II": re.compile(r"WSHPQFEK"),
    "FLAG-tag": re.compile(r"DYKDDDDK"),
    "Myc-tag": re.compile(r"EQKLISEEDL"),
    "HA-tag": re.compile(r"YPYDVPDYA"),
    "Avi-tag": re.compile(r"GLNDIFEAQKIEWHE"),
    "S-tag": re.compile(r"KETAAAKFERQHMDS"),
    "T7-tag": re.compile(r"MASMTGGQQMG"),
    "TEV site": re.compile(r"ENLYFQ"),
    "thrombin site": re.compile(r"LVPRGS"),
    "PreScission site": re.compile(r"LEVLFQ"),
}
# Short leftovers of start codons, restriction sites and protease cleavage
# (e.g. thrombin 'GSH', TEV/MCSG 'SNA', PreScission 'GP', XhoI 'LE').
REMNANTS_N_TERMINAL = {
    "M", "G", "S", "A", "GS", "SH", "AS", "MA", "MG", "MS", "GA", "GP", "SM", "AM", "HM",
    "GSH", "GSHM", "GSHMA", "GSHMAS", "GSHMS", "SHM", "SNA", "SNAM", "GAM", "GAMA", "GAMG",
    "GPLGS", "GPLG", "GPH", "MAS", "MASM", "MGS", "MSG", "GSG", "GSS", "GSM", "AMA",
}
REMNANTS_C_TERMINAL = {"G", "S", "A", "GS", "LE", "KL", "AAA", "GSLE", "AALE", "AAALE", "KLAAALE", "VE"}
MAX_LINKER_LENGTH = 12  # other residues allowed around known tags (linkers, cloning sites)


def describe_extension(extra: str, side: str, protein) -> dict:
    """
    Describe residues the PDB construct has beyond the mature sequence. This never
    rejects an entry; it only reports what the extra residues are.
      'type'   what the stretch is, e.g. 'His-tag + thrombin site', 'cloning/protease-site
               remnant', 'end of the removed signal peptide', or 'unknown, not a known tag'
      'tags'   names of the known tags / protease sites found
      'known'  True when the whole stretch is explained by known tags, a cloning remnant
               or the protein's own signal peptide
    """
    if not extra:
        return {"type": "", "tags": [], "known": True}
    parts, rest = [], extra
    if side == "N" and protein.sp_end:
        signal = protein.full_sequence[: protein.sp_end]
        k = next((k for k in range(min(len(rest), len(signal)), 0, -1) if rest.endswith(signal[-k:])), 0)
        if k:
            parts.append("removed signal peptide" if k == len(signal)
                         else f"last {k} residues of the removed signal peptide")
            rest = rest[:-k]
    if not rest:
        return {"type": " + ".join(parts), "tags": [], "known": True}
    found, other = [], rest
    for name, motif in TAG_MOTIFS.items():
        if motif.search(other):
            found.append(name)
            other = motif.sub("", other)
    if rest in (REMNANTS_N_TERMINAL if side == "N" else REMNANTS_C_TERMINAL):
        return {"type": " + ".join(["cloning/protease-site remnant"] + parts), "tags": [], "known": True}
    if found and len(other) <= MAX_LINKER_LENGTH:
        return {"type": " + ".join(found + parts), "tags": found, "known": True}
    if found:
        return {"type": " + ".join(found + [f"{len(other)} other residues, not a known tag"] + parts),
                "tags": found, "known": False}
    return {"type": " + ".join(["unknown, not a known tag"] + parts), "tags": [], "known": False}


UNINFORMATIVE_ORGANISMS = ("uncultured", "metagenome", "unidentified", "unclassified",
                           "synthetic construct", "environmental", "unknown")


def species_keys(names) -> set:
    """{(genus, species or None)} from organism names; strains and uninformative names are ignored."""
    keys = set()
    for name in names:
        text = re.sub(r"\(.*?\)|[\[\]'\"]", " ", name or "").replace("Candidatus ", "").strip().lower()
        if not text or any(u in text for u in UNINFORMATIVE_ORGANISMS):
            continue
        words = text.split()
        species = words[1] if len(words) > 1 and words[1] not in ("sp.", "sp", "bacterium") else None
        keys.add((words[0], species))
    return keys


def species_match(names_a, names_b):
    """True / False, or None when either side has no usable organism name."""
    a, b = species_keys(names_a), species_keys(names_b)
    if not a or not b:
        return None
    return any(g1 == g2 and (s1 == s2 or s1 is None or s2 is None) for g1, s1 in a for g2, s2 in b)


def protein_organisms(protein) -> list:
    """Organism names known for the protein itself (from the origin step and the header)."""
    names = []
    info = ORIGIN_INFO.get(protein.name, {})
    if info.get("organism"):
        names += [n.strip() for n in info["organism"].split(";")]
    if HEADER_IDS.get(protein.name, {}).get("species"):
        names.append(HEADER_IDS[protein.name]["species"])
    return [n for n in dict.fromkeys(names) if n]


def check_pdb_entity(cif_path: Path, polymer_entity: str, query: str, q_start: int, q_end: int) -> dict:
    """
    Read one PDB entity from its mmCIF file:
      missing   query positions (1-based) without a CA atom, for the most complete chain
      chain, entity
      extra_n, extra_c   residues of the construct before / after the query
      organisms          source organism(s) of the entity
    An entity id of '?' means "the entity whose sequence contains the query"
    (used for UniParc candidates). Raises ValueError if the query cannot be placed.
    """
    data = MMCIF2Dict(str(cif_path))
    as_list = lambda key: data.get(key) if isinstance(data.get(key), list) else [data.get(key)]
    entity_id = polymer_entity.split("_")[-1]
    segment = query[q_start - 1 : q_end]

    entity_seq = None
    for eid, code in zip(as_list("_entity_poly.entity_id"),
                         as_list("_entity_poly.pdbx_seq_one_letter_code_can")):
        code = re.sub(r"\s", "", code or "").upper()
        if code and (eid == entity_id or (entity_id == "?" and segment in code)):
            entity_seq, entity_id = code, eid
            break
    if not entity_seq:
        raise ValueError(f"entity {entity_id} sequence not found in {cif_path.name}")
    offset = entity_seq.find(segment)
    if offset < 0:
        raise ValueError(f"query segment not found in entity {entity_id} sequence")

    organisms = []
    for prefix, field in (("_entity_src_gen", "pdbx_gene_src_scientific_name"),
                          ("_entity_src_nat", "pdbx_organism_scientific"),
                          ("_pdbx_entity_src_syn", "organism_scientific")):
        for eid, name in zip(as_list(f"{prefix}.entity_id"), as_list(f"{prefix}.{field}")):
            if eid == entity_id and name and name not in ("?", ".") and name not in organisms:
                organisms.append(name.strip("'\""))

    models = as_list("_atom_site.pdbx_PDB_model_num")
    first_model = models[0] if models else None
    observed = {}
    for ent, chain, seq_id, atom, model in zip(
        as_list("_atom_site.label_entity_id"), as_list("_atom_site.label_asym_id"),
        as_list("_atom_site.label_seq_id"), as_list("_atom_site.label_atom_id"), models,
    ):
        if ent == entity_id and atom == "CA" and model == first_model and seq_id not in (".", "?"):
            observed.setdefault(chain, set()).add(int(seq_id))
    if not observed:
        raise ValueError(f"no CA atoms for entity {entity_id}")

    best = None
    for chain, seen in observed.items():
        # query position q sits at entity position (offset + q - q_start + 1)
        missing = [q for q in range(q_start, q_end + 1) if offset + q - q_start + 1 not in seen]
        if best is None or len(missing) < len(best[0]):
            best = (missing, chain)
    return {"missing": best[0], "chain": best[1], "entity": entity_id,
            "extra_n": entity_seq[:offset], "extra_c": entity_seq[offset + len(segment):],
            "organisms": organisms}



def missing_regions(row: dict) -> str:
    """Query residues absent from the PDB construct, e.g. '1-12, 290-293'."""
    q_start, q_end, q_len = row["query_start"], row["query_end"], row["query_length"]
    return compress_positions(list(range(1, q_start)) + list(range(q_end + 1, q_len + 1)))


def rcsb_decision(row: dict, max_resolution: float) -> str:
    """
    Sequence-level decision. Only exact alignments (no substitutions, no gaps)
    covering the WHOLE query count. The coordinates are checked afterwards.
    """
    if not row["exact_alignment"]:
        return "rejected: alignment not exact (substitutions or gaps)"
    if row["uncovered_query_residues"]:
        return (f"rejected: {row['uncovered_query_residues']} residues not in PDB construct "
                f"({row['missing_regions']})")
    if row["resolution_A"] is None:
        return "rejected: no resolution reported (e.g. NMR)"
    if row["resolution_A"] > max_resolution:
        return f"rejected: resolution {row['resolution_A']} A > {max_resolution} A"
    return "candidate"


def run_rcsb_tier(session, proteins, args, cache_dir, struct_dir, tmp_dir):
    progress = Progress()

    def search_one(protein):
        hit_rows = []
        log.info("[RCSB %d/%d] %s (%d aa)", progress.next(), len(proteins), protein.name, protein.length)
        cache_file = cache_dir / f"{sequence_md5(protein.sequence)}_rcsb_e{args.evalue:g}.json"
        try:
            hits = cached_json(
                cache_file, lambda: rcsb_sequence_search(session, protein.sequence, args.evalue)
            )
        except requests.RequestException as err:
            log.error("RCSB search failed for %s: %s", protein.name, err)
            LOOKUP_ERRORS[protein.name] = f"RCSB search failed: {err}"
            hits = []
        for hit in hits:
            hit_rows.append(
                {
                    "protein_id": protein.name,
                    "query_length": protein.length,
                    "polymer_entity": hit["polymer_entity"],
                    "entry_id": hit["entry_id"],
                    "found_by": "RCSB sequence search",
                    **evaluate_rcsb_alignment(hit["match_context"], protein.length),
                }
            )
        # PDB entries that UniParc lists with exactly this sequence (mature, or full
        # with the signal peptide, which also contains the mature sequence)
        known = {h["entry_id"].upper() for h in hits}
        for pdb_id in uniparc_ids(uniparc_for_protein(session, protein, cache_dir), "pdb"):
            if pdb_id in known:
                continue
            known.add(pdb_id)
            hit_rows.append({
                "protein_id": protein.name, "query_length": protein.length,
                "polymer_entity": f"{pdb_id}_?", "entry_id": pdb_id, "found_by": "UniParc",
                "identity": 1.0, "query_start": 1, "query_end": protein.length,
                "alignment_length": protein.length, "mismatches": 0, "gaps_opened": 0,
                "subject_length": None, "evalue": None, "bitscore": None,
                "uncovered_query_residues": 0, "query_coverage": 1.0,
                "exact_alignment": True, "full_length_exact": True,
            })
            log.info("  %s: PDB %s found through UniParc", protein.name, pdb_id)
        time.sleep(args.delay)
        return hit_rows

    hit_rows = [row for rows in parallel_map(search_one, proteins) for row in rows]

    metadata = {}
    if hit_rows:
        try:
            metadata = rcsb_entry_metadata(session, [r["entry_id"] for r in hit_rows])
        except requests.RequestException as err:
            log.error("RCSB resolution lookup failed: %s", err)
            for protein_id in {r["protein_id"] for r in hit_rows}:
                LOOKUP_ERRORS[protein_id] = f"RCSB resolution lookup failed: {err}"

    for row in hit_rows:
        row.update(metadata.get(row["entry_id"], {"resolution_A": None, "method": None}))
        row["missing_regions"] = missing_regions(row) if row["exact_alignment"] else ""
        row["decision"] = rcsb_decision(row, args.max_resolution)
        row["unmodelled_residues"] = None
        row["unmodelled_positions"] = ""
        row["chain"] = ""
        row["extra_N_terminal"] = row["extra_C_terminal"] = row["extra_residues"] = ""
        row["known_tags"] = row["extra_residues_explained"] = ""
        row["pdb_organism"] = row["protein_organism"] = row["species_check"] = ""

    # Coordinate check: every residue of the mature sequence must have a CA atom.
    # Candidates are tried best resolution first until enough pass.
    by_id = {p.name: p for p in proteins}
    results, candidates_of = {}, {}
    for row in hit_rows:
        if row["decision"] == "candidate":
            candidates_of.setdefault(row["protein_id"], []).append(row)
    def check_candidates(item):
        protein_id, rows = item
        protein = by_id[protein_id]
        rows.sort(key=lambda r: (r["resolution_A"], -(r["bitscore"] or 0)))
        passed, seen_entries, n_checked, download_errors = [], set(), 0, 0
        for row in rows:
            if len(passed) >= args.max_pdb_downloads:
                row["decision"] = "not checked (enough structures kept)"
                continue
            if n_checked >= args.max_pdb_checks:
                row["decision"] = f"not checked (limit of {args.max_pdb_checks} files)"
                continue
            if row["entry_id"] in seen_entries:
                row["decision"] = "not checked (same entry as another hit)"
                continue
            seen_entries.add(row["entry_id"])
            n_checked += 1
            local = tmp_dir / f"{row['entry_id']}.cif"
            try:
                download(session, RCSB_DOWNLOAD_URL.format(entry_id=row["entry_id"]), local)
                checked = check_pdb_entity(
                    local, row["polymer_entity"], protein.sequence, row["query_start"], row["query_end"]
                )
                row["polymer_entity"] = f"{row['entry_id']}_{checked['entity']}"
            except requests.RequestException as err:
                download_errors += 1
                row["decision"] = f"not checked: download failed ({err})"
                continue
            except ValueError as err:
                row["decision"] = f"rejected: coordinates could not be checked ({err})"
                continue
            missing = checked["missing"]
            row["chain"] = checked["chain"]
            row["unmodelled_residues"] = len(missing)
            row["unmodelled_positions"] = compress_positions(missing)
            # extra residues of the construct: only tags are allowed
            # extra residues of the construct: reported, known tags named (never a reason to reject)
            extras, tags, all_known = [], [], True
            for side, label, extra in (("N", "N-terminal", checked["extra_n"]), ("C", "C-terminal", checked["extra_c"])):
                info = describe_extension(extra, side, protein)
                row[f"extra_{label.split('-')[0]}_terminal"] = extra
                if extra:
                    extras.append(f"{label} {extra} ({len(extra)} aa: {info['type']})")
                    tags += [t for t in info["tags"] if t not in tags]
                    all_known = all_known and info["known"]
            row["extra_residues"] = "; ".join(extras)
            row["known_tags"] = ", ".join(tags)
            row["extra_residues_explained"] = ("no extra residues" if not extras
                                               else "yes" if all_known else "no (unknown residues)")
            # species of the PDB entity vs the protein
            own = protein_organisms(protein)
            row["pdb_organism"] = "; ".join(checked["organisms"])
            row["protein_organism"] = "; ".join(own)
            match = species_match(own, checked["organisms"])
            row["species_check"] = {True: "same species", False: "DIFFERENT species",
                                    None: "not compared (organism unknown or uninformative)"}[match]
            if missing:
                row["decision"] = (f"rejected: {len(missing)} residues without coordinates "
                                   f"({row['unmodelled_positions']})")
            elif match is False:
                row["decision"] = (f"rejected: species differs (PDB: {row['pdb_organism']}; "
                                   f"protein: {row['protein_organism']})")
            else:
                row["decision"] = "accepted"
                passed.append((row, local))

        if not passed:
            if download_errors and download_errors == n_checked:
                LOOKUP_ERRORS[protein_id] = "PDB structure download failed"
            return
        best = passed[0][0]
        downloaded = []
        for row, local in passed:
            dest = struct_dir / f"{protein_id}__RCSB_{row['entry_id']}.cif"
            shutil.copyfile(local, dest)
            downloaded.append(dest.name)
        notes = []
        if best["extra_residues"]:
            notes.append("construct has extra residues: " + best["extra_residues"])
        notes.append(f"species: {best['species_check']}"
                     + (f" ({best['pdb_organism']})" if best["pdb_organism"] else ""))
        results[protein_id] = {
            "source": "RCSB-PDB",
            "structure_id": best["entry_id"],
            "chain": best["chain"],
            "structure_file": "; ".join(downloaded),
            "identity": best["identity"],
            "query_coverage": best["query_coverage"],
            "resolution_A": best["resolution_A"],
            "method": best["method"],
            "n_qualifying_pdb_entries": len(passed),
            "all_qualifying_pdb_entries": ";".join(r["entry_id"] for r, _ in passed),
            "extra_residues": best["extra_residues"] or "none",
            "known_tags": best["known_tags"],
            "extra_residues_explained": best["extra_residues_explained"],
            "species_check": best["species_check"],
            "status": "Accepted",
            "note": "; ".join(notes),
        }

    parallel_map(check_candidates, list(candidates_of.items()))

    # one line per protein that had PDB hits but no acceptable structure
    for protein_id in sorted({r["protein_id"] for r in hit_rows} - set(results)):
        rows = [r for r in hit_rows if r["protein_id"] == protein_id]
        checked = [r for r in rows if r["chain"]]
        if checked:
            closest = min(checked, key=lambda r: r["unmodelled_residues"] or 0)
            reason = f"closest {closest['entry_id']}: {closest['decision'].replace('rejected: ', '')}"
        else:
            closest = min(rows, key=lambda r: (not r["exact_alignment"], r["uncovered_query_residues"] or 0))
            reason = f"closest {closest['entry_id']}: {closest['decision'].replace('rejected: ', '')}"
        PDB_REJECTION_NOTES[protein_id] = f"PDB rejected, {reason}"
        log.info("%s: no complete PDB structure (%s) -> AlphaFold DB", protein_id, reason)

    return results, pd.DataFrame(hit_rows)


# --------------------------------------------------------------------------- #
# Tier 2: AlphaFold DB
# --------------------------------------------------------------------------- #
def afdb_sequence_summary(session: requests.Session, sequence: str):
    """
    Exact-sequence lookup in AlphaFold DB via /api/sequence/summary?type=md5.
    The hex case expected by the API is not documented clearly, so both are tried.
    """
    digest = sequence_md5(sequence)
    for candidate in (digest.upper(), digest):
        response = session.get(
            AFDB_SEQUENCE_SUMMARY_URL, params={"id": candidate, "type": "md5"}, timeout=120
        )
        if 400 <= response.status_code < 500:
            continue
        response.raise_for_status()
        structures = (response.json() or {}).get("structures") or []
        if structures:
            return [
                {"model_identifier": (s.get("summary", s)).get("model_identifier"),
                 "model_url": (s.get("summary", s)).get("model_url")}
                for s in structures
            ]
    return []


def afdb_predictions(session: requests.Session, accession: str):
    """AlphaFold DB models for a UniProt accession: [{'model_identifier', 'model_url'}]."""
    response = session.get(AFDB_PREDICTION_URL.format(accession=accession), timeout=120)
    if response.status_code in (400, 404):
        return []
    response.raise_for_status()
    entries = response.json() or []
    if isinstance(entries, dict):
        entries = [entries]
    models = []
    for entry in entries:
        url = entry.get("pdbUrl") or entry.get("cifUrl")
        if url:
            models.append({"model_identifier": entry.get("entryId") or f"AF-{accession}", "model_url": url})
    return models


def uniprot_id_mapping(session, from_db: str, ids):
    """UniProt ID mapping (e.g. RefSeq_Protein -> UniProtKB): {input_id: [accession, ...]}."""
    response = session.post(f"{UNIPROT_IDMAPPING_URL}/run",
                            data={"from": from_db, "to": "UniProtKB", "ids": ",".join(ids)}, timeout=60)
    response.raise_for_status()
    job = response.json()["jobId"]
    for _ in range(200):
        status = session.get(f"{UNIPROT_IDMAPPING_URL}/status/{job}", timeout=60)
        status.raise_for_status()
        state = status.json().get("jobStatus")
        if state in ("NEW", "RUNNING"):
            time.sleep(3)
            continue
        if state not in (None, "FINISHED"):
            raise RuntimeError(f"UniProt ID mapping job {job}: {status.json()}")
        break
    details = session.get(f"{UNIPROT_IDMAPPING_URL}/details/{job}", timeout=60)
    details.raise_for_status()
    url = details.json()["redirectURL"]
    if "/stream/" not in url:
        url = url.replace("/results/", "/results/stream/")
    result = session.get(url, params={"format": "tsv", "fields": "accession"}, timeout=300)
    result.raise_for_status()
    mapped = {}
    for line in result.text.splitlines()[1:]:  # From, Entry
        cols = line.split("\t")
        if len(cols) >= 2 and cols[1]:
            mapped.setdefault(cols[0], []).append(cols[1])
    return mapped


def rcsb_entity_uniprot(session, entity_ids):
    """UniProt accessions linked to PDB polymer entities: {entity_id: [accession, ...]}."""
    query = ("query($ids: [String!]!) { polymer_entities(entity_ids: $ids) { rcsb_id "
             "rcsb_polymer_entity_container_identifiers { uniprot_ids } } }")
    out, ids = {}, sorted(set(entity_ids))
    for i in range(0, len(ids), 100):
        response = session.post(RCSB_GRAPHQL_URL,
                                json={"query": query, "variables": {"ids": ids[i : i + 100]}}, timeout=180)
        response.raise_for_status()
        for entity in (response.json().get("data") or {}).get("polymer_entities") or []:
            if entity:
                ids_ = (entity.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids")
                out[entity["rcsb_id"].upper()] = ids_ or []
    return out


def sifts_uniprot(session, pdb_id: str, cache_dir: Path) -> dict:
    """
    UniProt accessions of a PDB entry from PDBe SIFTS: {accession: [entity_id, ...]}.
    Empty when PDBe has no mapping (HTTP 404). Cached in cache/sifts_<pdb>.json.
    """
    def fetch():
        response = session.get(PDBE_SIFTS_URL.format(pdb_id=pdb_id.lower()), timeout=60)
        if response.status_code == 404:
            return {}
        response.raise_for_status()
        mapped = (response.json().get(pdb_id.lower()) or {}).get("UniProt") or {}
        return {acc: sorted({str(m["entity_id"]) for m in info.get("mappings") or [] if m.get("entity_id") is not None})
                for acc, info in mapped.items()}
    return cached_json(cache_dir / f"sifts_{pdb_id.upper()}.json", fetch)


def sifts_many(session, pdb_ids, cache_dir: Path) -> dict:
    """PDBe SIFTS mappings for several PDB entries, fetched by the workers in parallel: {pdb_id: mapping}."""
    def one(pdb_id):
        try:
            return sifts_uniprot(session, pdb_id, cache_dir)
        except (requests.RequestException, ValueError) as err:
            log.warning("PDBe SIFTS mapping for %s could not be read: %s", pdb_id, err)
            return {}
    ids = sorted({i.upper() for i in pdb_ids})
    return dict(zip(ids, parallel_map(one, ids)))


def pdb_uniprot(session, entry_ids, cache_dir: Path) -> dict:
    """UniProt accessions of PDB entries from RCSB and PDBe SIFTS combined: {entry_id: [accession, ...]}."""
    try:
        combined = rcsb_entry_uniprot(session, entry_ids)
    except requests.RequestException as err:
        log.warning("RCSB UniProt links could not be read: %s", err)
        combined = {}
    for pdb_id, mapping in sifts_many(session, entry_ids, cache_dir).items():
        extra = list(mapping)
        accs = combined.setdefault(pdb_id.upper(), [])
        accs += [a for a in extra if a not in accs]
    return combined


def rcsb_entry_uniprot(session, entry_ids):
    """UniProt accessions linked to the protein entities of PDB entries: {entry_id: [accession, ...]}."""
    query = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id polymer_entities { "
             "rcsb_polymer_entity_container_identifiers { uniprot_ids } } } }")
    out, ids = {}, sorted(set(entry_ids))
    for i in range(0, len(ids), 100):
        response = session.post(RCSB_GRAPHQL_URL,
                                json={"query": query, "variables": {"ids": ids[i : i + 100]}}, timeout=180)
        response.raise_for_status()
        for entry in (response.json().get("data") or {}).get("entries") or []:
            if not entry:
                continue
            accs = []
            for entity in entry.get("polymer_entities") or []:
                ids_ = (entity.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids")
                accs += [a for a in ids_ or [] if a not in accs]
            out[entry["rcsb_id"].upper()] = accs
    return out


def model_residues(path: Path):
    """(one-letter residue, CA B-factor = pLDDT) for the first chain of a model."""
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    model = next(parser.get_structure(path.stem, str(path)).get_models())
    for chain in model:
        return [(seq1(r.get_resname()), r["CA"].get_bfactor())
                for r in chain if r.id[0] == " " and "CA" in r]
    return []


def collect_uniprot_candidates(session, proteins, rcsb_hits, cache_dir):
    """UniProt accessions worth checking in AlphaFold DB, per protein."""
    # accessions of records with exactly this sequence first, then those from the header
    exact_of = parallel_map(lambda p: uniparc_ids(uniparc_for_protein(session, p, cache_dir), "uniprot"), proteins)
    candidates = {}
    for p, exact in zip(proteins, exact_of):
        candidates[p.name] = exact + [a for a in HEADER_IDS[p.name]["uniprot"] if a not in exact]
    names = set(candidates)

    for kind, from_db in (("refseq", "RefSeq_Protein"), ("genbank", "EMBL-GenBank-DDBJ_CDS"),
                          ("genbank_nt", "EMBL-GenBank-DDBJ")):
        wanted = sorted({a for p in proteins for a in HEADER_IDS[p.name][kind]})
        if not wanted:
            continue
        cache_file = cache_dir / f"idmapping_{from_db}_{hashlib.md5(','.join(wanted).encode()).hexdigest()}.json"
        try:
            mapped = cached_json(cache_file, lambda: uniprot_id_mapping(session, from_db, wanted))
        except (requests.RequestException, RuntimeError, KeyError) as err:
            log.warning("UniProt ID mapping (%s) failed: %s", from_db, err)
            continue
        for p in proteins:
            for acc in HEADER_IDS[p.name][kind]:
                for hit in mapped.get(acc, []) + mapped.get(acc.rsplit(".", 1)[0], []):
                    if hit not in candidates[p.name]:
                        candidates[p.name].append(hit)

    header_pdb = sorted({pdb for p in proteins for pdb in HEADER_IDS[p.name]["pdb"]})
    if header_pdb:
        linked = pdb_uniprot(session, header_pdb, cache_dir)
        for p in proteins:
            for pdb in HEADER_IDS[p.name]["pdb"]:
                for acc in linked.get(pdb, []):
                    if acc not in candidates[p.name]:
                        candidates[p.name].append(acc)

    if rcsb_hits is not None and not rcsb_hits.empty:
        exact = rcsb_hits[rcsb_hits["protein_id"].isin(names) & rcsb_hits["exact_alignment"]]
        if not exact.empty:
            try:
                linked = rcsb_entity_uniprot(session, exact["polymer_entity"].str.upper().tolist())
            except requests.RequestException as err:
                log.warning("UniProt IDs of PDB hits could not be read: %s", err)
                linked = {}
            sifts = sifts_many(session, [e.split("_")[0] for e in exact["polymer_entity"]], cache_dir)
            for _, row in exact.iterrows():
                entry, entity = row["polymer_entity"].upper().split("_")[0], row["polymer_entity"].split("_")[-1]
                accs = list(linked.get(row["polymer_entity"].upper(), []))
                accs += [a for a, entities in sifts.get(entry, {}).items() if entity in entities and a not in accs]
                for acc in accs:
                    if acc not in candidates[row["protein_id"]]:
                        candidates[row["protein_id"]].append(acc)
    return candidates


AFDB_KIND_ORDER = {"exact": 0, "signal peptide": 1, "extra residues": 2}


def run_afdb_tier(session, proteins, args, cache_dir, struct_dir, tmp_dir, rcsb_hits=None):
    """
    The mature (cleaved) sequence must occur 100 % identical, as one continuous
    stretch, in the AlphaFold DB model. Models that also contain the signal
    peptide or other extra residues are accepted and labelled. pLDDT is averaged
    over the mature part only.
    """
    candidates = collect_uniprot_candidates(session, proteins, rcsb_hits, cache_dir)
    results, progress = {}, Progress()

    def afdb_one(protein):
        hit_rows = []
        log.info("[AFDB %d/%d] %s", progress.next(), len(proteins), protein.name)
        models, errors = {}, []
        for label, seq in (("mature sequence", protein.sequence), ("full sequence", protein.full_sequence)):
            if label == "full sequence" and seq == protein.sequence:
                continue
            try:
                found = cached_json(cache_dir / f"{sequence_md5(seq)}_afdb.json",
                                    lambda: afdb_sequence_summary(session, seq))
            except requests.RequestException as err:
                errors.append(f"sequence lookup: {err}")
                continue
            for m in found:
                if m.get("model_url"):
                    models.setdefault(m["model_url"], (m["model_identifier"], f"exact {label} lookup"))
        for acc in candidates[protein.name][: args.max_afdb_accessions]:
            try:
                found = cached_json(cache_dir / f"afdb_prediction_{acc}.json",
                                    lambda: afdb_predictions(session, acc))
            except requests.RequestException as err:
                errors.append(f"{acc}: {err}")
                continue
            for m in found:
                models.setdefault(m["model_url"], (m["model_identifier"], f"UniProt {acc}"))
        time.sleep(args.delay)

        best = None
        for url, (model_id, found_by) in models.items():
            pdb_url = re.sub(r"\.(b?cif)$", ".pdb", url)
            local = tmp_dir / pdb_url.rsplit("/", 1)[-1]
            try:
                download(session, pdb_url, local)
            except requests.RequestException as err:
                errors.append(f"{model_id} download: {err}")
                continue
            residues = model_residues(local)
            model_seq = "".join(aa for aa, _ in residues)
            start = model_seq.find(protein.sequence)
            row = {"protein_id": protein.name, "model_identifier": model_id, "found_by": found_by,
                   "model_url": pdb_url, "model_length": len(model_seq), "mature_length": protein.length,
                   "mature_in_model": "", "extra_n_terminal": None, "extra_c_terminal": None,
                   "mature_mean_pLDDT": None, "model_mean_pLDDT": None, "kind": "", "decision": ""}
            if residues:
                row["model_mean_pLDDT"] = round(sum(b for _, b in residues) / len(residues), 2)
            if start < 0:
                row["decision"] = "rejected: mature sequence not found 100 % identical in the model"
                hit_rows.append(row)
                continue
            end = start + protein.length
            core = [b for _, b in residues[start:end]]
            row.update(mature_in_model=f"{start + 1}-{end}", extra_n_terminal=start,
                       extra_c_terminal=len(model_seq) - end,
                       mature_mean_pLDDT=round(sum(core) / len(core), 2))
            if start == 0 and end == len(model_seq):
                row["kind"] = "exact"
            elif (protein.sp_end and start == protein.sp_end and end == len(model_seq)
                  and model_seq[:start] == protein.full_sequence[: protein.sp_end]):
                row["kind"] = "signal peptide"
            else:
                row["kind"] = "extra residues"
            if row["mature_mean_pLDDT"] < args.min_plddt:
                row["decision"] = f"rejected: mean pLDDT of mature part {row['mature_mean_pLDDT']} < {args.min_plddt}"
            else:
                row["decision"] = "accepted"
                rank = (AFDB_KIND_ORDER[row["kind"]], -row["mature_mean_pLDDT"])
                if best is None or rank < best[0]:
                    best = (rank, row, local)
            hit_rows.append(row)

        if best is None:
            checked = [r for r in hit_rows if r["protein_id"] == protein.name]
            if errors and not checked:
                LOOKUP_ERRORS[protein.name] = "AFDB lookup failed: " + "; ".join(errors)
            elif checked:
                AFDB_REJECTION_NOTES[protein.name] = "AFDB rejected, " + "; ".join(
                    f"{r['model_identifier']}: {r['decision'].replace('rejected: ', '')}" for r in checked)
                log.info("%s: %s", protein.name, AFDB_REJECTION_NOTES[protein.name])
            return hit_rows
        _, row, local = best
        dest = struct_dir / f"{protein.name}__AFDB_{row['model_identifier']}.pdb"
        shutil.copyfile(local, dest)
        if row["kind"] == "exact":
            status, note = "Accepted", ""
        elif row["kind"] == "signal peptide":
            status = "Accepted (model includes signal peptide)"
            note = (f"model residues 1-{row['extra_n_terminal']} = signal peptide; "
                    f"mature protein = model residues {row['mature_in_model']}")
        else:
            status = "Accepted (model includes extra residues)"
            note = (f"model has {row['extra_n_terminal']} extra N-terminal and "
                    f"{row['extra_c_terminal']} extra C-terminal residues; "
                    f"mature protein = model residues {row['mature_in_model']}")
        if row["kind"] != "exact":
            note += f"; pLDDT mature part {row['mature_mean_pLDDT']}, whole model {row['model_mean_pLDDT']}"
            log.info("%s: %s %s, %s", protein.name, row["model_identifier"], status.lower(), note)
        results[protein.name] = {
            "source": "AlphaFold-DB",
            "structure_id": row["model_identifier"],
            "structure_file": dest.name,
            "identity": 1.0,
            "query_coverage": 1.0,
            "mean_pLDDT": row["mature_mean_pLDDT"],
            "status": status,
            "note": note,
        }
        return hit_rows

    hit_rows = [row for rows in parallel_map(afdb_one, proteins) for row in rows]
    return results, pd.DataFrame(hit_rows)


# --------------------------------------------------------------------------- #
# Tier 3: ColabFold
# --------------------------------------------------------------------------- #
def write_fasta(proteins, path: Path):
    with path.open("w") as handle:
        for protein in proteins:
            handle.write(f">{protein.name}\n")
            for i in range(0, protein.length, 60):
                handle.write(protein.sequence[i : i + 60] + "\n")


def run_colabfold(binary: str, fasta: Path, outdir: Path, extra_args: str):
    if shutil.which(binary) is None:
        raise FileNotFoundError(f"'{binary}' not found on PATH")
    cmd = [binary, str(fasta), str(outdir)] + shlex.split(extra_args)
    log.info("Running: %s", " ".join(cmd))
    subprocess.run(cmd, check=True)


def collect_colabfold_results(proteins, cf_dir: Path, struct_dir: Path, low_confidence: float):
    """
    Read ColabFold models from `cf_dir`. This can be a plain colabfold_batch output folder or
    a run folder of run_pipeline.sh / run_local_colabfold.sh, which has the relaxed models in
    predicted_relaxed_structures/ and everything else (scores, unrelaxed models) in colabfold_raw/.
    """
    folders = [d for d in (cf_dir / "predicted_relaxed_structures", cf_dir / "colabfold_raw", cf_dir)
               if d.is_dir()]

    def find(pattern):
        return [path for folder in folders for path in sorted(folder.glob(pattern))]

    results = {}
    for protein in proteins:
        candidates, jobname = [], protein.name
        for jobname in dict.fromkeys([protein.name, re.sub(r"[^A-Za-z0-9_-]", "_", protein.name)]):
            candidates = find(f"{jobname}_relaxed_rank_001*.pdb") or find(f"{jobname}_unrelaxed_rank_001*.pdb")
            if candidates:
                break
        if not candidates:
            continue
        model_path = candidates[0]
        model_sequence, mean_plddt, _ = structure_sequence_and_plddt(model_path)
        ptm = None
        scores = find(f"{jobname}_scores_rank_001*.json")
        if scores:
            ptm = json.loads(scores[0].read_text()).get("ptm")

        dest = struct_dir / f"{protein.name}__ColabFold_rank001.pdb"
        shutil.copyfile(model_path, dest)
        notes = []
        if model_sequence != protein.sequence:
            notes.append("WARNING: model sequence differs from query")
        low = mean_plddt is not None and mean_plddt < low_confidence
        if low:
            notes.append(f"mean pLDDT < {low_confidence}")
        results[protein.name] = {
            "source": "ColabFold",
            "structure_id": model_path.stem,
            "structure_file": dest.name,
            "mean_pLDDT": mean_plddt,
            "pTM": round(ptm, 3) if isinstance(ptm, (int, float)) else None,
            "status": "Accepted (low confidence)" if low else "Accepted",
            "note": "; ".join(notes),
        }
    return results



# --------------------------------------------------------------------------- #
# Reporting
# --------------------------------------------------------------------------- #
SUMMARY_COLUMNS = [
    "protein_id", "original_id", "description", "origin", "signal_peptide_removed",
    "full_length", "mature_length", "source", "structure_id", "chain", "structure_file",
    "identity", "query_coverage", "resolution_A", "method", "mean_pLDDT", "pTM",
    "extra_residues", "known_tags", "extra_residues_explained", "species_check",
    "n_qualifying_pdb_entries", "all_qualifying_pdb_entries", "status", "note",
]


def build_summary(proteins, origin_info, sp_info, *tier_results):
    rows = []
    for protein in proteins:
        sp = sp_info.get(protein.name, {})
        row = {
            "protein_id": protein.name,
            "original_id": protein.original_id,
            "description": protein.description,
            "origin": origin_info.get(protein.name, {}).get("origin", ""),
            "signal_peptide_removed": (f"{sp['signal_peptide']} ({sp['prediction']})" if sp.get("removed")
                                       else "not analysed (origin unknown)" if sp.get("not_analysed") else "no"),
            "full_length": len(protein.full_sequence),
            "mature_length": protein.length,
        }
        for results in tier_results:
            if protein.name in results:
                row.update(results[protein.name])
                break
        else:
            row["status"] = "No structure"
        rows.append(row)
    # object dtype so text can be written into columns that are empty so far
    return pd.DataFrame(rows).reindex(columns=SUMMARY_COLUMNS).astype(object)


def build_parser():
    p = argparse.ArgumentParser(
        description="Origin -> SignalP cleavage -> RCSB PDB -> AlphaFold DB -> ColabFold "
                    "structure cascade for a protein FASTA.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("fasta", type=Path, nargs="?", help="input protein FASTA (omit to be asked interactively)")
    p.add_argument("-i", "--interactive", action="store_true",
                   help="ask for every setting (the default when no arguments are given)")
    p.add_argument("-o", "--outdir", type=Path, default=Path("structure_cascade_out"))
    p.add_argument("--keep-stop", action="store_true",
                   help="do not strip a terminal '*' (the record is then rejected)")
    p.add_argument("--email", help="your email address; NCBI requires one for Entrez lookups")
    p.add_argument("-w", "--workers", type=int, default=4,
                   help="proteins processed at the same time (web lookups and downloads); 1 = one by one")
    p.add_argument("--ncbi-api-key", help="optional NCBI API key: allows 10 instead of 3 NCBI requests per second")
    p.add_argument("--no-uniparc", action="store_true",
                   help="do not use UniParc exact-sequence lookups (origin, PDB and AlphaFold DB candidates)")
    p.add_argument("--signalp-bin", default="signalp6", help="SignalP 6.0 executable")
    p.add_argument("--signalp-mode", default="fast", choices=["fast", "slow", "slow-sequential"])
    p.add_argument("--signalp-threads", type=int, help="CPU threads for SignalP (default: SignalP's own setting)")
    p.add_argument("--no-signalp", action="store_true",
                   help="skip origin and SignalP; search with the full sequences")
    p.add_argument("--evalue", type=float, default=1e-5, help="RCSB search E-value cutoff")
    p.add_argument("--max-resolution", type=float, default=2.5, help="max PDB resolution (A)")
    p.add_argument("--max-pdb-downloads", type=int, default=1,
                   help="complete PDB entries to keep per protein (best resolution first)")
    p.add_argument("--max-pdb-checks", type=int, default=10,
                   help="PDB files to download and check for unmodelled residues per protein "
                        "(best resolution first) before moving on to AlphaFold DB")
    p.add_argument("--min-plddt", type=float, default=75.0,
                   help="min mean pLDDT of the mature part of an AFDB model")
    p.add_argument("--max-afdb-accessions", type=int, default=10,
                   help="UniProt accessions per protein to check in AlphaFold DB")
    p.add_argument("--skip-rcsb", action="store_true")
    p.add_argument("--skip-afdb", action="store_true")
    p.add_argument("--run-colabfold", action="store_true", help="run colabfold_batch locally")
    p.add_argument("--colabfold-bin", default="colabfold_batch")
    p.add_argument("--colabfold-args", default="", help="extra arguments for colabfold_batch (quoted)")
    p.add_argument("--colabfold-dir", type=Path, help="existing ColabFold output folder to parse")
    p.add_argument("--colabfold-low-confidence", type=float, default=70.0,
                   help="flag ColabFold models below this mean pLDDT")
    p.add_argument("--delay", type=float, default=0.3, help="pause between API calls (s)")
    return p


def write_excel(path: Path, sheets: dict):
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for name, df in sheets.items():
            df = df if not df.empty else pd.DataFrame({"info": ["no rows"]})
            df.to_excel(writer, sheet_name=name[:31], index=False)
            sheet = writer.sheets[name[:31]]
            sheet.freeze_panes = "A2"
            for column in sheet.columns:
                width = max((len(str(c.value)) for c in column if c.value is not None), default=8)
                sheet.column_dimensions[column[0].column_letter].width = min(max(10, width + 2), 60)


def setup_logging(outdir: Path):
    log.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s  %(levelname)-7s  %(message)s", "%H:%M:%S")
    for handler in (logging.StreamHandler(sys.stdout), logging.FileHandler(outdir / "run.log")):
        handler.setFormatter(fmt)
        log.addHandler(handler)



# --------------------------------------------------------------------------- #
# Interactive mode
# --------------------------------------------------------------------------- #
def _ask(prompt: str, default=None) -> str:
    suffix = f" [{default}]" if default not in (None, "") else ""
    while True:
        answer = input(f"{prompt}{suffix}: ").strip().strip("'\"")
        if answer:
            return answer
        if default is not None:
            return str(default)
        print("  Please enter a value.")


def _ask_number(prompt: str, default, cast=float, minimum=None):
    while True:
        try:
            value = cast(_ask(prompt, default))
        except ValueError:
            print("  Please enter a number.")
            continue
        if minimum is not None and value < minimum:
            print(f"  Please enter a value >= {minimum}.")
            continue
        return value


def _ask_yes_no(prompt: str, default: bool) -> bool:
    while True:
        answer = _ask(f"{prompt} (y/n)", "y" if default else "n").lower()
        if answer in ("y", "yes", "n", "no"):
            return answer.startswith("y")
        print("  Please answer y or n.")


def _ask_choice(prompt: str, options: dict, default: str) -> str:
    print(prompt)
    for key, label in options.items():
        print(f"  {key}) {label}")
    while True:
        answer = _ask("Choose", default)
        if answer in options:
            return answer
        print(f"  Please choose one of: {', '.join(options)}")


def _ask_path(prompt: str, default=None, must_exist=True, directory=False) -> Path:
    while True:
        path = Path(_ask(prompt, default)).expanduser()
        if not must_exist:
            return path
        if directory and path.is_dir() or not directory and path.is_file():
            return path
        print(f"  Not found: {path}")



def interactive_args(parser):
    print("Structure cascade: origin -> SignalP -> RCSB PDB -> AlphaFold DB -> ColabFold")
    print("Press Enter to keep the value in [brackets]; Ctrl+C to quit.\n")
    fasta = _ask_path("Protein FASTA file")
    args = parser.parse_args([str(fasta)])
    args.outdir = _ask_path("Output folder", args.outdir, must_exist=False)

    print("\nSignal peptides are found with SignalP 6.0 and removed before the structure search.")
    if shutil.which(args.signalp_bin):
        print(f"SignalP found: {shutil.which(args.signalp_bin)}")
    else:
        print("SignalP 6.0 ('signalp6') was not found on PATH.")
        while True:
            answer = input("Path to signalp6 (leave blank to search with full sequences, "
                           "no signal peptide removal): ")
            answer = answer.strip().strip("'\"")
            if not answer:
                args.no_signalp = True
                break
            if shutil.which(str(Path(answer).expanduser())):
                args.signalp_bin = str(Path(answer).expanduser())
                break
            print(f"  Not found or not executable: {answer}")
    if not args.no_signalp:
        choice = _ask_choice("SignalP mode (must match the package you installed):", {
            "1": "fast", "2": "slow", "3": "slow-sequential"}, "1")
        args.signalp_mode = {"1": "fast", "2": "slow", "3": "slow-sequential"}[choice]
        print("\nThe origin of each protein (eukarya / other) is looked up at NCBI, UniProt and RCSB.")
        while True:
            args.email = _ask("Your email address (NCBI requires one)")
            if "@" in args.email:
                break
            print("  Please enter a valid email address.")

    print()
    args.workers = _ask_number(
        "Proteins processed at the same time (more = faster; 4-8 is reasonable)", args.workers, int, minimum=1)

    print()
    if not _ask_yes_no("Use the default thresholds (PDB <= 2.5 A, AFDB pLDDT >= 75)?", True):
        print("RCSB PDB")
        args.max_resolution = _ask_number("  Maximum resolution (A)", args.max_resolution, minimum=0)
        args.evalue = _ask_number("  Sequence search E-value cutoff", args.evalue, minimum=0)
        args.max_pdb_downloads = _ask_number("  Complete PDB entries to keep per protein",
                                             args.max_pdb_downloads, int, minimum=1)
        print("AlphaFold DB")
        args.min_plddt = _ask_number("  Minimum mean pLDDT of the mature part (0-100)",
                                     args.min_plddt, minimum=0)
        print("ColabFold")
        args.colabfold_low_confidence = _ask_number(
            "  Flag models with mean pLDDT below", args.colabfold_low_confidence, minimum=0)

    print()
    has_colabfold = shutil.which(args.colabfold_bin) is not None
    choice = _ask_choice("Proteins without a PDB or AlphaFold DB structure:", {
        "1": "Only write colabfold_input.fasta (run ColabFold later, e.g. on the HPC)",
        "2": "Run colabfold_batch here now" + ("" if has_colabfold else " (not found on PATH)"),
        "3": "Read results from an existing ColabFold output folder",
    }, "1")
    if choice == "2":
        if not has_colabfold:
            args.colabfold_bin = str(_ask_path("Path to colabfold_batch"))
        args.run_colabfold = True
        args.colabfold_args = input("Extra colabfold_batch arguments (blank for none): ").strip()
    elif choice == "3":
        args.colabfold_dir = _ask_path("ColabFold output folder", args.outdir / "colabfold",
                                       directory=True)
    print()
    if not _ask_yes_no("Start now?", True):
        sys.exit("Not started.")
    return args


def parse_args():
    parser = build_parser()
    if len(sys.argv) == 1 or sys.argv[1:] in (["-i"], ["--interactive"]):
        try:
            return interactive_args(parser)
        except (KeyboardInterrupt, EOFError):
            sys.exit("\nStopped.")
    args = parser.parse_args()
    if args.fasta is None:
        parser.error("the FASTA file is required (or run without arguments for interactive mode)")
    if args.interactive:
        parser.error("-i/--interactive cannot be combined with other arguments")
    if not args.no_signalp and not args.email:
        parser.error("--email is required for the origin step (NCBI asks every user for an email "
                     "address); use --no-signalp to skip origin and SignalP")
    return args


def main():
    global UNIPARC_ENABLED, WORKERS
    args = parse_args()
    UNIPARC_ENABLED = not args.no_uniparc
    WORKERS = max(1, args.workers)
    if args.ncbi_api_key:
        Entrez.api_key = args.ncbi_api_key
        ENTREZ_STATE["interval"] = 0.11  # NCBI allows 10 requests per second with an API key
    outdir = args.outdir
    struct_dir, cache_dir, tmp_dir = outdir / "structures", outdir / "cache", outdir / "tmp_downloads"
    for folder in (outdir, struct_dir, cache_dir, tmp_dir):
        folder.mkdir(parents=True, exist_ok=True)
    setup_logging(outdir)

    # Step 1: validation ----------------------------------------------------- #
    proteins, validation_df = validate_and_deduplicate(args.fasta, not args.keep_stop)
    counts = validation_df["status"].value_counts().to_dict() if not validation_df.empty else {}
    log.info("Workers: %d (proteins processed at the same time)", WORKERS)
    log.info("Records: %d | kept: %d | duplicates: %d | rejected: %d",
             len(validation_df), counts.get("kept", 0), counts.get("duplicate", 0), counts.get("rejected", 0))
    if not proteins:
        log.error("No valid sequences left after validation.")
        sys.exit(1)
    write_fasta(proteins, outdir / "clean_proteins.fasta")
    validation_df.to_csv(outdir / "validation_report.tsv", sep="\t", index=False)
    pd.DataFrame(
        [{"name": p.name, "original_id": p.original_id, "description": p.description} for p in proteins]
    ).to_csv(outdir / "id_mapping.tsv", sep="\t", index=False)
    for protein in proteins:
        HEADER_IDS[protein.name] = parse_header(protein.description)

    session = make_session()

    # Steps 2-4: origin, signal peptide cleavage, PDB and AlphaFold DB --------- #
    origin_info, sp_info = ORIGIN_INFO, {}
    rcsb_results, afdb_results, rcsb_tables, afdb_tables = {}, {}, [], []

    def search_structures(batch):
        if not args.skip_rcsb:
            results, hits = run_rcsb_tier(session, batch, args, cache_dir, struct_dir, tmp_dir)
            rcsb_results.update(results)
            rcsb_tables.append(hits)
        else:
            hits = pd.DataFrame()
        rest = [p for p in batch if p.name not in rcsb_results]
        if rest and not args.skip_afdb:
            results, table = run_afdb_tier(session, rest, args, cache_dir, struct_dir, tmp_dir, hits)
            afdb_results.update(results)
            afdb_tables.append(table)

    if args.no_signalp:
        log.warning("SignalP skipped: signal peptides are NOT removed; full sequences are searched")
    elif shutil.which(args.signalp_bin) is None:
        log.error("SignalP ('%s') not found. Install it, pass --signalp-bin, or use --no-signalp.",
                  args.signalp_bin)
        sys.exit(1)
    else:
        resolver = OriginResolver(session, args.email, cache_dir)
        log.info("Looking up the origin of %d proteins (%d workers) ...", len(proteins), WORKERS)
        header_results = parallel_map(resolver.resolve_header, proteins)
        for n, (protein, result) in enumerate(zip(proteins, header_results), start=1):
            if not result["origin"]:
                result = {**result, "origin": "unknown"}
            origin_info[protein.name] = result
            source = f" ({result['origin_source']}: {result['organism']})" if result["origin_source"] else ""
            log.info("[origin %d/%d] %s: %s%s", n, len(proteins), protein.name, result["origin"], source)
            if result["origin"] == "unknown":
                log.info("    %s", result["detail"] or "no UniProt/NCBI/PDB ID or species name found in header")
        counts = Counter(r["origin"] for r in origin_info.values())
        log.info("Origin: %d eukarya, %d other, %d unknown (not suitable for SignalP analysis)",
                 counts.get("eukarya", 0), counts.get("other", 0), counts.get("unknown", 0))
        sp_info = predict_and_cleave(proteins, origin_info, args, outdir / "signalp")
        write_excel(outdir / "signalp_results.xlsx",
                    {"signalp": signalp_table(proteins, origin_info, sp_info), "notes": SIGNALP_NOTES})
        log.info("SignalP results written to %s", outdir / "signalp_results.xlsx")
        cleaved_path = outdir / f"{args.fasta.stem}_signal_sequence_cleaved.fasta"
        write_cleaved_fasta(proteins, sp_info, cleaved_path)
        log.info("Mature sequences written to %s", cleaved_path)
    search_structures(proteins)

    rcsb_hits = pd.concat(rcsb_tables, ignore_index=True) if rcsb_tables else pd.DataFrame()
    afdb_hits = pd.concat(afdb_tables, ignore_index=True) if afdb_tables else pd.DataFrame()
    log.info("RCSB PDB: %d / %d proteins resolved", len(rcsb_results), len(proteins))
    remaining = [p for p in proteins if p.name not in rcsb_results]
    log.info("AlphaFold DB: %d / %d remaining proteins resolved", len(afdb_results), len(remaining))

    # Tier 3 ------------------------------------------------------------------ #
    failed = [p for p in remaining if p.name in LOOKUP_ERRORS and p.name not in afdb_results]
    if failed:
        log.warning("%d proteins had failed lookups and are held back from ColabFold; "
                    "re-run the script (successful lookups are cached)", len(failed))
    remaining = [p for p in remaining if p.name not in afdb_results and p.name not in LOOKUP_ERRORS]
    colabfold_results = {}
    if remaining:
        cf_fasta = outdir / "colabfold_input.fasta"
        write_fasta(remaining, cf_fasta)
        cf_dir = args.colabfold_dir
        if cf_dir is None and args.run_colabfold:
            cf_dir = outdir / "colabfold"
            cf_dir.mkdir(exist_ok=True)
            run_colabfold(args.colabfold_bin, cf_fasta, cf_dir, args.colabfold_args)
        if cf_dir is not None:
            colabfold_results = collect_colabfold_results(
                remaining, cf_dir, struct_dir, args.colabfold_low_confidence
            )
        log.info("ColabFold: %d / %d proteins have a model", len(colabfold_results), len(remaining))
        missing = [p.name for p in remaining if p.name not in colabfold_results]
        if missing:
            log.info("%d proteins still need prediction -> %s", len(missing), cf_fasta)
    else:
        (outdir / "colabfold_input.fasta").unlink(missing_ok=True)

    # Report ------------------------------------------------------------------ #
    summary = build_summary(proteins, origin_info, sp_info, rcsb_results, afdb_results, colabfold_results)
    pending = set(p.name for p in remaining) - set(colabfold_results)
    summary.loc[summary["protein_id"].isin(pending), "status"] = "Pending ColabFold"
    for protein_id in [p.name for p in failed]:
        mask = summary["protein_id"] == protein_id
        summary.loc[mask, "status"] = "Lookup failed - re-run"
        summary.loc[mask, "note"] = LOOKUP_ERRORS[protein_id]
    for protein_id, note in list(PDB_REJECTION_NOTES.items()) + list(AFDB_REJECTION_NOTES.items()):
        mask = summary["protein_id"] == protein_id
        existing = summary.loc[mask, "note"].fillna("").astype(str)
        summary.loc[mask, "note"] = [f"{e}; {note}" if e else note for e in existing]

    by_name = {p.name: p for p in proteins}
    origin_df = pd.DataFrame(
        [{"protein_id": name, **info, "header_ids": "; ".join(
            f"{k}={','.join(v) if isinstance(v, list) else v}"
            for k, v in HEADER_IDS[name].items() if v)} for name, info in origin_info.items()]
    )
    unsuitable_df = pd.DataFrame(
        [{"protein_id": name, "original_id": by_name[name].original_id,
          "reason": "origin (eukarya / other) could not be determined",
          "lookups_tried": origin_info.get(name, {}).get("detail", ""),
          "action": "SignalP not run; full sequence used for the structure search"}
         for name, entry in sp_info.items() if entry.get("not_analysed")]
    )
    sp_df = signalp_table(proteins, origin_info, sp_info) if sp_info else pd.DataFrame()
    uniparc_rows = []
    for protein in proteins:
        for label, entry in uniparc_for_protein(session, protein, cache_dir):
            row = {"protein_id": protein.name, "sequence": label, "upi": entry.get("upi") or "not in UniParc",
                   "looked_up_via": entry.get("via", "")}
            for kind, column in (("uniprot", "UniProtKB"), ("pdb", "PDB"), ("refseq", "RefSeq"), ("embl", "EMBL")):
                ids = uniparc_ids([(label, entry)], kind)
                row[f"n_{column}"] = len(ids)
                row[column] = ", ".join(ids[:25]) + (" ..." if len(ids) > 25 else "")
            row["organisms"] = "; ".join(dict.fromkeys(x["organism"] for x in entry.get("xrefs") or []
                                                       if x["organism"]))[:500]
            uniparc_rows.append(row)
    parameters = pd.DataFrame(
        [{"parameter": k, "value": str(v)} for k, v in vars(args).items() if k not in ("email", "ncbi_api_key")]
        + [{"parameter": "run_date", "value": datetime.now().isoformat(timespec="seconds")},
           {"parameter": "input_records", "value": len(validation_df)},
           {"parameter": "kept_sequences", "value": len(proteins)},
           {"parameter": "signal_peptide_types_removed", "value": "Sec/SPI, Tat/SPI only"}]
    )
    write_excel(
        outdir / "final_report.xlsx",
        {
            "structure_summary": summary,
            "origin": origin_df,
            "signal_peptides": sp_df,
            "not_suitable_for_signalp": unsuitable_df,
            "uniparc": pd.DataFrame(uniparc_rows),
            "validation_log": validation_df,
            "rcsb_hits_all": rcsb_hits,
            "afdb_hits_all": afdb_hits,
            "run_parameters": parameters,
        },
    )
    with tarfile.open(outdir / "structures.tar.gz", "w:gz") as archive:
        archive.add(struct_dir, arcname="structures")

    if not unsuitable_df.empty:
        log.warning("Not suitable for SignalP analysis (origin unknown, full sequence kept): %s",
                    ", ".join(unsuitable_df["protein_id"]))
    log.info("Status counts: %s", summary["status"].value_counts().to_dict())
    log.info("Report written to %s", outdir / "final_report.xlsx")


def run_with_ctrl_c(func):
    """
    Run `func` in a worker thread while the main thread only waits for Ctrl+C.
    On Windows, Ctrl+C is otherwise ignored while Python waits for a thread or a
    network reply, so the script could not be stopped during downloads.
    Cache files are written atomically, so stopping at any point is safe.
    """
    outcome = []

    def target():
        try:
            func()
        except BaseException as err:  # re-raised in the main thread (incl. SystemExit)
            outcome.append(err)

    worker = threading.Thread(target=target, name="pipeline", daemon=True)
    worker.start()
    try:
        while worker.is_alive():
            worker.join(timeout=0.5)
    except KeyboardInterrupt:
        print("\nStopped by user (Ctrl+C). Finished lookups and downloads are cached;\n"
              "run again with the same output folder to continue where it stopped.", flush=True)
        logging.shutdown()
        os._exit(130)
    if outcome:
        raise outcome[0]


if __name__ == "__main__":
    run_with_ctrl_c(main)
