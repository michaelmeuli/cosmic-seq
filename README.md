# cosmic-seq

Reference sequences for the mycobacterial Sanger assays of the lab: the primers documented in the lab handbooks
(`data/Arbeitshandbücher`) are run in silico on the GTDB species representatives of the family Mycobacteriaceae, and
each product is kept as a reference for the reads of that assay.

Five steps:

| Step | Script | Does | Output |
|---|---|---|---|
| 1 | `scripts/01_gtdb_mycobacteriaceae_genomes.sh` | GTDB r232 metadata -> all `f__Mycobacteriaceae` accessions -> NCBI `datasets`, **only genomes that are not on disk** | genomes in the shared `data/gtdb_genomes/Mycobacteriaceae/ncbi_dataset/data/`; lists in `output/cosmic-seq/results/gtdb232/` |
| 2 | `scripts/02_handbook_primers.py` | checks `primers.tsv` against the protocol files, lists other oligos of the mycobacterial protocols, runs every pair on H37Rv | `docs/PRIMERS.md`; `output/cosmic-seq/results/primers/` |
| 3 | `scripts/03_reference_amplicons.py` | in-silico PCR of every primer pair on every species representative | `output/cosmic-seq/results/references/` (`fasta/<amplicon>.fasta`, `amplicons.tsv`, `coverage.tsv`) |
| 4 | `scripts/04_ncbi_species_groups.py` | species groups (complexes): NCBI taxonomy plus the curated `species_groups.tsv`, one group per species | `output/cosmic-seq/results/species_groups/` (`species_groups.tsv`, `groups.tsv`, `raw/`) |
| 5 | `scripts/05_export_cosmic_files.py` | bundle for cosmic-files: the amplicon FASTAs of 3 and `species_groups.tsv` of 4 | `output/cosmic-seq/results/cosmic_files/` |

## Primers

[`docs/PRIMERS.md`](docs/PRIMERS.md) is the list (primers, primer pairs, protocol of each, product on H37Rv). It is written
by step 2 from two curated tables:

- `primers.tsv`: one row per primer (name, target, scope, direction, sequence, role, protocol, protocol file);
- `amplicons.tsv`: one row per primer pair (forward, reverse, product length of the protocol, use, sequencing primers).

The tables were written by reading the protocols; the notation differs too much between them to parse blindly. Step 2
fails if a sequence of `primers.tsv` is not in the text of its protocol file, so the tables cannot drift from the
handbook unnoticed. Scope: assays on mycobacteria that end in Sanger sequencing (chapters 32.433xx, 32.435xx, 32.436xx of
the molecular handbook, and the research protocols kept outside it, labelled `NZM <n>`). Probes, real-time PCR and
fragment-length assays are listed in `docs/PRIMERS.md` but give no reference.

To add an assay: add its rows to both tables, run step 2, then step 3.

## Genomes

Step 1 follows `immensekansasii/scripts/01_gtdb_mycobacteria_genomes.sh` and fills the same directory, so the 18,613
genomes downloaded for the kansasii project are reused. A genome counts as present when its directory holds a non-empty
`*_genomic.fna`. Accessions that NCBI no longer delivers are written to `unavailable_accessions.txt` and not requested
again (`--retry-unavailable` asks once more; `--dry-run` only reports). Step 3 uses the GTDB species representatives
(`gtdb_representative == t`): 1,812 genomes, one per species. Taxa that GTDB merges into another species are added by hand in
`extra_genomes.tsv` (accession, label, reason; the label is written as species): the type strains of *M. abscessus*
subsp. *bolletii* and subsp. *massiliense* (GTDB r232 has one *M. abscessus*, represented by ATCC 19977 = subsp.
*abscessus*).

The GTDB family Mycobacteriaceae is wider than the genus: 850 of the representatives are *Mycobacterium* (which in GTDB
includes *Mycobacteroides*, *Mycolicibacterium* and the other split genera); the rest are *Corynebacterium*, *Nocardia*,
*Gordonia*, *Rhodococcus* and relatives. `coverage.tsv` counts products for the genus and for the family.

## Reference sequences

A product is reported when both primers match with at most 3 substitutions each (IUPAC codes of the primer honoured,
no gaps) and it is at most 3 kb long. Per genome and pair only the products with the fewest mismatches are kept: weaker
ones are other loci (the hsp65 primers also hit the groEL1 paralog with 3 + 3 mismatches). Identical copies of a genome
are merged (`copies`). The sequence runs from the forward to the reverse primer and holds the genome's own bases under
the primers, not the primer sequence. The mismatches of each record are in the FASTA header and in `amplicons.tsv`;
filter on them when a strict reference set is needed.

**Homology fallback.** Genomes outside a primer's scope often fail that rule but are amplified in the lab anyway, and
their reads then find no reference. For example, *Corynebacterium durum* has 4 substitutions under Mbak259r and a 2-nt
indel under Mbak264r, so its Mbak14 reads matched NCBI's *C. durum* 16S but nothing from GTDB. Amplicons with
`fallback=homology` in `amplicons.tsv` (the 16S species-identification pairs: Mbak283f/264r, Mbak283f/259r,
IMMF/IMMR2, Bact1098s/1525a) give such a genome the region homologous to the H37Rv product instead
(`cosmic_seq/homology.py`). The steps:

- **Seeds:** exact 16-mers of the H37Rv product.
- **Anchors:** each primer plus 20 inner bases is aligned with gaps; the primer may carry at most half its length in
  edits.
- **Region check:** the region must be within ±25 % of the H37Rv length and ≥ 70 % identical to it.

These records carry `method=homology` in the FASTA header and in `amplicons.tsv`; their mismatches count primer edits,
gaps included. `coverage.tsv` counts them in `with_product_homology`. They are not primer-validated: drop them for a
strict set. Pairs with paralogs (hsp65) or exact resistance loci have no fallback.

## Species groups

Step 4 asks the NCBI Datasets taxonomy API for every `SPECIES_GROUP` / `SPECIES_SUBGROUP` below Mycobacteriaceae (taxid
1762; found, not listed by hand) and for the species of each (`filtered_subtree?rank_limits=SPECIES`). In November 2026
these are the M. tuberculosis complex, the M. avium complex, the M. simiae complex and the M. ulcerans group; NCBI has no
kansasii, abscessus, fortuitum or terrae complex. NCBI "species" include placeholders (`Mycobacterium sp. ...`, `cf.`,
quoted isolate names, mostly without assemblies); they are counted in `groups.tsv` but left out of `species_groups.tsv`.

NCBI has demoted several former species to subspecies (*M. intracellulare* subsp. *chimaera* / *yongonense*,
*M. avium* subsp. *paratuberculosis*, *M. abscessus* subsp. *massiliense* / *bolletii*, ...), and old deflines still use
the species names. So for every formal species with children, step 4 also fetches its subspecies
(`rank_limits=SUBSPECIES`, answers in `raw/species/`) and lists each "G e subsp. s" as species "G s" of the same group
(`ncbi_name` keeps the subspecies name), unless a species of that name exists.

The curated `species_groups.tsv` of the repo (`group, label, species, taxid, note`) gives each group its display label
and adds what the NCBI groups lack:

- a row with only `group` and `label` sets the label of an NCBI group;
- a row with a `taxid` makes an NCBI taxon of another rank a group, its species collected like those of a species group
  (source `ncbi`). The M. chelonae-abscessus complex has no NCBI group node, but it is the NCBI genus *Mycobacteroides*
  (taxid 670516: abscessus, chelonae, franklinii, immunogenum, salmoniphilum, saopaulense, stephanolepidis,
  `[Mycobacterium] fukienense`, `[Mycobacterium] runyonii`). Genera *Corynebacterium* (taxid 1716) and *Nocardia*
  (taxid 1817), both outside the NCBI family, are groups the same way, labelled just "Corynebacterium" / "Nocardia", so
  16S calls name only the genus. NCBI subgenus "Mycobacterium (subgen. Mycolicibacterium)" (taxid 1866885, NCBI common
  name "Mycobacterium fortuitum complex") is labelled "M. fortuitum complex": all its species, smegmatis, phlei,
  vaccae, mucogenicum etc. included. The script checks that the NCBI name of the taxid equals
  `group`;
- a row with a `species` adds it by hand: the M. kansasii complex (not in NCBI). A curated species that is also in an
  NCBI group (subspecies names included) stops the script unless its note says `override`.

Species are written with the genus as GTDB has it: GTDB keeps one genus *Mycobacterium*, while NCBI uses the 2018
split genera (*Mycobacteroides*, *Mycolicibacterium*, *Mycolicibacter*, *Mycolicibacillus*) and some deflines write
`[Mycobacterium] chelonae`. `cosmic_seq/names.py` maps these to *Mycobacterium* (curated and NCBI names alike, so a
species cannot appear twice under two genera); cosmic-files matches hits the same way.

The output `species_groups.tsv` (`group, label, species, source, group_taxid, species_taxid, ncbi_assemblies,
ncbi_name`; `ncbi_name` is the NCBI spelling where it differs) holds
one row per formal species and one group per species: a lookup "species name -> group" for cosmic-files, which names a
16S call by its group because 16S does not separate the members of a complex. GTDB is not used: it has no rank for
complexes. The script needs network (about 5 requests, about 20 s) and no cluster data, so it also runs on Windows;
`--from-raw` parses the saved answers in `raw/` again. Without bash or the manifest script it skips `MANIFEST.txt`.

## Export for cosmic-files

cosmic-files embeds the references at compile time from its `res/sequences/references/`. Step 5 writes exactly that
directory, flat: `<amplicon>.fasta`, `species_groups.tsv`, `MANIFEST.txt`; FASTA files that step 3 no longer writes are
removed. It checks the FASTA headers and that no species is in two groups. On the desktop, cosmic-files copies the
bundle with `python scripts/sync_cosmic_seq.py --remote <host>:<results>/cosmic_files` (scp) or `--from <dir>`.
Step 5 needs no genome data and also runs on Windows (`--results <copy of results>`).

## Layout

```
cosmic_seq/       handbook.py (text of .docx / .doc), insilico.py (primer search, products), tables.py, kansasii_paths.py (vendored)
scripts/          01_gtdb_mycobacteriaceae_genomes.sh, 02_handbook_primers.py, 03_reference_amplicons.py, 04_ncbi_species_groups.py,
                  05_export_cosmic_files.py
primers.tsv  amplicons.tsv  species_groups.tsv   curated tables
docs/PRIMERS.md   generated
submit_references.sbatch     steps 2, 3 and 5
```

Paths are constants of `kansasii_paths` (`HANDBOOK_DIR`, `NCBI_DATASET`, `OUT_COSMIC`) and flags of the scripts.

## Run

```bash
conda env create -f environment.yml          # env_cosmic, once
conda activate env_cosmic
bash scripts/01_gtdb_mycobacteriaceae_genomes.sh [--dry-run]
python scripts/02_handbook_primers.py
sbatch submit_references.sbatch              # 02 + 03 + 05 on 16 cores; log in output/cosmic-seq/logs/
python scripts/03_reference_amplicons.py --accession GCF_000195955.2   # one genome, about 20 s
python scripts/04_ncbi_species_groups.py     # species groups, needs network
python scripts/05_export_cosmic_files.py     # bundle for cosmic-files (also run by the sbatch)
```

Step 3 keeps finished genomes in `per_genome.jsonl`; a rerun only processes new genomes, and everything is redone when a
primer, a pairing or a search limit changes. Type check: `~/data/conda/envs/env_typecheck/bin/mypy`.
