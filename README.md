# INFO-H417 — Population Genomics Project (2026-2027)

A PostgreSQL extension plus dataset for population genomics analysis. The project
implements custom on-disk data types (`genomic_region`, `dna`, `genotype`),
parallel-safe aggregates (`reference`, `genetic_distance`), and a GIN operator
class for anchored pattern matching (`genotype @> genotype`), then runs five
analytical queries over real-ish sequencing data for three canid species.

## Repository layout

```
INFO-H417 Database System Architecture 2026-2027/
├── README.md                # this file
├── genomics-ext/            # PostgreSQL C extension (PGXS)
│   ├── README.md            # extension-specific build & usage guide
│   ├── Makefile             # PGXS build: make / sudo make install
│   ├── genomics.c           # all C implementations
│   ├── genomics--1.0.sql    # installation script (types, functions, operators,
│   │                        # aggregates, GIN opclass)
│   ├── genomics.control     # extension metadata
│   ├── fill.sql             # populates typed tables from the raw dataset
│   ├── tests.sql            # unit tests, speed test, five queries w/ EXPLAIN
│   └── report.sql           # five queries with abridged plans & explanations
└── genomics-dataset/        # population genomics dataset (plain text, no extension needed)
    ├── README.txt           # dataset loading instructions & species/chromosome sizes
    ├── schema.sql           # raw tables (species, individual, raw_seq)
    ├── load.sql             # \copy commands to load the CSV/TSV files
    ├── tables.sql           # typed tables (individual_seq, reference_seq,
    │                        # individual_genotype) — run after CREATE EXTENSION
    ├── check.sql            # 22 self-checks for the extension
    ├── species.csv          # wolf, fox, jackal + chromosome regions
    ├── individual.csv       # 540 individuals (id, species, group)
    └── raw_seq.tsv          # ~82 MB: one row per copy of each chromosome
```

## What it does

Three custom PostgreSQL types:

| Type | What it stores | On-disk size |
|------|----------------|--------------|
| `genomic_region` | `chrom:start-end` (three `int32`s) | 16 bytes varlena |
| `dna` | region + 2 bits/base (A/C/G/T) + 1 N bitmap bit/base | ~0.625 byte/base |
| `genotype` | run-length encoded `(length << 2 \| value)` `int32`s | runs only, never expanded text |

Two parallel-safe aggregates:

- `reference(dna)` — majority-letter consensus per chromosome (ties resolved deterministically).
- `genetic_distance(genotype, genotype)` — fraction of differing positions over positions known in both.

One GIN operator class:

- `genotype_gin_ops` for `genotype @> genotype`, an anchored pattern match where `?` matches anything and only positions with value 1 or 2 are indexed.

Five project queries (Q1–Q5): carrier detection with/without GIN index, closest relatives, parallel consensus aggregation, missing-data profiling, and compression measurement.

## Quick start

Build and install the extension (must run `make` from `genomics-ext/`):

```sh
cd genomics-ext
make
sudo make install            # writes to root-owned PostgreSQL dirs
sudo systemctl restart postgresql
```

Verify the library loads:

```sh
psql -d <db> -c "SELECT dna('2:1-7', 'GATTACA');"
```

Load the dataset and typed tables (run from `genomics-dataset/`):

```sh
psql -d <db> -f schema.sql -f load.sql
psql -d <db> -c 'CREATE EXTENSION genomics;'
psql -d <db> -f tables.sql
psql -d <db> -f ../genomics-ext/fill.sql
```

Run the checks, tests and report:

```sh
psql -d postgres -v ext=genomics -f genomics-dataset/check.sql   # 22/22 PASS
psql -d <db> -f genomics-ext/tests.sql                            # unit tests + plans
psql -d <db> -f genomics-ext/report.sql                           # Q1–Q5 + snippets
```

`pg_config` must be on `PATH`, or use `make PG_CONFIG=/path/to/pg_config`. See
`genomics-ext/README.md` for the extension-specific guide and
`genomics-dataset/README.txt` for dataset details (species, chromosome sizes,
individual groups).

## Measured highlights

(PostgreSQL 18, warm cache, supplied dataset)

- Q1: seq scan 1.79 ms / 281 buffers vs GIN bitmap scan 0.085 ms / 18 buffers.
- Q2: three closest wolves 7, 26, 55 (all group 1); 9.05 ms.
- Q3: serial 117.9 ms vs partial/final parallel aggregation 51.4 ms; identical results.
- Q4: wolves 40–44 (group 1) have ~5.5% unknown calls, ~4–5× the species average.
- Q5: DNA ~2.7× smaller than text; genotypes 18–30× smaller than text.

## Author

TADMON-YAYA Franklin Lenny — 000642958# INFO-H417-Database-System-Architecture-2026-2027
