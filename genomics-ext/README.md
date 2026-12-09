# genomics -- population genomics PostgreSQL extension (INFO-H417)

Three custom types (`genomic_region`, `dna`, `genotype`), two parallel-safe
aggregates (`reference`, `genetic_distance`), a GIN operator class for the
anchored pattern match `genotype @> genotype`, and the five project queries.

## Files

| File | Purpose |
| --- | --- |
| `genomics.c` | all C implementations (I/O, functions, operators, aggregates, GIN support, hash support) |
| `genomics--1.0.sql` | type/function/operator/aggregate/opclass installation script |
| `genomics.control` | extension metadata |
| `Makefile` | PGXS build; `make` + `sudo make install` |
| `fill.sql` | populates `individual_seq`, `reference_seq`, `individual_genotype` |
| `tests.sql` | unit tests, speed test, five queries with `EXPLAIN (ANALYZE, BUFFERS)` |
| `report.sql` | five queries with abridged measured plans, result snippets and explanations |

## Build and install

The `Makefile` lives in `genomics-ext/` — run `make` from inside that
directory, not from the project root.

```sh
cd genomics-ext
make
sudo make install        # install writes to /usr/lib/postgresql/<ver>/lib and
                         # /usr/share/postgresql/<ver>/extension, which are
                         # root-owned; plain `make install` fails with
                         # "cannot remove ... Operation not permitted"
sudo systemctl restart postgresql   # required so the server loads the new .so
```

After a successful install, verify the library is loaded:

```sh
psql -d <db> -c "SELECT dna('2:1-7', 'GATTACA');" #<db = genomics_test>
```

If `pg_config` is not on `PATH`, use `make PG_CONFIG=/path/to/pg_config`.

## Load and fill (from the supplied dataset directory)

```sh
cd ../genomics-dataset
psql -d <db> -f schema.sql -f load.sql  
psql -d <db> -c 'CREATE EXTENSION genomics;' #<db = genomics_test>
psql -d <db> -f tables.sql                 # typed tables #<db = genomics_test>
psql -d <db> -f ../genomics-ext/fill.sql   # typed values + expression statistics + ANALYZE #<db = genomics_test>
```

`fill.sql` creates expression statistics on `chrom(region(seq))`; without them
the planner overestimates the number of groups and refuses a partial aggregate
in Q3.

## Verify

```sh
psql -d postgres -v ext=genomics -f ../genomics-dataset/check.sql   # 22/22 checks PASS
psql -d <db> -f ../genomics-ext/tests.sql                          # unit tests + plans
psql -d <db> -f ../genomics-ext/report.sql                         # queries + result snippets
```

The three intentional errors in `tests.sql` (invalid region, wrong DNA length,
out-of-range `substr`) are negative tests and are expected.

## Design in one paragraph

`genomic_region` is three `int32`s in a varlena (16 bytes). `dna` keeps the
region plus 2 bits per A/C/G/T and one N bitmap bit per position (about
0.625 byte/base), so `length()` reads a header field and `substr()` only
decodes the requested slice; a 5,000,000-letter value takes ~21 kB and its
`length()` is ~0.4 ms versus ~18 ms for `length(v::text)`. `genotype` is
run-length encoded as `(length << 2 | value)` `int32`s; all functions walk runs,
never the expanded text. The GIN opclass indexes `(chrom, pos, value)` for all
positions with value 1 or 2, uses `GIN_SEARCH_MODE_ALL` when a pattern has no
positive constraints (0/?-only patterns cannot miss rows), and always rechecks
in the heap. `contsel`/`contjoinsel` give the planner a realistic selectivity
for `@>`. Aggregate states are C structs allocated in the aggregate memory
context, with combine/serialize/deserialize functions declared PARALLEL SAFE.

## Measured highlights (PostgreSQL 18, warm cache, supplied dataset)

* Q1: sequential scan 1.79 ms / 281 buffers vs GIN bitmap scan 0.085 ms / 18 buffers.
* Q2: three closest wolves 7, 26, 55 (all group 1); 9.05 ms.
* Q3: serial 117.9 ms vs partial/final parallel aggregation 51.4 ms; identical results.
* Q4: wolves 40-44 (group 1) have ~5.5% unknown calls, ~4-5x the species average.
* Q5: DNA ~2.7x smaller than text; genotypes 18-30x smaller than text.

Member(s): TADMON-YAYA Franklin Lenny - 000642958
