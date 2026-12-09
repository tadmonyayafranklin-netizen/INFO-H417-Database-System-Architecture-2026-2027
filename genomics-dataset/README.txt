Population genomics project, INFOH417 2026-2027: dataset

1. Load the raw data (plain text, no extension needed):  psql -d <db> -f schema.sql -f load.sql
2. After CREATE EXTENSION of your extension:            psql -d <db> -f tables.sql
3. Fill individual_seq, reference_seq and individual_genotype (see the handout).

species 1 (wolf): 300 individuals (ids 1-300, 2 groups), chromosomes 1 (40,000), 2 (30,000), 3 (20,000)
species 2 (fox): 120 individuals (ids 301-420, 2 groups), chromosomes 1 (50,000), 2 (30,000)
species 3 (jackal): 120 individuals (ids 421-540, 2 groups), chromosomes 1 (20,000), 2 (16,000), 3 (12,000), 4 (8,000)

raw_seq.tsv holds the letters of both copies of every chromosome (ind_id, copy, chrom, letters);
N = a letter that could not be read.

Going further (not required): the individuals are not independent. Each group is made of
several packs, and the packs of families over several generations. You can try to rebuild
them from the genotypes alone: clusters, relatives, family or population trees.
