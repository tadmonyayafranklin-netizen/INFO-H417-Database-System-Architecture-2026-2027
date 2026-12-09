-- The tables you fill with your types. Run after CREATE EXTENSION (the types must exist).
-- The queries of the handout rely on these names.
-- Re-runnable: drop first so the script works on an already-loaded database.
DROP TABLE IF EXISTS individual_genotype, reference_seq, individual_seq CASCADE;
-- One row per copy of each chromosome: dna(chromosomes[chrom] of the species, letters).
CREATE TABLE individual_seq (
  ind_id int NOT NULL REFERENCES individual,
  copy   smallint NOT NULL CHECK (copy IN (1, 2)),
  seq    dna NOT NULL
);
-- One row per (species, chromosome).
CREATE TABLE reference_seq (
  species smallint NOT NULL REFERENCES species,
  seq     dna NOT NULL
);
-- One row per (individual, chromosome).
CREATE TABLE individual_genotype (
  ind_id int NOT NULL REFERENCES individual,
  gt     genotype NOT NULL
);
