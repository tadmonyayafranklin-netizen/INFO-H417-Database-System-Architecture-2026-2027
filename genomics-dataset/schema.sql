-- The raw data, as plain text: needs no extension, load it on day one.
-- psql -d <db> -f schema.sql -f load.sql   (run from this folder)
-- chromosomes[i] is the region of chromosome i of the species, e.g. '2:1-30000'.
CREATE TABLE species (
  id          smallint PRIMARY KEY,
  name        text NOT NULL,
  chromosomes text[] NOT NULL
);
CREATE TABLE individual (
  id      int PRIMARY KEY,
  species smallint NOT NULL REFERENCES species,
  grp     smallint NOT NULL        -- group 1 or 2 within the species
);
-- The letters as read, one row per copy of each chromosome.
CREATE TABLE raw_seq (
  ind_id  int NOT NULL REFERENCES individual,
  copy    smallint NOT NULL CHECK (copy IN (1, 2)),
  chrom   smallint NOT NULL,
  letters text NOT NULL
);
