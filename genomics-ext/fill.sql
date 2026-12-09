-- fill.sql : populate individual_seq, reference_seq, individual_genotype
-- Run AFTER: schema.sql, load.sql, CREATE EXTENSION genomics, tables.sql
-- (from the genomics-dataset directory: psql -d <db> -f ../genomics-ext/fill.sql)

\timing on

-- Make re-runnable: earlier versions duplicated rows on every run, which
-- silently multiplies the Q2 self-join work.
TRUNCATE individual_genotype, reference_seq, individual_seq;

-- One dna value per copy of each chromosome, checked against the species'
-- chromosome region so wrong-length reads are rejected.
INSERT INTO individual_seq (ind_id, copy, seq)
SELECT r.ind_id,
	   r.copy,
	   dna(s.chromosomes[r.chrom]::genomic_region, r.letters)
FROM raw_seq r
JOIN individual i ON i.id = r.ind_id
JOIN species s ON s.id = i.species;

-- Reference of each chromosome of each species: majority letter per position.
INSERT INTO reference_seq (species, seq)
SELECT i.species,
	   reference(sq.seq)
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));

-- Genotype of each individual on each chromosome.
INSERT INTO individual_genotype (ind_id, gt)
SELECT a.ind_id,
	   genotype(a.seq, b.seq, r.seq)
FROM individual_seq a
JOIN individual_seq b
	  ON b.ind_id = a.ind_id
	 AND b.copy <> a.copy
	 AND chrom(region(b.seq)) = chrom(region(a.seq))
JOIN individual i ON i.id = a.ind_id
JOIN reference_seq r
	  ON r.species = i.species
	 AND chrom(region(r.seq)) = chrom(region(a.seq))
WHERE a.copy = 1;

\timing off

-- Expression statistics: the planner otherwise estimates 600 distinct
-- (species, chromosome) groups instead of the real 9, and refuses a partial
-- aggregate for Q3. This makes the parallel plan visible.
CREATE STATISTICS IF NOT EXISTS individual_seq_chrom_stats
	ON (chrom(region(seq))) FROM individual_seq;

ANALYZE individual_seq;
ANALYZE reference_seq;
ANALYZE individual_genotype;
