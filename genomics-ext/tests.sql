-- tests.sql : unit tests for the genomics extension + the five project queries
-- Assumes: CREATE EXTENSION genomics; and the dataset loaded (schema.sql,
-- load.sql, tables.sql, fill.sql from the genomics-dataset folder).

\set ON_ERROR_STOP on
\pset format aligned
\pset null '(null)'

\echo '============================================================'
\echo '1. genomic_region'
\echo '============================================================'

SELECT '2:1000-2000'::genomic_region AS region,
	   chrom('2:1000-2000'::genomic_region) AS chrom,
	   start('2:1000-2000'::genomic_region) AS start,
	   "end"('2:1000-2000'::genomic_region) AS "end";

-- '2:7' is the same as '2:7-7'
SELECT '2:7'::genomic_region AS r1, '2:7-7'::genomic_region AS r2,
	   '2:7'::genomic_region = '2:7-7'::genomic_region AS equal;

SELECT '2:1-10'::genomic_region && '2:10-20'::genomic_region AS overlap_touching,
	   '2:1-10'::genomic_region && '3:1-10'::genomic_region AS overlap_other_chrom,
	   '2:1-10'::genomic_region && '2:11-20'::genomic_region AS overlap_disjoint;

SELECT '2:1-100'::genomic_region @> '2:7'::genomic_region AS contains,
	   '2:1-100'::genomic_region @> '3:7'::genomic_region AS contains_other_chrom;

SELECT '2:7'::genomic_region <@ '2:1-100'::genomic_region AS contained_by;

\set ON_ERROR_STOP off
SELECT '2:10-3'::genomic_region;  -- must fail: start > end
\set ON_ERROR_STOP on

\echo '============================================================'
\echo '2. dna'
\echo '============================================================'

SELECT dna('2:1-7', 'GATTACA') AS s;
SELECT dna('2:1-7', 'gattaca') AS lowercase_is_accepted;

SELECT region(dna('2:1001-1007', 'GATTACA')) AS r,
	   length(dna('2:1001-1007', 'GATTACA')) AS len,
	   substr(dna('2:1001-1007', 'GATTACA'), '2:1002-1004') AS sub;

\set ON_ERROR_STOP off
SELECT dna('2:1-7', 'GAT');   -- must fail: 3 letters for 7 positions
SELECT substr(dna('2:1001-1007', 'GATTACA'), '2:1008-1010');  -- must fail: outside
\set ON_ERROR_STOP on

\echo '--- compression / speed test (5,000,000 letters) ---'
CREATE TEMP TABLE perf_seq AS
SELECT dna('1:1-5000000', repeat('ACGT', 1250000)) AS v;

SELECT pg_column_size(v) AS stored_bytes,
	   length(v::text) AS text_chars
FROM perf_seq;

\timing on
SELECT length(v) AS len_fast FROM perf_seq;
SELECT length(v::text) AS len_slow FROM perf_seq;
SELECT substr(v, '1:6-15') AS sub_fast FROM perf_seq;
SELECT substr(v::text, 6, 10) AS sub_slow FROM perf_seq;
\timing off

\echo '============================================================'
\echo '3. genotype'
\echo '============================================================'

SELECT '1:1-10 00100001?0'::genotype AS g;

SELECT region('1:1-10 00100001?0'::genotype) AS r,
	   length('1:1-10 00100001?0'::genotype) AS len;

SELECT get('1:1-10 00100001?0'::genotype, 3) AS pos3,
	   get('1:1-10 00100001?0'::genotype, 9) AS pos9_null,
	   get('1:1-10 00100001?0'::genotype, 10) AS pos10;

SELECT substr('1:1-10 00100001?0'::genotype, '1:2-4') AS sub;

SELECT n0, n1, n2, nq
FROM counts('1:1-10 00100001?0'::genotype);

-- anchored pattern match: ? matches anything, other values must be equal
SELECT '1:1-10 00100001?0'::genotype @> '1:3-8 1????1'::genotype AS match_true,
	   '1:1-10 00100001?0'::genotype @> '1:3-8 2????1'::genotype AS match_false_val,
	   '1:1-10 00100001?0'::genotype @> '1:3-8 1???1?'::genotype AS match_region_mismatch,
	   '1:1-10 00100001?0'::genotype @> '1:9-10 ??'::genotype AS match_trailing;

-- genotype(c1, c2, ref): ref '1:1-4 AAAA', copies A C ? T / A C G T
SELECT genotype(dna('1:1-4', 'ACGT'),
				dna('1:1-4', 'ACGT'),
				dna('1:1-4', 'AAAA')) AS gt_built;

-- genetic_distance example from the handout: expect ~0.111
SELECT genetic_distance(a, b) AS dist
FROM (VALUES ('1:1-10 0000000010'::genotype,
			  '1:1-10 00100001?0'::genotype)) AS v(a, b);

\echo '============================================================'
\echo '4. aggregates on synthetic data'
\echo '============================================================'

-- reference(): two copies 'ACGT' and 'ACGA' over '1:1-4' -> 'ACGT'
-- (tie-free); add a third copy 'TCGT' to test tie -> A first? use clear case:
SELECT reference(s) AS ref
FROM (VALUES (dna('1:1-4', 'ACGT')),
			  (dna('1:1-4', 'ACGT')),
			  (dna('1:1-4', 'ACGA'))) AS v(s);

-- all-N position -> N in reference
SELECT reference(s) AS ref_with_n
FROM (VALUES (dna('1:1-2', 'AN')),
			  (dna('1:1-2', 'NA'))) AS v(s);

\echo '============================================================'
\echo '5. Q1 - Carriers (with and without GIN index)'
\echo '============================================================'

-- pattern: genotype 1 at 2:16002, 2:16008, 2:16016, 2:16028
-- Make the comparison deterministic even when this file is run twice.
DROP INDEX IF EXISTS individual_genotype_gin;
\echo '-- without index (sequential scan) --'
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.id, i.grp
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype;

CREATE INDEX IF NOT EXISTS individual_genotype_gin
	ON individual_genotype USING gin (gt genotype_gin_ops);

\echo '-- with GIN index --'
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.id, i.grp
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype;

SELECT i.id, i.grp
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype
ORDER BY i.id;

-- A pattern with no positive (1/2) constraints uses GIN_SEARCH_MODE_ALL:
-- the index returns every row and the heap recheck decides. Force the index
-- and compare with the sequential scan: the counts must be identical.
\echo '-- no false negatives for a 0/?-only pattern --'
SET enable_seqscan = off;
SELECT count(*) AS via_gin
FROM individual_genotype g
WHERE g.gt @> '2:16002-16028 0??????????????????????????'::genotype;
SET enable_seqscan = on;
SELECT count(*) AS via_seqscan
FROM individual_genotype g
WHERE g.gt @> '2:16002-16028 0??????????????????????????'::genotype;

\echo '============================================================'
\echo '6. Q2 - Closest relatives of wolf 1'
\echo '============================================================'

EXPLAIN (ANALYZE, BUFFERS)
SELECT o.ind_id,
	   genetic_distance(w.gt, o.gt) AS dist
FROM individual_genotype w
JOIN individual wi ON wi.id = w.ind_id AND wi.species = 1
JOIN individual_genotype o
	  ON chrom(region(o.gt)) = chrom(region(w.gt))
JOIN individual oi ON oi.id = o.ind_id AND oi.species = 1
WHERE w.ind_id = 1 AND o.ind_id <> 1
GROUP BY o.ind_id
ORDER BY dist
LIMIT 3;

SELECT o.ind_id, i.grp, genetic_distance(w.gt, o.gt) AS dist
FROM individual_genotype w
JOIN individual wi ON wi.id = w.ind_id AND wi.species = 1
JOIN individual_genotype o
	  ON chrom(region(o.gt)) = chrom(region(w.gt))
JOIN individual oi ON oi.id = o.ind_id AND oi.species = 1
JOIN individual i ON i.id = o.ind_id
WHERE w.ind_id = 1 AND o.ind_id <> 1
GROUP BY o.ind_id, i.grp
ORDER BY dist
LIMIT 3;

\echo '============================================================'
\echo '7. Q3 - Parallel aggregation for reference()'
\echo '============================================================'

\echo '-- serial plan (max_parallel_workers_per_gather = 0) --'
SET max_parallel_workers_per_gather = 0;
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));

CREATE TEMP TABLE ref_seq_serial AS
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));

\echo '-- parallel plan (4 workers, costs forced to 0) --'
SET max_parallel_workers_per_gather = 4;
SET parallel_setup_cost = 0;
SET parallel_tuple_cost = 0;
SET min_parallel_table_scan_size = 0;
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));

CREATE TEMP TABLE ref_seq_parallel AS
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));

RESET parallel_setup_cost;
RESET parallel_tuple_cost;
RESET min_parallel_table_scan_size;
RESET max_parallel_workers_per_gather;

\echo '-- results must be identical --'
SELECT count(*) AS differing_rows
FROM (
	(SELECT * FROM ref_seq_serial
	 EXCEPT
	 SELECT * FROM ref_seq_parallel)
	UNION ALL
	(SELECT * FROM ref_seq_parallel
	 EXCEPT
	 SELECT * FROM ref_seq_serial)
) diff;

\echo '============================================================'
\echo '8. Q4 - Missing data'
\echo '============================================================'

EXPLAIN (ANALYZE, BUFFERS)
SELECT i.id, i.grp,
	   sum(nq) AS n_unknown,
	   sum(n0 + n1 + n2 + nq) AS n_total,
	   sum(nq)::float8 / sum(n0 + n1 + n2 + nq) AS unknown_share
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
CROSS JOIN LATERAL counts(g.gt)
GROUP BY i.id, i.grp
ORDER BY unknown_share DESC
LIMIT 5;

SELECT i.id, i.grp,
	   sum(nq) AS n_unknown,
	   sum(n0 + n1 + n2 + nq) AS n_total,
	   round((sum(nq)::float8 / sum(n0 + n1 + n2 + nq))::numeric, 4) AS unknown_share
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
CROSS JOIN LATERAL counts(g.gt)
GROUP BY i.id, i.grp
ORDER BY unknown_share DESC
LIMIT 5;

\echo '============================================================'
\echo '9. Q5 - Compression'
\echo '============================================================'

EXPLAIN (ANALYZE, BUFFERS)
WITH seq_sizes AS (
	SELECT i.species,
		   sum(pg_column_size(sq.seq)) AS seq_stored,
		   sum(length(sq.seq::text)) AS seq_text
	FROM individual_seq sq
	JOIN individual i ON i.id = sq.ind_id
	GROUP BY i.species
),
gt_sizes AS (
	SELECT i.species,
		   sum(pg_column_size(gt.gt)) AS gt_stored,
		   sum(length(gt.gt::text)) AS gt_text
	FROM individual_genotype gt
	JOIN individual i ON i.id = gt.ind_id
	GROUP BY i.species
)
SELECT sp.name AS species,
	   s.seq_stored AS seq_stored_bytes,
	   s.seq_text AS seq_text_chars,
	   g.gt_stored AS gt_stored_bytes,
	   g.gt_text AS gt_text_chars
FROM species sp
JOIN seq_sizes s ON s.species = sp.id
JOIN gt_sizes g ON g.species = sp.id
ORDER BY sp.name;

WITH seq_sizes AS (
	SELECT i.species,
		   sum(pg_column_size(sq.seq)) AS seq_stored,
		   sum(length(sq.seq::text)) AS seq_text
	FROM individual_seq sq
	JOIN individual i ON i.id = sq.ind_id
	GROUP BY i.species
),
gt_sizes AS (
	SELECT i.species,
		   sum(pg_column_size(gt.gt)) AS gt_stored,
		   sum(length(gt.gt::text)) AS gt_text
	FROM individual_genotype gt
	JOIN individual i ON i.id = gt.ind_id
	GROUP BY i.species
)
SELECT sp.name AS species,
	   s.seq_stored AS seq_stored_bytes,
	   s.seq_text AS seq_text_chars,
	   g.gt_stored AS gt_stored_bytes,
	   g.gt_text AS gt_text_chars
FROM species sp
JOIN seq_sizes s ON s.species = sp.id
JOIN gt_sizes g ON g.species = sp.id
ORDER BY sp.name;
