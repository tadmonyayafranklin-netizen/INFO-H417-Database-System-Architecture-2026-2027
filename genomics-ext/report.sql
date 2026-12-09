-- report.sql -- the five project queries, with measured plans and result snippets.
--
-- Environment: PostgreSQL 18, extension 'genomics' installed, dataset loaded with
-- genomics-dataset/{schema,load,tables}.sql and genomics-ext/fill.sql.
-- All unit tests and the full EXPLAIN (ANALYZE, BUFFERS) output are in tests.sql.
-- Numbers below are from a warm-cache run of tests.sql (second execution).
-- Plans are abridged: only the lines relevant to the discussion are kept.

\set ON_ERROR_STOP on
\pset null '(null)'

-- =====================================================================
-- Q1. CARRIERS -- wolf 12's four rare mutations
-- =====================================================================
-- Pattern: 1 at 2:16002, 2:16008, 2:16016 and 2:16028; ? matches anything.
-- Make the comparison reproducible even if tests.sql created the index already.
DROP INDEX IF EXISTS individual_genotype_gin;

-- WITHOUT THE INDEX:
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.id, i.grp
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype;
-- Hash Join  (actual time=0.976..1.784 rows=6 loops=1)  Buffers: shared hit=281
-- -> Seq Scan on individual_genotype g (actual time=0.919..1.726 rows=6 loops=1)
--      Filter: (gt @> '...')     Rows Removed by Filter: 1614
--      Buffers: shared hit=278
-- Execution Time: 1.793 ms
-- No index: every one of the 1620 genotypes is detoasted and tested by gt_contains().

CREATE INDEX individual_genotype_gin
    ON individual_genotype USING gin (gt genotype_gin_ops);

-- WITH THE GIN INDEX:
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.id, i.grp
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype;
-- Hash Join  (actual time=0.037..0.067 rows=6 loops=1)  Buffers: shared hit=18
-- -> Bitmap Heap Scan on individual_genotype g (actual time=0.015..0.023 rows=6)
--      Recheck Cond: (gt @> '...')     Heap Blocks: exact=6    Buffers: shared hit=15
--      -> Bitmap Index Scan on individual_genotype_gin (actual time=0.009 rows=6)
--           Index Cond: (gt @> '...')  Index Searches: 1       Buffers: shared hit=9
-- Execution Time: 0.085 ms
-- Index used: the operator has contsel/contjoinsel, so the pattern is estimated
-- at ~2 rows instead of the default 50%. GIN returns exactly the 6 candidates.
-- ~21x faster, 281 -> 18 buffers touched.

SELECT i.id, i.grp
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype
ORDER BY i.id;
--  id  | grp
-- -----+-----
--   12 |   1     <- carrier from the handout
--   34 |   1
--   77 |   1
--  121 |   1
--  182 |   2
--  255 |   2
-- (6 rows)
-- Plain words: six wolves carry all four mutations, and the rare haplotype is
-- not restricted to one group (two of the six are in group 2).
--
-- No-false-negative check (pattern of only 0 and ?), with the index forced:
SET enable_seqscan = off;
SELECT count(*) FROM individual_genotype g
WHERE g.gt @> '2:16002-16028 0??????????????????????????'::genotype;
--  count
-- -------
--    407     (index returns all 1620 rows, recheck keeps 407)
SET enable_seqscan = on;
SELECT count(*) FROM individual_genotype g
WHERE g.gt @> '2:16002-16028 0??????????????????????????'::genotype;
--  count
-- -------
--    407     (sequential scan: identical)

-- =====================================================================
-- Q2. CLOSEST RELATIVES -- rank the other wolves against wolf 1
-- =====================================================================
EXPLAIN (ANALYZE, BUFFERS)
SELECT o.ind_id, genetic_distance(w.gt, o.gt) AS dist
FROM individual_genotype w
JOIN individual wi ON wi.id = w.ind_id AND wi.species = 1
JOIN individual_genotype o
      ON chrom(region(o.gt)) = chrom(region(w.gt))
JOIN individual oi ON oi.id = o.ind_id AND oi.species = 1
WHERE w.ind_id = 1 AND o.ind_id <> 1
GROUP BY o.ind_id
ORDER BY dist
LIMIT 3;
-- Limit  (actual time=9.029..9.031 rows=3 loops=1)   Buffers: shared hit=5028
-- -> Sort / top-N heapsort  Sort Key: (genetic_distance(w.gt, o.gt))
--    -> GroupAggregate (actual rows=299)  Group Key: o.ind_id
--       -> Sort -> Nested Loop (actual rows=897)   -- 3 chromosomes x 299 wolves
--          -> Seq Scan on individual_genotype o (actual rows=1617)
--          -> Index Scan using individual_pkey on individual oi
-- Execution Time: 9.050 ms
-- No index on genetic_distance (it is an aggregate over two operands), so the
-- genotype table is scanned once and the run-pair merge is done 897 times.
-- The small top-N heap makes the sort cheap.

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
--  ind_id | grp |         dist
-- --------+-----+----------------------
--       7 |   1 | 0.0014272121788772598
--      26 |   1 | 0.0014956490210297317
--      55 |   1 | 0.0020333952603199057
-- (3 rows)
-- Plain words: the three closest wolves are 7, 26 and 55; all three are in
-- group 1, the same group as wolf 1. Distance is |g1-g2| summed over the
-- positions known in both copies, divided by 2 * that number of positions.

-- =====================================================================
-- Q3. PARALLEL AGGREGATION -- build reference_seq serially and in parallel
-- =====================================================================
-- Expression statistics (in fill.sql) tell the planner there are 9 groups,
-- not 600, which makes it choose a partial aggregate.

SET max_parallel_workers_per_gather = 0;
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));
-- HashAggregate (actual time=116.617..117.912 rows=9 loops=1)
--   Buffers: shared hit=25825
--   -> Hash Join -> Seq Scan on individual_seq (rows=3240)
-- Execution Time: 117.934 ms
-- No parallel workers: a single backend scans 3240 sequences and accumulates
-- one uint16[4*len] counter array per group.

DROP TABLE IF EXISTS ref_seq_serial;
CREATE TEMP TABLE ref_seq_serial AS
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));

SET max_parallel_workers_per_gather = 4;
SET parallel_setup_cost = 0;
SET parallel_tuple_cost = 0;
SET min_parallel_table_scan_size = 0;
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));
-- Finalize HashAggregate (actual time=48.720..51.311 rows=9 loops=1)
-- -> Gather  Workers Planned: 3  Workers Launched: 3  Buffers: shared hit=25922
--    -> Partial HashAggregate (actual rows=9 loops=4)
--       -> Parallel Hash Join -> Parallel Seq Scan on individual_seq (rows=810)
-- Execution Time: 51.380 ms
-- Parallel plan used. Each worker accumulates a private state in its aggregate
-- context; gather serializes it with ref_serialize(), the leader calls
-- ref_deserialize() + ref_combine(), and ref_final() picks the majority letter
-- (A, C, G, T in tie order; N only where no copy was readable). ~2.3x faster.

DROP TABLE IF EXISTS ref_seq_parallel;
CREATE TEMP TABLE ref_seq_parallel AS
SELECT i.species, chrom(region(sq.seq)) AS chrom, reference(sq.seq) AS seq
FROM individual_seq sq
JOIN individual i ON i.id = sq.ind_id
GROUP BY i.species, chrom(region(sq.seq));

RESET parallel_setup_cost;
RESET parallel_tuple_cost;
RESET min_parallel_table_scan_size;
RESET max_parallel_workers_per_gather;

SELECT count(*) AS differing_rows
FROM ((SELECT * FROM ref_seq_serial EXCEPT SELECT * FROM ref_seq_parallel)
      UNION ALL
      (SELECT * FROM ref_seq_parallel EXCEPT SELECT * FROM ref_seq_serial)) diff;
--  differing_rows
-- ----------------
--                0
-- (1 row)
-- Both runs produce the same 9 reference sequences: parallel combine is exact.

-- =====================================================================
-- Q4. MISSING DATA -- five individuals with the largest share of '?'
-- =====================================================================
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.id, i.grp, sum(nq) AS n_unknown,
       sum(n0 + n1 + n2 + nq) AS n_total,
       sum(nq)::float8 / sum(n0 + n1 + n2 + nq) AS unknown_share
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
CROSS JOIN LATERAL counts(g.gt)
GROUP BY i.id, i.grp
ORDER BY unknown_share DESC
LIMIT 5;
-- Limit (actual time=4.607..4.608 rows=5)  Buffers: shared hit=261
-- -> Sort / top-N heapsort -> GroupAggregate (actual rows=540)
--    -> Nested Loop -> Function Scan on counts (actual rows=1 loops=1620)
--       -> Seq Scan on individual_genotype (actual rows=1620, 234 buffers)
-- Execution Time: 4.626 ms
-- counts() walks the runs, never the expanded string: one row of 4 counters
-- per genotype. No GIN index applies (this is not a @> predicate).

SELECT i.id, i.grp, sum(nq) AS n_unknown,
       sum(n0 + n1 + n2 + nq) AS n_total,
       round((sum(nq)::float8 / sum(n0 + n1 + n2 + nq))::numeric, 4) AS unknown_share
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
CROSS JOIN LATERAL counts(g.gt)
GROUP BY i.id, i.grp
ORDER BY unknown_share DESC
LIMIT 5;
--  id | grp | n_unknown | n_total | unknown_share
-- ----+-----+-----------+---------+---------------
--  40 |   1 |      5072 |   90000 |        0.0564
--  42 |   1 |      5005 |   90000 |        0.0556
--  44 |   1 |      5007 |   90000 |        0.0556
--  41 |   1 |      4941 |   90000 |        0.0549
--  43 |   1 |      4933 |   90000 |        0.0548
-- (5 rows)
-- Plain words: wolves 40-44, all in group 1, have ~5.5% unreadable positions
-- versus ~0.6% for wolves on average. Their N's are spread over all three
-- chromosomes (~2200/1650/1100 per chromosome), i.e. they look like one badly
-- sequenced family/pack rather than one damaged chromosome.

-- =====================================================================
-- Q5. COMPRESSION -- stored size versus text size
-- =====================================================================
EXPLAIN (ANALYZE, BUFFERS)
WITH seq_sizes AS (
    SELECT i.species, sum(pg_column_size(sq.seq)) AS seq_stored,
           sum(length(sq.seq::text)) AS seq_text
    FROM individual_seq sq JOIN individual i ON i.id = sq.ind_id
    GROUP BY i.species
), gt_sizes AS (
    SELECT i.species, sum(pg_column_size(gt.gt)) AS gt_stored,
           sum(length(gt.gt::text)) AS gt_text
    FROM individual_genotype gt JOIN individual i ON i.id = gt.ind_id
    GROUP BY i.species
)
SELECT sp.name, s.seq_stored, s.seq_text, g.gt_stored, g.gt_text
FROM species sp
JOIN seq_sizes s ON s.species = sp.id
JOIN gt_sizes g ON g.species = sp.id
ORDER BY sp.name;
-- Hash Join -> HashAggregate on individual_seq (rows=3240, 258 buffers)
--          -> HashAggregate on individual_genotype (rows=1620, 258 buffers)
-- Execution Time: 456.381 ms
-- Both branches unpack the values with ::text, which is why this query is the
-- slowest one; pg_column_size() itself reads only the stored bytes.

WITH seq_sizes AS (
    SELECT i.species, sum(pg_column_size(sq.seq)) AS seq_stored,
           sum(length(sq.seq::text)) AS seq_text
    FROM individual_seq sq JOIN individual i ON i.id = sq.ind_id
    GROUP BY i.species
), gt_sizes AS (
    SELECT i.species, sum(pg_column_size(gt.gt)) AS gt_stored,
           sum(length(gt.gt::text)) AS gt_text
    FROM individual_genotype gt JOIN individual i ON i.id = gt.ind_id
    GROUP BY i.species
)
SELECT sp.name AS species, s.seq_stored AS seq_stored_bytes,
       s.seq_text AS seq_text_chars, g.gt_stored AS gt_stored_bytes,
       g.gt_text AS gt_text_chars
FROM species sp
JOIN seq_sizes s ON s.species = sp.id
JOIN gt_sizes g ON g.species = sp.id
ORDER BY sp.name;
--  species | seq_stored | seq_text  | gt_stored | gt_text
-- ---------+------------+-----------+-----------+----------
--  fox     |    7186989 |  19204800 |    323339 |  9602400
--  jackal  |    5051520 |  13449360 |    375428 |  6724680
--  wolf    |   20245316 |  54018000 |   1119767 | 27009000
-- (3 rows)
-- Plain words: dna stores 2 bits per A/C/G/T plus 1 bit per N (~0.625 B/base),
-- so it is ~2.7x smaller than the text form. genotype uses one 4-byte run per
-- stretch of identical values; because almost every stretch is a long run of 0,
-- it is 18-30x smaller than its text form. RLE would LOSE (about 4x) if values
-- alternated 0,1,0,1,... on every position: then each run costs 4 bytes for one
-- character. The fixed 16-byte header also hurts very short values.
