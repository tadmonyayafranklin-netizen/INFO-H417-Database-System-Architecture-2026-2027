-- genomics--1.0.sql : population genomics extension
-- Types: genomic_region, dna, genotype
-- Aggregates: reference(dna), genetic_distance(genotype,genotype)
-- GIN opclass on genotype for @>

\echo 'creating shell types'
CREATE TYPE genomic_region;
CREATE TYPE dna;
CREATE TYPE genotype;

\echo 'genomic_region I/O'
CREATE FUNCTION region_in(cstring)
RETURNS genomic_region
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION region_out(genomic_region)
RETURNS cstring
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE genomic_region (
	INPUT = region_in,
	OUTPUT = region_out,
	INTERNALLENGTH = variable,
	ALIGNMENT = int4,
	STORAGE = extended
);

CREATE FUNCTION region_from_text(text)
RETURNS genomic_region
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE CAST (text AS genomic_region)
	WITH FUNCTION region_from_text(text);

CREATE FUNCTION chrom(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'region_chrom'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION start(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'region_start'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION "end"(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'region_end'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION region_overlap(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION region_contains(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION region_containedby(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION region_eq(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR && (
	LEFTARG = genomic_region,
	RIGHTARG = genomic_region,
	PROCEDURE = region_overlap
);

CREATE OPERATOR @> (
	LEFTARG = genomic_region,
	RIGHTARG = genomic_region,
	PROCEDURE = region_contains
);

CREATE OPERATOR <@ (
	LEFTARG = genomic_region,
	RIGHTARG = genomic_region,
	PROCEDURE = region_containedby
);

CREATE OPERATOR = (
	LEFTARG = genomic_region,
	RIGHTARG = genomic_region,
	PROCEDURE = region_eq,
	HASHES
);

CREATE FUNCTION region_hash(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR CLASS genomic_region_ops DEFAULT
FOR TYPE genomic_region USING hash AS
	OPERATOR 1 = (genomic_region, genomic_region),
	FUNCTION 1 region_hash (genomic_region);

\echo 'dna I/O'
CREATE FUNCTION dna_in(cstring)
RETURNS dna
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION dna_out(dna)
RETURNS cstring
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE dna (
	INPUT = dna_in,
	OUTPUT = dna_out,
	INTERNALLENGTH = variable,
	ALIGNMENT = int4,
	STORAGE = extended
);

CREATE FUNCTION dna(genomic_region, text)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_make'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION region(dna)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'dna_region'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION length(dna)
RETURNS integer
AS 'MODULE_PATHNAME', 'dna_length'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION substr(dna, genomic_region)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_substr'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION dna_eq(dna, dna)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR = (
	LEFTARG = dna,
	RIGHTARG = dna,
	PROCEDURE = dna_eq,
	HASHES
);

CREATE FUNCTION dna_hash(dna)
RETURNS integer
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR CLASS dna_ops DEFAULT
FOR TYPE dna USING hash AS
	OPERATOR 1 = (dna, dna),
	FUNCTION 1 dna_hash (dna);

CREATE FUNCTION dna_from_text(text)
RETURNS dna
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE CAST (text AS dna)
	WITH FUNCTION dna_from_text(text);

\echo 'genotype I/O'
CREATE FUNCTION genotype_in(cstring)
RETURNS genotype
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype_out(genotype)
RETURNS cstring
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE genotype (
	INPUT = genotype_in,
	OUTPUT = genotype_out,
	INTERNALLENGTH = variable,
	ALIGNMENT = int4,
	STORAGE = extended
);

CREATE FUNCTION genotype_from_text(text)
RETURNS genotype
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE CAST (text AS genotype)
	WITH FUNCTION genotype_from_text(text);

CREATE FUNCTION region(genotype)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'gt_region'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION length(genotype)
RETURNS integer
AS 'MODULE_PATHNAME', 'gt_length'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION get(genotype, integer)
RETURNS smallint
AS 'MODULE_PATHNAME', 'gt_get'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION substr(genotype, genomic_region)
RETURNS genotype
AS 'MODULE_PATHNAME', 'gt_substr'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION counts(genotype)
RETURNS TABLE(n0 integer, n1 integer, n2 integer, nq integer)
AS 'MODULE_PATHNAME', 'gt_counts'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype(dna, dna, dna)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_build'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION gt_contains(genotype, genotype)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

-- contsel/contjoinsel are the standard containment selectivity estimators.
-- Without them the planner assumes 50% selectivity for @> and never picks
-- the GIN index; with them a four-mutation pattern estimates a few rows.
CREATE OPERATOR @> (
	LEFTARG = genotype,
	RIGHTARG = genotype,
	PROCEDURE = gt_contains,
	RESTRICT = contsel,
	JOIN = contjoinsel
);

CREATE FUNCTION gt_eq(genotype, genotype)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR = (
	LEFTARG = genotype,
	RIGHTARG = genotype,
	PROCEDURE = gt_eq,
	HASHES
);

CREATE FUNCTION gt_hash(genotype)
RETURNS integer
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR CLASS genotype_ops DEFAULT
FOR TYPE genotype USING hash AS
	OPERATOR 1 = (genotype, genotype),
	FUNCTION 1 gt_hash (genotype);

\echo 'reference(dna) aggregate'
CREATE FUNCTION ref_accum(internal, dna)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION ref_combine(internal, internal)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION ref_final(internal)
RETURNS dna
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION ref_serialize(internal)
RETURNS bytea
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION ref_deserialize(bytea, internal)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE AGGREGATE reference(dna) (
	SFUNC = ref_accum,
	STYPE = internal,
	FINALFUNC = ref_final,
	COMBINEFUNC = ref_combine,
	SERIALFUNC = ref_serialize,
	DESERIALFUNC = ref_deserialize,
	PARALLEL = SAFE
);

\echo 'genetic_distance(genotype,genotype) aggregate'
CREATE FUNCTION dist_accum(internal, genotype, genotype)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION dist_combine(internal, internal)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION dist_final(internal)
RETURNS float8
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION dist_serialize(internal)
RETURNS bytea
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION dist_deserialize(bytea, internal)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE AGGREGATE genetic_distance(genotype, genotype) (
	SFUNC = dist_accum,
	STYPE = internal,
	FINALFUNC = dist_final,
	COMBINEFUNC = dist_combine,
	SERIALFUNC = dist_serialize,
	DESERIALFUNC = dist_deserialize,
	PARALLEL = SAFE
);

\echo 'GIN support functions'
CREATE FUNCTION gen_key_cmp(bytea, bytea)
RETURNS integer
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION gen_extract_value(genotype, internal)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION gen_extract_query(genotype, internal, int2, internal, internal, internal, internal)
RETURNS internal
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION gen_consistent(internal, int2, genotype, int4, internal, internal, internal, internal)
RETURNS boolean
AS 'MODULE_PATHNAME'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

\echo 'GIN operator class'
CREATE OPERATOR CLASS genotype_gin_ops DEFAULT
FOR TYPE genotype USING gin AS
	OPERATOR 1		@> (genotype, genotype),
	FUNCTION 1		gen_key_cmp (bytea, bytea),
	FUNCTION 2		gen_extract_value (genotype, internal),
	FUNCTION 3		gen_extract_query (genotype, internal, int2, internal, internal, internal, internal),
	FUNCTION 4		gen_consistent (internal, int2, genotype, int4, internal, internal, internal, internal),
	STORAGE		bytea;
