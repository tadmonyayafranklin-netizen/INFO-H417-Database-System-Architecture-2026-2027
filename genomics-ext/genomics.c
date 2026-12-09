/*
 * genomics.c - Population genomics extension for INFOH417
 *
 * Types:
 *   genomic_region : chromosome + interval, stored as 3 x int32 in a varlena
 *   dna            : region + letters packed 2 bits/base + N bitmap
 *   genotype       : region + run-length encoded values (0,1,2,?)
 *
 * Aggregates:
 *   reference(dna) -> dna            (per-position majority letter)
 *   genetic_distance(gt,gt) -> float8
 *
 * GIN opclass on genotype for the anchored pattern match operator @>.
 */

#include "postgres.h"
#include "access/gin.h"
#include "common/hashfn.h"
#include "access/htup_details.h"
#include "access/stratnum.h"
#include "access/tupdesc.h"
#include "catalog/pg_type.h"
#include "funcapi.h"
#include "fmgr.h"
#include "lib/stringinfo.h"
#include "utils/builtins.h"
#include "utils/memutils.h"
#include "varatt.h"
#include "utils/varlena.h"

PG_MODULE_MAGIC;

/* ================================================================== */
/* genomic_region                                                      */
/* ================================================================== */

typedef struct
{
	int32		chrom;
	int32		start;
	int32		end;
} Region;

typedef struct
{
	int32		vl_len_;
	Region		r;
} RegionVar;

static bool parse_region(const char *str, Region *out);
static Datum region_make_datum(int32 chrom, int32 start, int32 end);
static Region *region_dataptr(Datum region);

static bool
parse_region(const char *str, Region *out)
{
	char	   *end;
	long		chrom;
	long		start;
	long		endpos;

	if (str == NULL || *str == '\0')
		return false;

	chrom = strtol(str, &end, 10);
	if (end == str || *end != ':')
		return false;
	str = end + 1;

	start = strtol(str, &end, 10);
	if (end == str)
		return false;

	if (*end == '-')
	{
		str = end + 1;
		endpos = strtol(str, &end, 10);
		if (end == str)
			return false;
	}
	else if (*end == '\0')
		endpos = start;
	else
		return false;

	if (*end != '\0')
		return false;

	if (chrom < 1 || chrom > INT32_MAX ||
		start < 1 || start > INT32_MAX ||
		endpos < start || endpos > INT32_MAX)
		return false;

	out->chrom = (int32) chrom;
	out->start = (int32) start;
	out->end = (int32) endpos;
	return true;
}

static Datum
region_make_datum(int32 chrom, int32 start, int32 end)
{
	RegionVar *v;

	v = (RegionVar *) palloc0(VARHDRSZ + sizeof(Region));
	SET_VARSIZE(v, VARHDRSZ + sizeof(Region));
	v->r.chrom = chrom;
	v->r.start = start;
	v->r.end = end;
	return PointerGetDatum(v);
}

static Region *
region_dataptr(Datum region)
{
	RegionVar *v = (RegionVar *) PG_DETOAST_DATUM(region);

	return &v->r;
}

PG_FUNCTION_INFO_V1(region_in);
Datum
region_in(PG_FUNCTION_ARGS)
{
	char	   *str = PG_GETARG_CSTRING(0);
	Region		r;

	if (!parse_region(str, &r))
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid genomic_region: \"%s\"", str),
				 errhint("Expected format: chromosome:start-end, e.g. '2:1000-2000'")));

	return (region_make_datum(r.chrom, r.start, r.end));
}

PG_FUNCTION_INFO_V1(region_out);
Datum
region_out(PG_FUNCTION_ARGS)
{
	Region	   *r = region_dataptr(PG_GETARG_DATUM(0));
	char	   *result;

	if (r->start == r->end)
		result = psprintf("%d:%d", r->chrom, r->start);
	else
		result = psprintf("%d:%d-%d", r->chrom, r->start, r->end);

	PG_RETURN_CSTRING(result);
}

/* cast helper: text -> genomic_region */
PG_FUNCTION_INFO_V1(region_from_text);
Datum
region_from_text(PG_FUNCTION_ARGS)
{
	text	   *t = PG_GETARG_TEXT_PP(0);
	char	   *str = text_to_cstring(t);
	Region		r;

	if (!parse_region(str, &r))
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid genomic_region: \"%s\"", str)));

	return (region_make_datum(r.chrom, r.start, r.end));
}

PG_FUNCTION_INFO_V1(region_chrom);
Datum
region_chrom(PG_FUNCTION_ARGS)
{
	Region	   *r = region_dataptr(PG_GETARG_DATUM(0));
	PG_RETURN_INT32(r->chrom);
}

PG_FUNCTION_INFO_V1(region_start);
Datum
region_start(PG_FUNCTION_ARGS)
{
	Region	   *r = region_dataptr(PG_GETARG_DATUM(0));
	PG_RETURN_INT32(r->start);
}

PG_FUNCTION_INFO_V1(region_end);
Datum
region_end(PG_FUNCTION_ARGS)
{
	Region	   *r = region_dataptr(PG_GETARG_DATUM(0));
	PG_RETURN_INT32(r->end);
}

PG_FUNCTION_INFO_V1(region_overlap);
Datum
region_overlap(PG_FUNCTION_ARGS)
{
	Region	   *a = region_dataptr(PG_GETARG_DATUM(0));
	Region	   *b = region_dataptr(PG_GETARG_DATUM(1));

	PG_RETURN_BOOL(a->chrom == b->chrom &&
				   a->start <= b->end && b->start <= a->end);
}

PG_FUNCTION_INFO_V1(region_contains);
Datum
region_contains(PG_FUNCTION_ARGS)
{
	Region	   *a = region_dataptr(PG_GETARG_DATUM(0));
	Region	   *b = region_dataptr(PG_GETARG_DATUM(1));

	PG_RETURN_BOOL(a->chrom == b->chrom &&
				   a->start <= b->start && b->end <= a->end);
}

PG_FUNCTION_INFO_V1(region_containedby);
Datum
region_containedby(PG_FUNCTION_ARGS)
{
	Region	   *a = region_dataptr(PG_GETARG_DATUM(0));
	Region	   *b = region_dataptr(PG_GETARG_DATUM(1));

	PG_RETURN_BOOL(b->chrom == a->chrom &&
				   b->start <= a->start && a->end <= b->end);
}

PG_FUNCTION_INFO_V1(region_eq);
Datum
region_eq(PG_FUNCTION_ARGS)
{
	Region	   *a = region_dataptr(PG_GETARG_DATUM(0));
	Region	   *b = region_dataptr(PG_GETARG_DATUM(1));

	PG_RETURN_BOOL(a->chrom == b->chrom &&
				   a->start == b->start && a->end == b->end);
}

/* ================================================================== */
/* dna                                                                 */
/* ================================================================== */

/*
 * Storage: varlena header, then chrom,start,len (int32 each), then
 *   uint8 bases[ceil(len/4)]   - 2 bits per letter: A=0 C=1 G=2 T=3
 *   uint8 nmask[ceil(len/8)]   - bit i set => position i is N
 */

typedef struct
{
	int32		vl_len_;
	int32		chrom;
	int32		start;
	int32		len;
	char		data[FLEXIBLE_ARRAY_MEMBER];
} Dna;

#define DNA_HDR_SIZE	(offsetof(Dna, data))

static int32
dna_nbase(const Dna *d)
{
	return (d->len + 3) >> 2;
}

static uint8 *
dna_bases(const Dna *d)
{
	return (uint8 *) d->data;
}

static uint8 *
dna_nmask(const Dna *d)
{
	return (uint8 *) d->data + dna_nbase(d);
}

static Dna *
dna_dataptr(Datum dna)
{
	return (Dna *) PG_DETOAST_DATUM(dna);
}

/* letter codes: 0=A 1=C 2=G 3=T 4=N */
static int
letter_code(char c)
{
	switch (c)
	{
		case 'A':
		case 'a':
			return 0;
		case 'C':
		case 'c':
			return 1;
		case 'G':
		case 'g':
			return 2;
		case 'T':
		case 't':
			return 3;
		case 'N':
		case 'n':
			return 4;
	}
	return -1;
}

static char
code_letter(int code)
{
	return "ACGTN"[code];
}

static Dna *
dna_alloc(int32 chrom, int32 start, int32 len)
{
	int32		nbase = (len + 3) >> 2;
	int32		nmask = (len + 7) >> 3;
	int32		total = DNA_HDR_SIZE + nbase + nmask;
	Dna		   *d;

	if (len < 1)
		ereport(ERROR, (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
					 errmsg("dna: empty region")));

	d = (Dna *) palloc0(total);
	SET_VARSIZE(d, total);
	d->chrom = chrom;
	d->start = start;
	d->len = len;
	return d;
}

static void
dna_set_code(Dna *d, int32 i, int code)
{
	uint8	   *bases = dna_bases(d);
	uint8	   *nmask = dna_nmask(d);

	if (code == 4)
		nmask[i >> 3] |= (uint8) (1 << (i & 7));
	else
	{
		int32		shift = (i & 3) * 2;

		bases[i >> 2] = (uint8) ((bases[i >> 2] & ~(3 << shift)) |
								  (code << shift));
	}
}

static int
dna_letter(const Dna *d, int32 i)
{
	uint8	   *bases = dna_bases(d);
	uint8	   *nmask = dna_nmask(d);

	if (nmask[i >> 3] & (1 << (i & 7)))
		return 4;
	return (bases[i >> 2] >> ((i & 3) * 2)) & 3;
}

/* build a dna value from a region and a letter-code array */
static Datum
dna_from_codes(int32 chrom, int32 start, int32 len, const uint8 *codes)
{
	Dna		   *d = dna_alloc(chrom, start, len);
	int32		i;

	for (i = 0; i < len; i++)
		dna_set_code(d, i, codes[i]);

	return PointerGetDatum(d);
}

/* parse "<region> <letters>" into a dna datum */
static Datum
dna_parse(const char *str)
{
	char	   *buf;
	char	   *sp;
	Region		r;
	int32		span;
	int32		i;
	uint8	   *codes;

	buf = pstrdup(str);
	sp = strchr(buf, ' ');
	if (sp == NULL || sp == buf || sp[1] == '\0')
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid dna: \"%s\"", str),
				 errhint("Expected format: 'region letters', e.g. '2:1001-1007 GATTACA'")));
	*sp = '\0';

	if (!parse_region(buf, &r))
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid region in dna: \"%s\"", str)));

	span = r.end - r.start + 1;

	if ((int32) strlen(sp + 1) != span)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid dna: %d letters for a region of %d positions",
						(int) strlen(sp + 1), span),
				 errhint("There must be exactly one letter per position")));

	codes = (uint8 *) palloc(span);

	for (i = 0; i < span; i++)
	{
		int			c = letter_code(sp[1 + i]);

		if (c < 0)
			ereport(ERROR,
					(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
					 errmsg("invalid dna letter '%c'", sp[1 + i]),
					 errhint("Only A, C, G, T and N are allowed")));
		codes[i] = (uint8) c;
	}

	return dna_from_codes(r.chrom, r.start, span, codes);
}

PG_FUNCTION_INFO_V1(dna_in);
Datum
dna_in(PG_FUNCTION_ARGS)
{
	return (dna_parse(PG_GETARG_CSTRING(0)));
}

/* cast helper: text -> dna */
PG_FUNCTION_INFO_V1(dna_from_text);
Datum
dna_from_text(PG_FUNCTION_ARGS)
{
	text	   *t = PG_GETARG_TEXT_PP(0);
	return (dna_parse(text_to_cstring(t)));
}

PG_FUNCTION_INFO_V1(dna_out);
Datum
dna_out(PG_FUNCTION_ARGS)
{
	Dna		   *d = dna_dataptr(PG_GETARG_DATUM(0));
	StringInfoData buf;
	int32		i;

	initStringInfo(&buf);
	if (d->len == 1)
		appendStringInfo(&buf, "%d:%d ", d->chrom, d->start);
	else
		appendStringInfo(&buf, "%d:%d-%d ", d->chrom, d->start,
						 (int32) ((int64) d->start + d->len - 1));
	for (i = 0; i < d->len; i++)
		appendStringInfoChar(&buf, code_letter(dna_letter(d, i)));

	PG_RETURN_CSTRING(buf.data);
}

/* constructor: dna(genomic_region, letters text) */
PG_FUNCTION_INFO_V1(dna_make);
Datum
dna_make(PG_FUNCTION_ARGS)
{
	Region	   *r = region_dataptr(PG_GETARG_DATUM(0));
	text	   *t = PG_GETARG_TEXT_PP(1);
	int32		span = r->end - r->start + 1;
	int32		len = VARSIZE_ANY_EXHDR(t);
	char	   *letters = VARDATA_ANY(t);
	uint8	   *codes;
	int32		i;

	if (len != span)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("dna: %d letters for a region of %d positions", len, span),
				 errhint("There must be exactly one letter per position")));

	codes = (uint8 *) palloc(span);
	for (i = 0; i < span; i++)
	{
		int			c = letter_code(letters[i]);

		if (c < 0)
			ereport(ERROR,
					(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
					 errmsg("invalid dna letter '%c'", letters[i]),
					 errhint("Only A, C, G, T and N are allowed")));
		codes[i] = (uint8) c;
	}

	return (dna_from_codes(r->chrom, r->start, span, codes));
}

PG_FUNCTION_INFO_V1(dna_region);
Datum
dna_region(PG_FUNCTION_ARGS)
{
	Dna		   *d = dna_dataptr(PG_GETARG_DATUM(0));

	return (region_make_datum(d->chrom, d->start,
									  (int32) ((int64) d->start + d->len - 1)));
}

PG_FUNCTION_INFO_V1(dna_length);
Datum
dna_length(PG_FUNCTION_ARGS)
{
	Dna		   *d = dna_dataptr(PG_GETARG_DATUM(0));
	PG_RETURN_INT32(d->len);
}

PG_FUNCTION_INFO_V1(dna_substr);
Datum
dna_substr(PG_FUNCTION_ARGS)
{
	Dna		   *d = dna_dataptr(PG_GETARG_DATUM(0));
	Region	   *r = region_dataptr(PG_GETARG_DATUM(1));
	int32		newlen;
	int32		off;
	uint8	   *codes;
	int32		i;

	if (r->chrom != d->chrom ||
		r->start < d->start ||
		(int64) r->end > (int64) d->start + d->len - 1)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_PARAMETER_VALUE),
				 errmsg("substr: region %d:%d-%d is not inside the dna region %d:%d-%d",
						r->chrom, r->start, r->end,
						d->chrom, d->start,
						(int32) ((int64) d->start + d->len - 1))));

	newlen = r->end - r->start + 1;
	off = r->start - d->start;
	codes = (uint8 *) palloc(newlen);
	for (i = 0; i < newlen; i++)
		codes[i] = (uint8) dna_letter(d, off + i);

	return (dna_from_codes(r->chrom, r->start, newlen, codes));
}

/* ================================================================== */
/* genotype                                                           */
/* ================================================================== */

/*
 * Storage: varlena header, then chrom,start,len,nruns (int32 each), then
 *   int32 runs[nruns]: (run_length << 2) | value
 * values: 0,1,2 = genotype, 3 = '?'
 */

typedef struct
{
	int32		vl_len_;
	int32		chrom;
	int32		start;
	int32		len;
	int32		nruns;
	int32		runs[FLEXIBLE_ARRAY_MEMBER];
} Gt;

#define GT_HDR_SIZE	(offsetof(Gt, runs))

static Gt *
gt_dataptr(Datum gt)
{
	return (Gt *) PG_DETOAST_DATUM(gt);
}

/* build a genotype datum from a region and run array */
static Datum
gt_from_runs(int32 chrom, int32 start, int32 len, int32 *runs, int32 nruns)
{
	Gt		   *g;
	int32		i;

	g = (Gt *) palloc0(GT_HDR_SIZE + nruns * sizeof(int32));
	SET_VARSIZE(g, GT_HDR_SIZE + nruns * sizeof(int32));
	g->chrom = chrom;
	g->start = start;
	g->len = len;
	g->nruns = nruns;
	for (i = 0; i < nruns; i++)
		g->runs[i] = runs[i];
	return PointerGetDatum(g);
}

/* parse "<region> <digits>" into a genotype datum */
static Datum
gt_parse(const char *str)
{
	char	   *buf;
	char	   *sp;
	Region		r;
	int32		span;
	int32		i;
	int32	   *runs;
	int32		nruns = 0;
	int32		cap = 16;
	int			curval = -1;
	int32		curlen = 0;

	buf = pstrdup(str);
	sp = strchr(buf, ' ');
	if (sp == NULL || sp == buf || sp[1] == '\0')
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid genotype: \"%s\"", str),
				 errhint("Expected format: 'region values', e.g. '1:1-10 00100001?0'")));
	*sp = '\0';

	if (!parse_region(buf, &r))
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid region in genotype: \"%s\"", str)));

	span = r.end - r.start + 1;

	if ((int32) strlen(sp + 1) != span)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
				 errmsg("invalid genotype: %d values for a region of %d positions",
						(int) strlen(sp + 1), span)));

	runs = (int32 *) palloc(cap * sizeof(int32));

	for (i = 0; i < span; i++)
	{
		char		c = sp[1 + i];
		int			v;

		switch (c)
		{
			case '0':
				v = 0;
				break;
			case '1':
				v = 1;
				break;
			case '2':
				v = 2;
				break;
			case '?':
				v = 3;
				break;
			default:
				ereport(ERROR,
						(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
						 errmsg("invalid genotype value '%c' at position %d", c, i + 1),
						 errhint("Only 0, 1, 2 and ? are allowed")));
				v = 0;			/* keep compiler quiet */
		}

		if (v == curval)
			curlen++;
		else
		{
			if (curval >= 0)
			{
				if (nruns == cap)
				{
					cap *= 2;
					runs = (int32 *) repalloc(runs, cap * sizeof(int32));
				}
				runs[nruns++] = (curlen << 2) | curval;
			}
			curval = v;
			curlen = 1;
		}
	}
	if (curval >= 0)
	{
		if (nruns == cap)
		{
			cap *= 2;
			runs = (int32 *) repalloc(runs, cap * sizeof(int32));
		}
		runs[nruns++] = (curlen << 2) | curval;
	}

	return gt_from_runs(r.chrom, r.start, span, runs, nruns);
}

PG_FUNCTION_INFO_V1(genotype_in);
Datum
genotype_in(PG_FUNCTION_ARGS)
{
	return (gt_parse(PG_GETARG_CSTRING(0)));
}

PG_FUNCTION_INFO_V1(genotype_out);
Datum
genotype_out(PG_FUNCTION_ARGS)
{
	Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));
	StringInfoData buf;
	int32		i;

	initStringInfo(&buf);
	if (g->len == 1)
		appendStringInfo(&buf, "%d:%d ", g->chrom, g->start);
	else
		appendStringInfo(&buf, "%d:%d-%d ", g->chrom, g->start,
						 (int32) ((int64) g->start + g->len - 1));

	for (i = 0; i < g->nruns; i++)
	{
		int32		e = g->runs[i];
		int32		rl = e >> 2;
		int			v = e & 3;
		char		c = (v == 3) ? '?' : (char) ('0' + v);
		int32		j;

		for (j = 0; j < rl; j++)
			appendStringInfoChar(&buf, c);
	}

	PG_RETURN_CSTRING(buf.data);
}

/* cast helper: text -> genotype */
PG_FUNCTION_INFO_V1(genotype_from_text);
Datum
genotype_from_text(PG_FUNCTION_ARGS)
{
	text	   *t = PG_GETARG_TEXT_PP(0);
	return (gt_parse(text_to_cstring(t)));
}

PG_FUNCTION_INFO_V1(gt_region);
Datum
gt_region(PG_FUNCTION_ARGS)
{
	Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));

	return (region_make_datum(g->chrom, g->start,
									  (int32) ((int64) g->start + g->len - 1)));
}

PG_FUNCTION_INFO_V1(gt_length);
Datum
gt_length(PG_FUNCTION_ARGS)
{
	Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));
	PG_RETURN_INT32(g->len);
}

/* value at an absolute chromosome position; NULL for '?' */
PG_FUNCTION_INFO_V1(gt_get);
Datum
gt_get(PG_FUNCTION_ARGS)
{
	Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));
	int32		pos = PG_GETARG_INT32(1);
	int32		off;
	int32		i;
	int64		acc = 0;

	if (pos < g->start || (int64) pos > (int64) g->start + g->len - 1)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_PARAMETER_VALUE),
				 errmsg("get: position %d is outside the genotype region %d:%d-%d",
						pos, g->chrom, g->start,
						(int32) ((int64) g->start + g->len - 1))));

	off = pos - g->start;
	for (i = 0; i < g->nruns; i++)
	{
		int32		e = g->runs[i];
		int32		rl = e >> 2;

		if (off < acc + rl)
		{
			int			v = e & 3;

			if (v == 3)
				PG_RETURN_NULL();
			return Int16GetDatum((int16) v);
		}
		acc += rl;
	}

	ereport(ERROR,
			(errcode(ERRCODE_INTERNAL_ERROR),
			 errmsg("genotype runs do not cover the region")));
	PG_RETURN_NULL();
}

/* check that every position of g in [gs,ge) (offsets rel. to g->start) equals val */
static bool
gt_span_all_val(const Gt *g, int64 gs, int64 ge, int val)
{
	int64		pos = 0;
	int32		i;

	for (i = 0; i < g->nruns; i++)
	{
		int32		e = g->runs[i];
		int32		rl = e >> 2;
		int64		rend = pos + rl;

		if (rend > gs && pos < ge)
		{
			if ((e & 3) != val)
				return false;
		}
		pos = rend;
		if (pos >= ge)
			break;
	}
	return true;
}

PG_FUNCTION_INFO_V1(gt_substr);
Datum
gt_substr(PG_FUNCTION_ARGS)
{
	Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));
	Region	   *r = region_dataptr(PG_GETARG_DATUM(1));
	int32		newlen;
	int64		gs;
	int64		ge;
	int32	   *runs;
	int32		nruns = 0;
	int32		cap = 16;
	int32		i;
	int64		pos = 0;
	int			curval = -1;
	int64		curlen = 0;

	if (r->chrom != g->chrom ||
		r->start < g->start ||
		(int64) r->end > (int64) g->start + g->len - 1)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_PARAMETER_VALUE),
				 errmsg("substr: region %d:%d-%d is not inside the genotype region %d:%d-%d",
						r->chrom, r->start, r->end,
						g->chrom, g->start,
						(int32) ((int64) g->start + g->len - 1))));

	newlen = r->end - r->start + 1;
	gs = r->start - g->start;
	ge = gs + newlen;

	runs = (int32 *) palloc(cap * sizeof(int32));

	for (i = 0; i < g->nruns; i++)
	{
		int32		e = g->runs[i];
		int32		rl = e >> 2;
		int			v = e & 3;
		int64		rend = pos + rl;
		int64		lo = Max(pos, gs);
		int64		hi = Min(rend, ge);

		if (hi > lo)
		{
			int64		olen = hi - lo;

			if (v == curval)
				curlen += olen;
			else
			{
				if (curval >= 0)
				{
					if (nruns == cap)
					{
						cap *= 2;
						runs = (int32 *) repalloc(runs, cap * sizeof(int32));
					}
					runs[nruns++] = (int32) ((curlen << 2) | curval);
				}
				curval = v;
				curlen = olen;
			}
		}
		pos = rend;
		if (pos >= ge)
			break;
	}
	if (curval >= 0)
	{
		if (nruns == cap)
		{
			cap *= 2;
			runs = (int32 *) repalloc(runs, cap * sizeof(int32));
		}
		runs[nruns++] = (int32) ((curlen << 2) | curval);
	}

	return (gt_from_runs(r->chrom, r->start, newlen, runs, nruns));
}

/* counts(g) -> TABLE(n0,n1,n2,nq) : single-row SRF */
PG_FUNCTION_INFO_V1(gt_counts);
Datum
gt_counts(PG_FUNCTION_ARGS)
{
	FuncCallContext *funcctx;

	if (SRF_IS_FIRSTCALL())
	{
		Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));
		TupleDesc	tupdesc;
		Datum		values[4];
		bool		nulls[4] = {false, false, false, false};
		HeapTuple	tuple;
		int64		c[4] = {0, 0, 0, 0};
		int32		i;

		funcctx = SRF_FIRSTCALL_INIT();

		for (i = 0; i < g->nruns; i++)
		{
			int32		e = g->runs[i];
			c[e & 3] += (int64) (e >> 2);
		}

		if (get_call_result_type(fcinfo, NULL, &tupdesc) != TYPEFUNC_COMPOSITE)
			elog(ERROR, "return type of counts must be a composite type");
		BlessTupleDesc(tupdesc);

		values[0] = Int32GetDatum((int32) c[0]);
		values[1] = Int32GetDatum((int32) c[1]);
		values[2] = Int32GetDatum((int32) c[2]);
		values[3] = Int32GetDatum((int32) c[3]);

		tuple = heap_form_tuple(tupdesc, values, nulls);
		SRF_RETURN_NEXT(funcctx, HeapTupleGetDatum(tuple));
	}

	funcctx = SRF_PERCALL_SETUP();
	SRF_RETURN_DONE(funcctx);
}

/* g @> p : anchored pattern match */
PG_FUNCTION_INFO_V1(gt_contains);
Datum
gt_contains(PG_FUNCTION_ARGS)
{
	Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));
	Gt		   *p = gt_dataptr(PG_GETARG_DATUM(1));
	int64		poff = 0;
	int32		i;

	/* region of p must lie inside region of g */
	if (p->chrom != g->chrom ||
		p->start < g->start ||
		(int64) p->start + p->len > (int64) g->start + g->len)
		PG_RETURN_BOOL(false);

	for (i = 0; i < p->nruns; i++)
	{
		int32		e = p->runs[i];
		int32		pl = e >> 2;
		int			pv = e & 3;

		if (pv != 3) /* '?' in the pattern matches anything */
		{
			int64		gs = (int64) p->start + poff - g->start;
			int64		ge = gs + pl;

			if (!gt_span_all_val(g, gs, ge, pv))
				PG_RETURN_BOOL(false);
		}
		poff += pl;
	}

	PG_RETURN_BOOL(true);
}

/* build a genotype from two dna copies and the reference */
PG_FUNCTION_INFO_V1(genotype_build);
Datum
genotype_build(PG_FUNCTION_ARGS)
{
	Dna		   *c1 = dna_dataptr(PG_GETARG_DATUM(0));
	Dna		   *c2 = dna_dataptr(PG_GETARG_DATUM(1));
	Dna		   *ref = dna_dataptr(PG_GETARG_DATUM(2));
	int32	   *runs;
	int32		nruns = 0;
	int32		cap = 16;
	int			curval = -1;
	int32		curlen = 0;
	int32		i;

	if (c1->chrom != c2->chrom || c1->chrom != ref->chrom ||
		c1->start != c2->start || c1->start != ref->start ||
		c1->len != c2->len || c1->len != ref->len)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_PARAMETER_VALUE),
				 errmsg("genotype: the two copies and the reference must cover the same region")));

	runs = (int32 *) palloc(cap * sizeof(int32));

	for (i = 0; i < c1->len; i++)
	{
		int			a = dna_letter(c1, i);
		int			b = dna_letter(c2, i);
		int			r = dna_letter(ref, i);
		int			v;

		if (a == 4 || b == 4 || r == 4)
			v = 3;				/* '?' : a copy (or the ref) is unreadable */
		else
			v = (a != r) + (b != r);

		if (v == curval)
			curlen++;
		else
		{
			if (curval >= 0)
			{
				if (nruns == cap)
				{
					cap *= 2;
					runs = (int32 *) repalloc(runs, cap * sizeof(int32));
				}
				runs[nruns++] = (curlen << 2) | curval;
			}
			curval = v;
			curlen = 1;
		}
	}
	if (curval >= 0)
	{
		if (nruns == cap)
		{
			cap *= 2;
			runs = (int32 *) repalloc(runs, cap * sizeof(int32));
		}
		runs[nruns++] = (curlen << 2) | curval;
	}

	return (gt_from_runs(c1->chrom, c1->start, c1->len, runs, nruns));
}

/* value equality for dna and genotype (canonical encodings -> memcmp) */
static bool
varlena_value_eq(Datum a, Datum b)
{
	struct varlena *da = (struct varlena *) PG_DETOAST_DATUM(a);
	struct varlena *db = (struct varlena *) PG_DETOAST_DATUM(b);
	bool		eq;

	eq = VARSIZE(da) == VARSIZE(db) &&
		memcmp(VARDATA(da), VARDATA(db), VARSIZE(da) - VARHDRSZ) == 0;

	if ((Pointer) da != DatumGetPointer(a))
		pfree(da);
	if ((Pointer) db != DatumGetPointer(b))
		pfree(db);
	return eq;
}

PG_FUNCTION_INFO_V1(dna_eq);
Datum
dna_eq(PG_FUNCTION_ARGS)
{
	PG_RETURN_BOOL(varlena_value_eq(PG_GETARG_DATUM(0),
									PG_GETARG_DATUM(1)));
}

PG_FUNCTION_INFO_V1(gt_eq);
Datum
gt_eq(PG_FUNCTION_ARGS)
{
	PG_RETURN_BOOL(varlena_value_eq(PG_GETARG_DATUM(0),
									PG_GETARG_DATUM(1)));
}

/*
 * Hash support for the default hash opclasses of the three types.
 * The equality operators use memcmp on the canonical detoasted bytes,
 * so hashing those very same bytes is consistent with equality.
 */
static uint32
varlena_hash(Datum d)
{
	struct varlena *v = (struct varlena *) PG_DETOAST_DATUM_PACKED(d);
	uint32		h = hash_bytes((const unsigned char *) VARDATA_ANY(v),
							   VARSIZE_ANY_EXHDR(v));

	if ((Pointer) v != DatumGetPointer(d))
		pfree(v);
	return h;
}

PG_FUNCTION_INFO_V1(region_hash);
Datum
region_hash(PG_FUNCTION_ARGS)
{
	PG_RETURN_UINT32(varlena_hash(PG_GETARG_DATUM(0)));
}

PG_FUNCTION_INFO_V1(dna_hash);
Datum
dna_hash(PG_FUNCTION_ARGS)
{
	PG_RETURN_UINT32(varlena_hash(PG_GETARG_DATUM(0)));
}

PG_FUNCTION_INFO_V1(gt_hash);
Datum
gt_hash(PG_FUNCTION_ARGS)
{
	PG_RETURN_UINT32(varlena_hash(PG_GETARG_DATUM(0)));
}

/* ================================================================== */
/* reference(dna) aggregate                                            */
/* ================================================================== */

/*
 * State: varlena { vl_len_, chrom, start, len, uint16 counts[len*4] }
 * counts[i*4 + letter] = number of copies with letter A/C/G/T at pos i.
 * N letters are ignored; a position is N in the result iff all counts are 0.
 */

typedef struct
{
	int32		vl_len_;
	int32		chrom;
	int32		start;
	int32		len;
	uint16		counts[FLEXIBLE_ARRAY_MEMBER];
} RefAccum;

PG_FUNCTION_INFO_V1(ref_accum);
Datum
ref_accum(PG_FUNCTION_ARGS)
{
	RefAccum  *state;
	Dna		   *d;
	int32		i;

	if (PG_ARGISNULL(0))
		state = NULL;
	else
		state = (RefAccum *) DatumGetPointer(PG_GETARG_DATUM(0));

	if (PG_ARGISNULL(1))
	{
		if (state == NULL)
			PG_RETURN_NULL();
		return (PointerGetDatum(state));
	}

	d = dna_dataptr(PG_GETARG_DATUM(1));

	if (state == NULL)
	{
		MemoryContext aggcontext;
		MemoryContext oldcontext;
		int32		total = (int32) (offsetof(RefAccum, counts) +
								   (int64) d->len * 4 * sizeof(uint16));

		if (AggCheckCallContext(fcinfo, &aggcontext) != AGG_CONTEXT_AGGREGATE)
			elog(ERROR, "ref_accum called in non-aggregate context");
		oldcontext = MemoryContextSwitchTo(aggcontext);
		state = (RefAccum *) palloc0(total);
		SET_VARSIZE(state, total);
		state->chrom = d->chrom;
		state->start = d->start;
		state->len = d->len;
		MemoryContextSwitchTo(oldcontext);
	}
	else if (state->chrom != d->chrom || state->start != d->start ||
			 state->len != d->len)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_PARAMETER_VALUE),
				 errmsg("reference: all copies must cover the same region (%d:%d-%d vs %d:%d-%d)",
						state->chrom, state->start, (int32) ((int64) state->start + state->len - 1),
						d->chrom, d->start, (int32) ((int64) d->start + d->len - 1))));

	for (i = 0; i < d->len; i++)
	{
		int			c = dna_letter(d, i);

		if (c < 4)
			state->counts[i * 4 + c]++;
	}

	return (PointerGetDatum(state));
}

PG_FUNCTION_INFO_V1(ref_combine);
Datum
ref_combine(PG_FUNCTION_ARGS)
{
	RefAccum  *s1;
	RefAccum  *s2;
	int32		i;
	int32		total;

	if (PG_ARGISNULL(0))
		s1 = NULL;
	else
		s1 = (RefAccum *) DatumGetPointer(PG_GETARG_DATUM(0));

	if (PG_ARGISNULL(1))
		s2 = NULL;
	else
		s2 = (RefAccum *) DatumGetPointer(PG_GETARG_DATUM(1));

	if (s1 == NULL)
	{
		if (s2 == NULL)
			PG_RETURN_NULL();
		return (PointerGetDatum(s2));
	}
	if (s2 == NULL)
		return (PointerGetDatum(s1));

	if (s1->chrom != s2->chrom || s1->start != s2->start ||
		s1->len != s2->len)
		ereport(ERROR,
				(errcode(ERRCODE_INVALID_PARAMETER_VALUE),
				 errmsg("reference: cannot combine states over different regions")));

	total = (int32) (s1->len * 4);
	for (i = 0; i < total; i++)
		s1->counts[i] += s2->counts[i];

	return (PointerGetDatum(s1));
}

PG_FUNCTION_INFO_V1(ref_final);
Datum
ref_final(PG_FUNCTION_ARGS)
{
	RefAccum  *state;
	uint8	   *codes;
	int32		i;

	if (PG_ARGISNULL(0))
		PG_RETURN_NULL();
	state = (RefAccum *) DatumGetPointer(PG_GETARG_DATUM(0));

	codes = (uint8 *) palloc(state->len);
	for (i = 0; i < state->len; i++)
	{
		uint16	   *c = &state->counts[i * 4];
		int			best = 0;
		int			j;

		for (j = 1; j < 4; j++)
		{
			if (c[j] > c[best])
				best = j;
		}
		/* all zero -> no copy readable -> N (code 4) */
		codes[i] = (c[0] == 0 && c[1] == 0 && c[2] == 0 && c[3] == 0) ?
			4 : (uint8) best;
	}

	return (dna_from_codes(state->chrom, state->start,
									state->len, codes));
}

PG_FUNCTION_INFO_V1(ref_serialize);
Datum
ref_serialize(PG_FUNCTION_ARGS)
{
	RefAccum  *state = (RefAccum *) DatumGetPointer(PG_GETARG_DATUM(0));
	bytea	   *result;
	int32		size = VARSIZE(state);

	result = (bytea *) palloc(VARHDRSZ + size);
	SET_VARSIZE(result, VARHDRSZ + size);
	memcpy(VARDATA(result), state, size);

	PG_RETURN_BYTEA_P(result);
}

PG_FUNCTION_INFO_V1(ref_deserialize);
Datum
ref_deserialize(PG_FUNCTION_ARGS)
{
	/* arg1 (internal) is the current state slot, unused; arg0 is the data */
	bytea	   *in = PG_GETARG_BYTEA_PP(0);
	int32		size = VARSIZE_ANY(in) - VARHDRSZ;
	RefAccum  *state;
	MemoryContext aggcontext;
	MemoryContext oldcontext;

	if (AggCheckCallContext(fcinfo, &aggcontext) != AGG_CONTEXT_AGGREGATE)
		elog(ERROR, "ref_deserialize called in non-aggregate context");
	oldcontext = MemoryContextSwitchTo(aggcontext);
	state = (RefAccum *) palloc(size);
	MemoryContextSwitchTo(oldcontext);
	memcpy(state, VARDATA_ANY(in), size);

	return (PointerGetDatum(state));
}

/* ================================================================== */
/* genetic_distance(g1,g2) aggregate                                   */
/* ================================================================== */

typedef struct
{
	double		sum;
	int64		count;
} DistState;

/* accumulate |a-b| over positions where both are known, over the overlap */
static void
gt_dist_accum(DistState *st, Gt *a, Gt *b)
{
	int32		is;
	int64		ie;
	int32		oa;
	int32		ob;
	int32		ia = 0;
	int32		ib = 0;
	int64		ra = 0;
	int64		rb = 0;

	if (a->chrom != b->chrom)
		return;

	is = Max(a->start, b->start);
	ie = Min((int64) a->start + a->len,
			 (int64) b->start + b->len); /* exclusive */
	if (is >= ie)
		return;

	oa = is - a->start;
	ob = is - b->start;

	/* advance run pointers to the runs containing the overlap start */
	while (ia < a->nruns)
	{
		int32		rl = a->runs[ia] >> 2;

		if (ra + rl > oa)
			break;
		ra += rl;
		ia++;
	}
	while (ib < b->nruns)
	{
		int32		rl = b->runs[ib] >> 2;

		if (rb + rl > ob)
			break;
		rb += rl;
		ib++;
	}

	while (ia < a->nruns && ib < b->nruns)
	{
		int32		ea = a->runs[ia];
		int32		eb = b->runs[ib];
		int32		la = ea >> 2;
		int32		lb = eb >> 2;
		int			va = ea & 3;
		int			vb = eb & 3;
		int64		aend = ra + la;
		int64		bend = rb + lb;
		int64		lo = Max(ra, rb);
		int64		hi = Min(aend, bend);

		if (hi > lo && va != 3 && vb != 3)
		{
			st->sum += (double) abs(va - vb) * (double) (hi - lo);
			st->count += hi - lo;
		}

		if (aend < bend)
		{
			ra = aend;
			ia++;
		}
		else if (bend < aend)
		{
			rb = bend;
			ib++;
		}
		else
		{
			ra = aend;
			rb = bend;
			ia++;
			ib++;
		}
	}
}

PG_FUNCTION_INFO_V1(dist_accum);
Datum
dist_accum(PG_FUNCTION_ARGS)
{
	DistState  *state;

	if (PG_ARGISNULL(0))
		state = NULL;
	else
		state = (DistState *) DatumGetPointer(PG_GETARG_DATUM(0));

	if (state == NULL)
	{
		MemoryContext aggcontext;
		MemoryContext oldcontext;

		if (AggCheckCallContext(fcinfo, &aggcontext) != AGG_CONTEXT_AGGREGATE)
			elog(ERROR, "dist_accum called in non-aggregate context");
		oldcontext = MemoryContextSwitchTo(aggcontext);
		state = (DistState *) palloc0(sizeof(DistState));
		MemoryContextSwitchTo(oldcontext);
	}

	if (!PG_ARGISNULL(1) && !PG_ARGISNULL(2))
	{
		Gt		   *g1 = gt_dataptr(PG_GETARG_DATUM(1));
		Gt		   *g2 = gt_dataptr(PG_GETARG_DATUM(2));

		gt_dist_accum(state, g1, g2);
	}

	return (PointerGetDatum(state));
}

PG_FUNCTION_INFO_V1(dist_combine);
Datum
dist_combine(PG_FUNCTION_ARGS)
{
	DistState  *s1;
	DistState  *s2;

	if (PG_ARGISNULL(0))
		s1 = NULL;
	else
		s1 = (DistState *) DatumGetPointer(PG_GETARG_DATUM(0));

	if (PG_ARGISNULL(1))
		s2 = NULL;
	else
		s2 = (DistState *) DatumGetPointer(PG_GETARG_DATUM(1));

	if (s1 == NULL)
	{
		if (s2 == NULL)
			PG_RETURN_NULL();
		return (PointerGetDatum(s2));
	}
	if (s2 == NULL)
		return (PointerGetDatum(s1));

	s1->sum += s2->sum;
	s1->count += s2->count;

	return (PointerGetDatum(s1));
}

PG_FUNCTION_INFO_V1(dist_final);
Datum
dist_final(PG_FUNCTION_ARGS)
{
	DistState  *state;

	if (PG_ARGISNULL(0))
		PG_RETURN_NULL();
	state = (DistState *) DatumGetPointer(PG_GETARG_DATUM(0));

	if (state->count == 0)
		PG_RETURN_NULL();

	PG_RETURN_FLOAT8(state->sum / (2.0 * (double) state->count));
}

PG_FUNCTION_INFO_V1(dist_serialize);
Datum
dist_serialize(PG_FUNCTION_ARGS)
{
	DistState  *state = (DistState *) DatumGetPointer(PG_GETARG_DATUM(0));
	bytea	   *result = (bytea *) palloc(VARHDRSZ + sizeof(DistState));

	SET_VARSIZE(result, VARHDRSZ + sizeof(DistState));
	memcpy(VARDATA(result), state, sizeof(DistState));

	PG_RETURN_BYTEA_P(result);
}

PG_FUNCTION_INFO_V1(dist_deserialize);
Datum
dist_deserialize(PG_FUNCTION_ARGS)
{
	/* arg1 (internal) is the current state slot, unused; arg0 is the data */
	bytea	   *in = PG_GETARG_BYTEA_PP(0);
	DistState  *state;
	MemoryContext aggcontext;
	MemoryContext oldcontext;

	if (AggCheckCallContext(fcinfo, &aggcontext) != AGG_CONTEXT_AGGREGATE)
		elog(ERROR, "dist_deserialize called in non-aggregate context");
	oldcontext = MemoryContextSwitchTo(aggcontext);
	state = (DistState *) palloc(sizeof(DistState));
	MemoryContextSwitchTo(oldcontext);
	memcpy(state, VARDATA_ANY(in), sizeof(DistState));

	return (PointerGetDatum(state));
}

/* ================================================================== */
/* GIN opclass for genotype @>                                         */
/*                                                                     */
/* Keys are bytea values {int32 chrom, int32 pos, int32 val}.          */
/* A genotype emits one key per position whose value is 1 or 2          */
/* (the only values a pattern can require that we can index).           */
/* A pattern emits the same keys for its own 1/2 positions; positions   */
/* with 0 or ? cannot be expressed as positive keys and are left to     */
/* the heap recheck. If the pattern has no 1/2 positions we scan the    */
/* whole index (GIN_SEARCH_MODE_ALL) so no row is ever missed.          */
/* ================================================================== */

#define GT_KEY_SIZE	12

static bytea *
gt_make_key(int32 chrom, int32 pos, int32 val)
{
	bytea	   *k = (bytea *) palloc(VARHDRSZ + GT_KEY_SIZE);
	int32	   *p = (int32 *) VARDATA(k);

	SET_VARSIZE(k, VARHDRSZ + GT_KEY_SIZE);
	p[0] = chrom;
	p[1] = pos;
	p[2] = val;
	return k;
}

/* extract (chrom,pos,val) keys for all positions with val 1 or 2 */
static Datum *
gt_extract_keys(Gt *g, int32 *nkeys)
{
	int64		nk = 0;
	Datum	   *keys;
	int64		idx = 0;
	int32		i;
	int64		pos;

	for (i = 0; i < g->nruns; i++)
	{
		int32		e = g->runs[i];
		int			v = e & 3;

		if (v == 1 || v == 2)
			nk += (int64) (e >> 2);
	}

	if (nk == 0)
	{
		*nkeys = 0;
		return NULL;
	}
	if (nk > INT32_MAX)
		ereport(ERROR, (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
					 errmsg("genotype has too many indexed positions")));

	keys = (Datum *) palloc(sizeof(Datum) * nk);
	pos = g->start;

	for (i = 0; i < g->nruns; i++)
	{
		int32		e = g->runs[i];
		int32		rl = e >> 2;
		int			v = e & 3;
		int32		j;

		if (v == 1 || v == 2)
		{
			for (j = 0; j < rl; j++)
				keys[idx++] = PointerGetDatum(gt_make_key(g->chrom,
													   (int32) (pos + j), v));
		}
		pos += rl;
	}

	*nkeys = (int32) nk;
	return keys;
}

PG_FUNCTION_INFO_V1(gen_key_cmp);
Datum
gen_key_cmp(PG_FUNCTION_ARGS)
{
	bytea	   *a = PG_GETARG_BYTEA_PP(0);
	bytea	   *b = PG_GETARG_BYTEA_PP(1);
	int32		la = VARSIZE_ANY_EXHDR(a);
	int32		lb = VARSIZE_ANY_EXHDR(b);
	int32		m = Min(la, lb);
	int			c;

	c = (m > 0) ? memcmp(VARDATA_ANY(a), VARDATA_ANY(b), m) : 0;
	if (c != 0)
		PG_RETURN_INT32(c);
	PG_RETURN_INT32(la - lb);
}

PG_FUNCTION_INFO_V1(gen_extract_value);
Datum
gen_extract_value(PG_FUNCTION_ARGS)
{
	Gt		   *g = gt_dataptr(PG_GETARG_DATUM(0));
	int32	   *nkeys = (int32 *) PG_GETARG_POINTER(1);
	Datum	   *keys = gt_extract_keys(g, nkeys);

	PG_RETURN_POINTER(keys);
}

PG_FUNCTION_INFO_V1(gen_extract_query);
Datum
gen_extract_query(PG_FUNCTION_ARGS)
{
	Gt		   *p = gt_dataptr(PG_GETARG_DATUM(0));
	int32	   *nkeys = (int32 *) PG_GETARG_POINTER(1);
	StrategyNumber strategy = PG_GETARG_UINT16(2);
	/* bool  **pmatch = (bool **) PG_GETARG_POINTER(3); */
	/* Pointer **extra_data = (Pointer **) PG_GETARG_POINTER(4); */
	/* bool  **nullFlags = (bool **) PG_GETARG_POINTER(5); */
	int32	   *searchMode = (int32 *) PG_GETARG_POINTER(6);
	Datum	   *keys;

	if (strategy != 1)
		elog(ERROR, "gen_extract_query: unsupported strategy %d", (int) strategy);

	keys = gt_extract_keys(p, nkeys);

	if (*nkeys == 0)
		*searchMode = GIN_SEARCH_MODE_ALL;

	PG_RETURN_POINTER(keys);
}

PG_FUNCTION_INFO_V1(gen_consistent);
Datum
gen_consistent(PG_FUNCTION_ARGS)
{
	bool	   *check = (bool *) PG_GETARG_POINTER(0);
	StrategyNumber strategy = PG_GETARG_UINT16(1);
	/* Datum query = PG_GETARG_DATUM(2); */
	int32		nkeys = PG_GETARG_INT32(3);
	/* Pointer *extra_data = (Pointer *) PG_GETARG_POINTER(4); */
	bool	   *recheck = (bool *) PG_GETARG_POINTER(5);
	int32		i;

	/* the index only sees the 1/2-position keys; region containment and
	 * 0-constraints always need the heap tuple */
	*recheck = true;

	if (strategy != 1)
		PG_RETURN_BOOL(false);

	for (i = 0; i < nkeys; i++)
	{
		if (!check[i])
			PG_RETURN_BOOL(false);
	}

	PG_RETURN_BOOL(true);
}
