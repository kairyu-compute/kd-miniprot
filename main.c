#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mppriv.h"
#include "ketopt.h"
#include "vizslaprot_io.h"

static ko_longopt_t long_options[] = {
	{ "gff",             ko_no_argument,       301 },
	{ "xdrop",           ko_required_argument, 302 },
	{ "outn",            ko_required_argument, 303 },
	{ "gff-only",        ko_no_argument,       304 },
	{ "gff-delim",       ko_required_argument, 305 },
	{ "J2",              ko_required_argument, 306 },
	{ "gtf",             ko_no_argument,       307 },
	{ "outs",            ko_required_argument, 308 },
	{ "max-skip",        ko_required_argument, 309 },
	{ "no-pre-chain",    ko_no_argument,       310 },
	{ "aln",             ko_no_argument,       311 },
	{ "max-intron-out",  ko_required_argument, 312 },
	{ "outc",            ko_required_argument, 313 },
	{ "ie-coef",         ko_required_argument, 314 },
	{ "trans",           ko_no_argument,       315 },
	{ "no-cs",           ko_no_argument,       316 },
	{ "spsc",            ko_required_argument, 317 },
	{ "spsc0",           ko_required_argument, 318 },
	{ "spsc-max",        ko_required_argument, 319 },
	{ "memory-budget",   ko_required_argument, 320 },
	{ "version",         ko_no_argument,       401 },
	{ "no-kalloc",       ko_no_argument,       501 },
	{ "dbg-qname",       ko_no_argument,       502 },
	{ "dbg-no-refine",   ko_no_argument,       503 },
	{ "dbg-aflt",        ko_no_argument,       504 },
	{ "dbg-anchor",      ko_no_argument,       505 },
	{ "dbg-chain",       ko_no_argument,       506 },
	{ 0, 0, 0 }
};

static int vp_streq_ci(const char *a, const char *b)
{
	while (*a && *b) {
		if (tolower((unsigned char)*a) != tolower((unsigned char)*b))
			return 0;
		++a;
		++b;
	}
	return (*a == '\0' && *b == '\0');
}

static int vizslaprot_parse_mem_budget(const char *str, uint64_t *out_bytes)
{
	double val;
	char *end = 0;
	uint64_t mult = 1;

	if (!str || !*str) return -1;
	val = strtod(str, &end);
	if (end == str || !isfinite(val) || val <= 0.0) return -1;
	while (*end && isspace((unsigned char)*end)) ++end;

	if (*end == '\0' || vp_streq_ci(end, "b")) {
		mult = 1ULL;
	} else if (vp_streq_ci(end, "k") || vp_streq_ci(end, "kb") || vp_streq_ci(end, "kib")) {
		mult = 1ULL << 10;
	} else if (vp_streq_ci(end, "m") || vp_streq_ci(end, "mb") || vp_streq_ci(end, "mib")) {
		mult = 1ULL << 20;
	} else if (vp_streq_ci(end, "g") || vp_streq_ci(end, "gb") || vp_streq_ci(end, "gib")) {
		mult = 1ULL << 30;
	} else if (vp_streq_ci(end, "t") || vp_streq_ci(end, "tb") || vp_streq_ci(end, "tib")) {
		mult = 1ULL << 40;
	} else {
		return -1;
	}
	if (val * (double)mult > (double)UINT64_MAX) return -1;
	*out_bytes = (uint64_t)(val * (double)mult + 0.5);
	return *out_bytes > 0 ? 0 : -1;
}

static void vizslaprot_estimate_mem(int64_t g_len, int32_t n_ctg, int64_t max_ctg, const mp_idxopt_t *io,
	int32_t n_threads, int64_t mini_batch_size, uint64_t *out_peak, uint64_t *out_index)
{
	uint64_t mem_nt = (uint64_t)((g_len + 1) >> 1) + (uint64_t)n_ctg * 64ULL;
	uint64_t mem_ki = 8ULL * (uint64_t)mp_n_bucket(io);
	double div_m = io->mod_bit > 0 ? (double)(1ULL << (io->mod_bit - 1)) : 0.5;
	uint64_t est_nkb = (uint64_t)((double)g_len * 0.55 / div_m);
	uint64_t mem_kb = 4ULL * est_nkb;
	uint64_t mem_index = mem_nt + mem_ki + mem_kb;
	int32_t w = n_threads < (n_ctg * 2) ? n_threads : (n_ctg * 2);
	double per_worker;
	uint64_t phase1, phase2, map_rt, peak;

	if (w < 1) w = 1;
	per_worker = (double)max_ctg * (1.0 + 2.5 / div_m);
	phase1 = mem_nt + 8ULL * est_nkb + (uint64_t)((double)w * per_worker);
	phase2 = mem_nt + mem_ki + 13ULL * est_nkb + (4ULL << 20);
	map_rt = mem_index + (6ULL << 20) + (uint64_t)n_threads * (1536ULL << 10) + (uint64_t)(mini_batch_size > 0 ? mini_batch_size : 0) * 2ULL;

	peak = phase1 > phase2 ? phase1 : phase2;
	if (map_rt > peak) peak = map_rt;
	if (out_peak) *out_peak = peak;
	if (out_index) *out_index = mem_index;
}

static void vizslaprot_plan_mem_budget(uint64_t budget_bytes, const mp_ntdb_t *nt, mp_idxopt_t *io, mp_mapopt_t *mo,
	int32_t *n_threads_io, int user_set_M, int user_set_b, int user_set_t, int user_set_K)
{
	int32_t i, orig_M = io->mod_bit, orig_b = io->bbit, orig_t = *n_threads_io;
	int64_t max_ctg = 0, orig_K = mo->mini_batch_size;
	uint64_t peak_full = 0, idx_full = 0, est_peak = 0, est_idx = 0;
	double budget_mib = (double)budget_bytes / (1024.0 * 1024.0);
	double g_mb = (double)nt->l_seq / 1e6;

	for (i = 0; i < nt->n_ctg; ++i)
		if (nt->ctg[i].len > max_ctg) max_ctg = nt->ctg[i].len;

	/* Guarantee uint32_t block ID headroom on very large genomes */
	if (!user_set_b) {
		while (io->bbit < 16 && ((double)nt->l_seq * 2.0) / (double)(1ULL << io->bbit) > 2.0e9)
			++io->bbit;
	}

	vizslaprot_estimate_mem(nt->l_seq, nt->n_ctg, max_ctg, io, *n_threads_io, mo->mini_batch_size, &peak_full, &idx_full);
	if (peak_full <= budget_bytes) {
		if (mp_verbose >= 3) {
			fprintf(stderr,
				"[M::vizslaprot_budget] advisory budget=%.1f MiB, genome=%.2f Mb (%d contigs): "
				"fits at full sensitivity (-k %d -M %d -b %d -t %d -K %ld; est_peak=%.1f MiB, est_index=%.1f MiB; 0 sensitivity loss).\n",
				budget_mib, g_mb, nt->n_ctg, io->kmer, io->mod_bit, io->bbit, *n_threads_io,
				(long)mo->mini_batch_size, (double)peak_full / 1048576.0, (double)idx_full / 1048576.0);
		}
		return;
	}

	/* Step 1: Try lossless runtime reductions (query batch -K and worker threads -t) before reducing index density */
	if (!user_set_K && mo->mini_batch_size > 250000) {
		mo->mini_batch_size = budget_bytes < (128ULL << 20) ? 250000 : 500000;
	}
	vizslaprot_estimate_mem(nt->l_seq, nt->n_ctg, max_ctg, io, *n_threads_io, mo->mini_batch_size, &est_peak, &est_idx);
	if (est_peak > budget_bytes && !user_set_t && *n_threads_io > 1) {
		while (*n_threads_io > 1 && est_peak > budget_bytes) {
			int32_t next_t = *n_threads_io / 2;
			if (next_t < 1) next_t = 1;
			*n_threads_io = next_t;
			vizslaprot_estimate_mem(nt->l_seq, nt->n_ctg, max_ctg, io, *n_threads_io, mo->mini_batch_size, &est_peak, &est_idx);
		}
	}
	if (est_peak <= budget_bytes) {
		if (mp_verbose >= 2) {
			fprintf(stderr,
				"[M::vizslaprot_budget] advisory budget=%.1f MiB, genome=%.2f Mb (%d contigs): "
				"fits at full sensitivity after runtime scaling (-k %d -M %d -b %d -t %d->%d -K %ld->%ld; "
				"est_peak=%.1f MiB, est_index=%.1f MiB; 0 sensitivity loss).\n",
				budget_mib, g_mb, nt->n_ctg, io->kmer, io->mod_bit, io->bbit, orig_t, *n_threads_io,
				(long)orig_K, (long)mo->mini_batch_size, (double)est_peak / 1048576.0, (double)est_idx / 1048576.0);
		}
		return;
	}

	/* Step 2: Step modimiser bit -M upward (halves both ki table and kb posting list per step; cap auto-M at 4) */
	if (!user_set_M) {
		int32_t max_auto_M = io->kmer * MP_BITS_PER_AA - 14;
		if (max_auto_M > 4) max_auto_M = 4;
		if (max_auto_M < io->mod_bit) max_auto_M = io->mod_bit;
		while (io->mod_bit < max_auto_M && est_peak > budget_bytes) {
			++io->mod_bit;
			vizslaprot_estimate_mem(nt->l_seq, nt->n_ctg, max_ctg, io, *n_threads_io, mo->mini_batch_size, &est_peak, &est_idx);
		}
	}

	if (mp_verbose >= 2) {
		int32_t s_orig = 1 << orig_M;
		int32_t s_new = 1 << io->mod_bit;
		fprintf(stderr,
			"[M::vizslaprot_budget] advisory budget=%.1f MiB, genome=%.2f Mb (%d contigs): "
			"reduced index density required (-k %d -M %d->%d [sample rate 1/%d -> 1/%d], -b %d->%d, -t %d->%d, -K %ld->%ld; "
			"est_peak=%.1f MiB from %.1f MiB, est_index=%.1f MiB).\n",
			budget_mib, g_mb, nt->n_ctg, io->kmer, orig_M, io->mod_bit, s_orig, s_new,
			orig_b, io->bbit, orig_t, *n_threads_io, (long)orig_K, (long)mo->mini_batch_size,
			(double)est_peak / 1048576.0, (double)peak_full / 1048576.0, (double)est_idx / 1048576.0);
		fprintf(stderr,
			"[M::vizslaprot_budget] trade-off: raising -M cuts k-mer table and posting-list RAM by ~%dx "
			"but lowers seeding sensitivity on short exons and distant homologs (-b kept at %d because larger -b saves <0.1%% RAM on non-repetitive sequence while coarsening chaining bins).\n",
			io->mod_bit > orig_M ? (1 << (io->mod_bit - orig_M)) : 1, io->bbit);
		if (est_peak > budget_bytes) {
			int32_t n_parts = (int32_t)ceil((double)peak_full / (double)budget_bytes);
			if (n_parts < 2) n_parts = 2;
			fprintf(stderr,
				"[M::vizslaprot_budget] advisory warning: even at -M %d, est_peak=%.1f MiB exceeds budget=%.1f MiB. "
				"For full sensitivity (-M 1) within %.1f MiB, split the reference FASTA into >=%d partitions (<=%.1f Mb each) and merge alignments, or pre-build a .mpi index on a larger host.\n",
				io->mod_bit, (double)est_peak / 1048576.0, budget_mib, budget_mib, n_parts, g_mb / (double)n_parts);
		}
	}
}

static inline int64_t mp_parse_num2(const char *str, char **q)
{
	double x;
	char *p;
	x = strtod(str, &p);
	if (*p == 'G' || *p == 'g') x *= 1e9, ++p;
	else if (*p == 'M' || *p == 'm') x *= 1e6, ++p;
	else if (*p == 'K' || *p == 'k') x *= 1e3, ++p;
	if (q) *q = p;
	return (int64_t)(x + .499);
}

static inline int64_t mp_parse_num(const char *str)
{
	return mp_parse_num2(str, 0);
}

static void print_usage(FILE *fp, const mp_idxopt_t *io, const mp_mapopt_t *mo, int n_threads)
{
#ifdef VIZSLAPROT_BIN
	fprintf(fp, "Usage: vizslaprot [options] <ref.fa> <query.faa> [...]\n");
#else
	fprintf(fp, "Usage: miniprot [options] <ref.fa> <query.faa> [...]\n");
#endif
	fprintf(fp, "Options:\n");
	fprintf(fp, "  Indexing:\n");
	fprintf(fp, "    -k INT       k-mer size [%d]\n", io->kmer);
	fprintf(fp, "    -M INT       modimisers bit (sample rate = 1/2**M) [%d]\n", io->mod_bit);
	fprintf(fp, "    -L INT       min ORF length to index [%d]\n", io->min_aa_len);
	fprintf(fp, "    -T INT       NCBI translation table (1 through 33) [%d]\n", io->trans_code);
	fprintf(fp, "    -b INT       bits per block [%d]\n", io->bbit);
	fprintf(fp, "    -d FILE      save index to FILE []\n");
	fprintf(fp, "    --memory-budget SIZE  advisory RAM budget (e.g. 512M, 4G, 8G, 16G)\n");
	fprintf(fp, "  Mapping:\n");
	fprintf(fp, "    -S           no splicing (applying -G1k -J1k -e1k)\n");
	fprintf(fp, "    -c NUM       max k-mer occurrence [%d]\n", mo->max_occ);
	fprintf(fp, "    -G NUM       max intron size; override -I [200k]\n");
	fprintf(fp, "    -I           set max intron size to 3.6*sqrt(refLen)\n");
	fprintf(fp, "    -w FLOAT     weight of log gap penalty [%g]\n", mo->chn_coef_log);
	fprintf(fp, "    -n NUM       minimum number of syncmers in a chain [%d]\n", mo->min_chn_cnt);
	fprintf(fp, "    -m NUM       min chaining score [%d]\n", mo->min_chn_sc);
	fprintf(fp, "    -l INT       k-mer size for the second round of chaining [%d]\n", mo->kmer2);
	fprintf(fp, "    -e NUM       max extension for 2nd round of chaining and alignment [%d]\n", mo->max_ext);
	fprintf(fp, "    -p FLOAT     min secondary-to-primary score ratio [%g]\n", mo->pri_ratio);
	fprintf(fp, "    -N NUM       consider at most INT secondary alignments [%d]\n", mo->best_n);
	fprintf(fp, "  Alignment:\n");
//	fprintf(fp, "    -A           no alignment\n");
	fprintf(fp, "    -O INT       gap open penalty [%d]\n", mo->go);
	fprintf(fp, "    -E INT       gap extension (a k-long gap costs O+k*E) [%d]\n", mo->ge);
	fprintf(fp, "    -J INT       intron open penalty [%d]\n", mo->io);
	fprintf(fp, "    -F INT       penalty for frameshifts or in-frame stop codons [%d]\n", mo->fs);
	fprintf(fp, "    -C FLOAT     weight of splice penalty; 0 to ignore splice signals [%g]\n", mo->sp_scale);
	fprintf(fp, "    -B INT       bonus score for alignment reaching query ends [%d]\n", mo->end_bonus);
	fprintf(fp, "    -j INT       splice model: 2=vertebrate/insect, 1=general, 0=none (see manual) [%d]\n", mo->sp_model);
	fprintf(fp, "    --spsc=FILE  splice score file in format \"ctg offset +|- D|A score\" []\n");
	fprintf(fp, "    --spsc0=INT  splice score for sites not in --spsc [%d]\n", mo->sp_null_bonus);
	fprintf(fp, "  Input/output:\n");
	fprintf(fp, "    -t INT       number of threads [%d]\n", n_threads);
	fprintf(fp, "    --gff        output in the GFF3 format\n");
	fprintf(fp, "    --gtf        basic GTF output without detailed alignment\n");
	fprintf(fp, "    --aln        output residue alignment\n");
	fprintf(fp, "    --trans      output translated protein sequences (skipping frameshift)\n");
	fprintf(fp, "    -P STR       prefix for IDs in GFF3 [%s]\n", mo->gff_prefix);
	fprintf(fp, "    -u           print unmapped query proteins in PAF\n");
	fprintf(fp, "    --outn=NUM   output up to min{NUM,-N} alignments per query [%d]\n", mo->out_n);
	fprintf(fp, "    --outs=FLOAT output if score at least FLOAT*bestScore [%g]\n", mo->out_sim);
	fprintf(fp, "    --outc=FLOAT output if at least FLOAT fraction of query is aligned [%g]\n", mo->out_cov);
	fprintf(fp, "    -K NUM       query batch size [2M]\n");
}

int main(int argc, char *argv[])
{
	int32_t c, i, set_I = 0, set_G = 0, keep_io = 0, n_threads = 4;
	int user_set_M = 0, user_set_b = 0, user_set_t = 0, user_set_K = 0;
	const char *mem_budget_str = 0;
	uint64_t mem_budget_bytes = 0;
	ketopt_t o = KETOPT_INIT;
	mp_mapopt_t mo;
	mp_idxopt_t io;
	mp_idx_t *mi;
	char *fn_idx = 0, *fn_spsc = 0;

	mp_start();
	mp_mapopt_init(&mo);
	mp_idxopt_init(&io);
	while ((c = ketopt(&o, argc, argv, 1, "k:M:L:s:l:b:T:t:d:c:n:m:K:p:N:SAO:E:J:C:F:G:e:uB:P:w:j:g:I", long_options)) >= 0) {
		if (c == 'k') io.kmer = atoi(o.arg);
		else if (c == 'M') io.mod_bit = atoi(o.arg), user_set_M = 1;
		else if (c == 'L') io.min_aa_len = atoi(o.arg);
		else if (c == 'b') io.bbit = atoi(o.arg), user_set_b = 1;
		else if (c == 'T') io.trans_code = atoi(o.arg);
		else if (c == 'd') fn_idx = o.arg;
		else if (c == 't') n_threads = atoi(o.arg), user_set_t = 1;
		else if (c == 'l') mo.kmer2 = atoi(o.arg);
		else if (c == 'c') mo.max_occ = mp_parse_num(o.arg);
		else if (c == 'G') mo.bw = mo.max_intron = mp_parse_num(o.arg), set_G = 1;
		else if (c == 'I') set_I = 1;
		else if (c == 'n') mo.min_chn_cnt = mp_parse_num(o.arg);
		else if (c == 'm') mo.min_chn_sc = mp_parse_num(o.arg);
		else if (c == 'K') mo.mini_batch_size = mp_parse_num(o.arg), user_set_K = 1;
		else if (c == 'p') mo.pri_ratio = atof(o.arg);
		else if (c == 'N') mo.best_n = mp_parse_num(o.arg);
		else if (c == 'S') mo.flag |= MP_F_NO_SPLICE, mo.bw = mo.max_intron = mo.max_ext = 1000, mo.io = mo.io_end = 10000, set_G = 1;
		else if (c == 'A') mo.flag |= MP_F_NO_ALIGN;
		else if (c == 'O') mo.go = atoi(o.arg);
		else if (c == 'E') mo.ge = atoi(o.arg);
		else if (c == 'J') mo.io = atoi(o.arg), keep_io = 1;
		else if (c == 'C') mo.sp_scale = atof(o.arg);
		else if (c == 'F') mp_mapopt_set_fs(&mo, atoi(o.arg));
		else if (c == 'B') mo.end_bonus = atoi(o.arg);
		else if (c == 'e') mo.max_ext = mp_parse_num(o.arg);
		else if (c == 'P') mo.gff_prefix = o.arg;
		else if (c == 'u') mo.flag |= MP_F_SHOW_UNMAP;
		else if (c == 'w') mo.chn_coef_log = atof(o.arg);
		else if (c == 'j') mo.sp_model = atoi(o.arg);
		else if (c == 'g') mo.max_gap = mp_parse_num(o.arg);
		else if (c == 301) mo.flag |= MP_F_GFF; // --gff
		else if (c == 302) mo.xdrop = atoi(o.arg); // --xdrop
		else if (c == 303) mo.out_n = mp_parse_num(o.arg); // --outn
		else if (c == 308) mo.out_sim = atof(o.arg); // --outs
		else if (c == 304) mo.flag |= MP_F_GFF | MP_F_NO_PAF; // --gff-only
		else if (c == 305) mo.gff_delim = o.arg[0]; // --gff-delim
		else if (c == 306) mo.io_end = atoi(o.arg), keep_io = 1; // --J2
		else if (c == 307) mo.flag |= MP_F_GTF; // --gtf
		else if (c == 309) mo.max_chn_max_skip = mp_parse_num(o.arg); // --max-skip
		else if (c == 310) mo.flag |= MP_F_NO_PRE_CHAIN; // --no-pre-chain
		else if (c == 311) mo.flag |= MP_F_SHOW_RESIDUE; // --aln
		else if (c == 312) mo.max_intron_flank = (mp_parse_num(o.arg) + 1) / 2; // --max-intron-out
		else if (c == 313) mo.out_cov = atof(o.arg); // --outc
		else if (c == 314) mo.ie_coef = atof(o.arg); // --ie-coef
		else if (c == 315) mo.flag |= MP_F_SHOW_TRANS; // --trans
		else if (c == 316) mo.flag |= MP_F_NO_CS; // --no-cs
		else if (c == 317) fn_spsc = o.arg; // --spsc
		else if (c == 319) mo.sp_max_bonus = atoi(o.arg); // --spsc-max
		else if (c == 320) mem_budget_str = o.arg; // --memory-budget
		else if (c == 501) mp_dbg_flag |= MP_DBG_NO_KALLOC; // --no-kalloc
		else if (c == 502) mp_dbg_flag |= MP_DBG_QNAME; // --dbg-qname
		else if (c == 503) mp_dbg_flag |= MP_DBG_NO_REFINE; // --dbg-no-refine
		else if (c == 504) mp_dbg_flag |= MP_DBG_MORE_DP; // --dbg-aflt
		else if (c == 505) mp_dbg_flag |= MP_DBG_ANCHOR; // --dbg-anchor
		else if (c == 506) mp_dbg_flag |= MP_DBG_CHAIN; // --dbg-chain
		else if (c == 318) { // --spsc0
			int32_t s;
			s = atoi(o.arg);
			mo.sp_null_bonus = s < 0? s : -s;
		} else if (c == 's') {
			fprintf(stderr, "Option '-s' is deprecated.\n");
		} else if (c == 401) {
#ifdef VIZSLAPROT_BIN
			printf("vizslaprot %s (miniprot %s)\n", VIZSLAPROT_VERSION, MP_VERSION);
#else
			printf("%s\n", MP_VERSION);
#endif
			return 0;
		} else {
			fprintf(stderr, "[WARNING]\033[1;31m unrecognized option: %s\033[0m\n", argv[o.i-1]);
		}
	}
	if (mem_budget_str) {
		if (vizslaprot_parse_mem_budget(mem_budget_str, &mem_budget_bytes) < 0) {
			fprintf(stderr, "[ERROR]\033[1;31m invalid --memory-budget value '%s' (expected e.g. 512M, 4G, 8G, 16G)\033[0m\n", mem_budget_str);
			return 1;
		}
	}
	if (mp_mapopt_check(&mo) < 0) return 1;
	if (argc - o.ind == 0 || (argc - o.ind == 1 && fn_idx == 0)) {
		print_usage(stderr, &io, &mo, n_threads);
		return 1;
	}

	if (ns_make_tables(io.trans_code) < 0) {
		if (mp_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m failed to find translation table %d\033[0m\n", io.trans_code);
		return 1;
	}
	vizslaprot_io_set_config(n_threads, mem_budget_bytes);
	if (mem_budget_bytes > 0) {
		int64_t is_idx = mp_idx_is_idx_file(argv[o.ind]);
		if (is_idx < 0) {
			mi = 0;
		} else if (is_idx > 0) {
			mi = mp_idx_restore(argv[o.ind]);
			if (mi && mp_verbose >= 2) {
				uint64_t idx_bytes = (uint64_t)((mi->nt->l_seq + 1) >> 1) + 8ULL * (uint64_t)mp_n_bucket(&mi->opt) + 4ULL * (uint64_t)mi->n_kb;
				if (!user_set_K && idx_bytes + (uint64_t)mo.mini_batch_size * 2ULL > mem_budget_bytes && mo.mini_batch_size > 250000)
					mo.mini_batch_size = 250000;
				fprintf(stderr,
					"[M::vizslaprot_budget] advisory budget=%.1f MiB on prebuilt .mpi index (-k %d -M %d -b %d; index=%.1f MiB, -t %d, -K %ld): "
					"prebuilt index density is fixed; %s.\n",
					(double)mem_budget_bytes / 1048576.0, mi->opt.kmer, mi->opt.mod_bit, mi->opt.bbit,
					(double)idx_bytes / 1048576.0, n_threads, (long)mo.mini_batch_size,
					idx_bytes <= mem_budget_bytes ? "index fits within budget" : "index exceeds budget (re-index with higher -M or split FASTA)");
			}
		} else {
			mp_ntdb_t *nt = mp_ntseq_read(argv[o.ind]);
			if (nt == 0) {
				mi = 0;
			} else {
				vizslaprot_plan_mem_budget(mem_budget_bytes, nt, &io, &mo, &n_threads, user_set_M, user_set_b, user_set_t, user_set_K);
				vizslaprot_io_set_config(n_threads, mem_budget_bytes);
				mi = mp_idx_build_from_nt(nt, &io, n_threads);
			}
		}
	} else {
		mi = mp_idx_load(argv[o.ind], &io, n_threads);
	}
	if (mi == 0) {
		if (mp_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m failed to open/build the index\033[0m\n");
		return 1;
	}
	if (set_I && !set_G) mp_mapopt_set_max_intron(&mo, mi->nt->l_seq);
	if (mp_verbose >= 3) mp_idx_print_stat(mi, mo.max_occ);
	if (fn_idx != 0) mp_idx_dump(fn_idx, mi);
	if (fn_spsc != 0) mp_set_spsc(fn_spsc, mi, &mo, keep_io);
	for (i = o.ind + 1; i < argc; ++i) {
		int32_t res = mp_map_file(mi, argv[i], &mo, n_threads);
		if (res != 0) {
			fprintf(stderr, "[M::%s] ERROR during mapping %s (check files exists and are amino acid fastas)\n", __func__, argv[i]);
			return 1;
		}
	}
	mp_idx_destroy(mi);

	if (mp_verbose >= 3) {
#ifdef VIZSLAPROT_BIN
		fprintf(stderr, "[M::%s] Version: vizslaprot %s (miniprot %s)\n", __func__, VIZSLAPROT_VERSION, MP_VERSION);
#else
		fprintf(stderr, "[M::%s] Version: %s\n", __func__, MP_VERSION);
#endif
		fprintf(stderr, "[M::%s] CMD:", __func__);
		for (i = 0; i < argc; ++i)
			fprintf(stderr, " %s", argv[i]);
		fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__, mp_realtime(), mp_cputime(), mp_peakrss() / 1024.0 / 1024.0 / 1024.0);
	}
	return 0;
}
