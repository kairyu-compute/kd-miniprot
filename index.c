#include <string.h>
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <fcntl.h>
#include <unistd.h>
#include "mppriv.h"
#include "kalloc.h"
#include "kvec-km.h"
#include "kthread.h"

#if defined(__GNUC__) || defined(__clang__)
#define MP_PREFETCH_RW(addr) __builtin_prefetch((addr), 1, 1)
#else
#define MP_PREFETCH_RW(addr) ((void)0)
#endif

uint32_t *mp_idx_boff(const mp_ntdb_t *db, int32_t bbit, uint32_t *n_boff)
{
	int32_t i;
	int64_t boff = 0;
	uint32_t *bo;
	bo = Kmalloc(0, uint32_t, db->n_ctg * 2 + 1);
	for (i = 0; i < db->n_ctg; ++i) {
		bo[i<<1|0] = boff;
		boff += (db->ctg[i].len + (1<<bbit) - 1) >> bbit;
		bo[i<<1|1] = boff;
		boff += (db->ctg[i].len + (1<<bbit) - 1) >> bbit;
	}
	assert(boff < UINT32_MAX);
	bo[db->n_ctg*2] = *n_boff = boff;
	return bo;
}

static int32_t mp_idx_block2pos_core(const uint32_t *a, uint32_t n_a, uint32_t b)
{
	int32_t st = 0, en = n_a - 1;
	if (b >= a[n_a]) return -1;
	while (st <= en) {
		int32_t mid = (st + en) / 2;
		if (a[mid] <= b && b < a[mid+1]) return mid;
		else if (b < a[mid]) en = mid - 1;
		else st = mid + 1;
	}
	return -2;
}

int32_t mp_idx_block2pos(const mp_idx_t *mi, uint32_t b)
{
	return mp_idx_block2pos_core(mi->bo, mi->nt->n_ctg * 2, b);
}

typedef struct {
	const mp_idx_t *mi;
	mp64_v *a;
} worker_aux_t;

static void build_worker(void *data, long j, int tid)
{
	worker_aux_t *aux = (worker_aux_t*)data;
	const mp_ntdb_t *nt = aux->mi->nt;
	const mp_idxopt_t *io = &aux->mi->opt;
	int64_t len;
	uint8_t *seq;
	mp64_v a = {0,0,0};
	(void)tid;
	seq = (uint8_t*)malloc((size_t)nt->ctg[j>>1].len);
	len = mp_ntseq_get(nt, j>>1, 0, -1, j&1, seq);
	mp_sketch_nt4(0, seq, len, io->min_aa_len, io->kmer, io->mod_bit, io->bbit, aux->mi->bo[j], &a);
	free(seq);
	if (a.n > 0) {
		uint64_t *trimmed = (uint64_t*)realloc(a.a, (size_t)a.n * sizeof(uint64_t));
		aux->a[j].a = trimmed ? trimmed : a.a;
		aux->a[j].m = aux->a[j].n = a.n;
	} else {
		free(a.a);
		aux->a[j].a = 0;
		aux->a[j].m = aux->a[j].n = 0;
	}
}

static int32_t bidx_lower_bound(const uint64_t *arr, int32_t n, uint32_t target_kmer)
{
	int32_t lo = 0, hi = n;
	while (lo < hi) {
		int32_t mid = lo + ((hi - lo) >> 1);
		if ((uint32_t)(arr[mid] >> 32) < target_kmer) lo = mid + 1;
		else hi = mid;
	}
	return lo;
}

typedef struct {
	mp_idx_t *mi;
	const mp64_v *a;
	int32_t n_a;
	int32_t n_part;
	uint32_t *k_bounds;  /* n_part + 1 entries */
	int32_t *splits;     /* n_a * (n_part + 1) entries */
	int64_t *part_tot;   /* n_part entries */
	int64_t *part_base;  /* n_part entries */
} bidx_par_t;

static void bidx_count_worker(void *data, long p, int tid)
{
	bidx_par_t *bp = (bidx_par_t*)data;
	int64_t *ki = bp->mi->ki;
	uint32_t k0 = bp->k_bounds[p], k1 = bp->k_bounds[p + 1], k;
	int32_t c, stride = bp->n_part + 1;
	int64_t tot = 0;
	(void)tid;

	memset(ki + k0, 0, (size_t)(k1 - k0) * sizeof(int64_t));
	for (c = 0; c < bp->n_a; ++c) {
		const uint64_t *arr = bp->a[c].a;
		int32_t lo = bp->splits[c * stride + p];
		int32_t hi = bp->splits[c * stride + p + 1];
		int32_t j;
		for (j = lo; j < hi; ++j) {
			if (j + 16 < hi) MP_PREFETCH_RW(&ki[arr[j + 16] >> 32]);
			++ki[arr[j] >> 32];
		}
	}
	for (k = k0; k < k1; ++k) {
		int64_t cnt = ki[k];
		ki[k] = tot;
		tot += cnt;
	}
	bp->part_tot[p] = tot;
}

static void bidx_scatter_worker(void *data, long p, int tid)
{
	bidx_par_t *bp = (bidx_par_t*)data;
	int64_t *ki = bp->mi->ki;
	uint32_t *kb = bp->mi->kb;
	uint32_t k0 = bp->k_bounds[p], k1 = bp->k_bounds[p + 1], k;
	int32_t c, stride = bp->n_part + 1;
	int64_t base = bp->part_base[p], tmp;
	(void)tid;

	if (base > 0) {
		for (k = k0; k < k1; ++k)
			ki[k] += base;
	}
	if (bp->part_tot[p] > 0) {
		for (c = 0; c < bp->n_a; ++c) {
			const uint64_t *arr = bp->a[c].a;
			int32_t lo = bp->splits[c * stride + p];
			int32_t hi = bp->splits[c * stride + p + 1];
			int32_t j;
			for (j = lo; j < hi; ++j) {
				if (j + 16 < hi) MP_PREFETCH_RW(&ki[arr[j + 16] >> 32]);
				kb[ki[arr[j] >> 32]++] = (uint32_t)arr[j];
			}
		}
		tmp = base;
		for (k = k0; k < k1; ++k) {
			int64_t t = tmp;
			tmp = ki[k];
			ki[k] = t;
		}
	}
}

static void build_bidx(const mp_idxopt_t *io, mp_idx_t *mi, mp64_v *a, int32_t n_threads)
{
	int32_t i, n_a = mi->nt->n_ctg * 2;
	uint32_t n_kmer = mp_n_bucket(io);

	if (n_threads > 1 && n_kmer >= 65536 && n_a > 0) {
		int32_t n_part = n_threads < 32 ? n_threads : 32;
		int32_t p, c, stride = n_part + 1;
		bidx_par_t bp;

		mi->ki = Kmalloc(0, int64_t, n_kmer);
		bp.mi = mi;
		bp.a = a;
		bp.n_a = n_a;
		bp.n_part = n_part;
		bp.k_bounds = Kmalloc(0, uint32_t, n_part + 1);
		bp.splits = Kmalloc(0, int32_t, (int64_t)n_a * stride);
		bp.part_tot = Kcalloc(0, int64_t, n_part);
		bp.part_base = Kcalloc(0, int64_t, n_part);

		for (p = 0; p < n_part; ++p)
			bp.k_bounds[p] = (uint32_t)(((uint64_t)n_kmer * (uint64_t)p) / (uint64_t)n_part);
		bp.k_bounds[n_part] = n_kmer;

		for (c = 0; c < n_a; ++c) {
			bp.splits[c * stride + 0] = 0;
			for (p = 1; p < n_part; ++p)
				bp.splits[c * stride + p] = bidx_lower_bound(a[c].a, a[c].n, bp.k_bounds[p]);
			bp.splits[c * stride + n_part] = a[c].n;
		}

		kt_for(n_part, bidx_count_worker, &bp, n_part);
		mi->n_kb = 0;
		for (p = 0; p < n_part; ++p) {
			bp.part_base[p] = mi->n_kb;
			mi->n_kb += bp.part_tot[p];
		}
		mi->kb = Kmalloc(0, uint32_t, mi->n_kb > 0 ? mi->n_kb : 1);
		kt_for(n_part, bidx_scatter_worker, &bp, n_part);

		for (c = 0; c < n_a; ++c) {
			free(a[c].a);
			a[c].a = 0;
		}
		free(bp.k_bounds);
		free(bp.splits);
		free(bp.part_tot);
		free(bp.part_base);
		return;
	}

	/* Single-threaded or small-table path with incremental free of a[i] */
	{
		int32_t j;
		int64_t tmp;
		uint32_t k;
		mi->ki = Kcalloc(0, int64_t, n_kmer);
		for (i = 0; i < n_a; ++i) {
			const mp64_v *b = &a[i];
			for (j = 0; j < b->n; ++j) {
				if (j + 16 < b->n) MP_PREFETCH_RW(&mi->ki[b->a[j + 16] >> 32]);
				++mi->ki[b->a[j] >> 32];
			}
		}
		for (k = 0, mi->n_kb = 0; k < n_kmer; ++k)
			mi->n_kb += mi->ki[k], mi->ki[k] = mi->n_kb - mi->ki[k];
		mi->kb = Kmalloc(0, uint32_t, mi->n_kb > 0 ? mi->n_kb : 1);
		for (i = 0; i < n_a; ++i) {
			mp64_v *b = &a[i];
			for (j = 0; j < b->n; ++j) {
				if (j + 16 < b->n) MP_PREFETCH_RW(&mi->ki[b->a[j + 16] >> 32]);
				mi->kb[mi->ki[b->a[j] >> 32]++] = (uint32_t)b->a[j];
			}
			free(b->a);
			b->a = 0;
		}
		for (k = 0, tmp = 0; k < n_kmer; ++k) {
			int64_t t = tmp;
			tmp = mi->ki[k];
			mi->ki[k] = t;
		}
	}
}

mp_idx_t *mp_idx_build_from_nt(mp_ntdb_t *nt, const mp_idxopt_t *io, int32_t n_threads)
{
	mp_idx_t *mi;
	worker_aux_t aux;
	int32_t nt_use = n_threads > 1 ? n_threads : 1;

	if (nt == 0) return 0;

	mi = Kcalloc(0, mp_idx_t, 1);
	mi->opt = *io;
	mi->nt = nt;
	mi->bo = mp_idx_boff(mi->nt, io->bbit, &mi->n_block);
	if (mp_verbose >= 3)
		fprintf(stderr, "[M::%s@%.3f*%.2f] %d blocks\n", "mp_idx_build", mp_realtime(), mp_percent_cpu(), mi->n_block);

	memset(&aux, 0, sizeof(aux));
	aux.mi = mi;
	aux.a = Kcalloc(0, mp64_v, nt->n_ctg * 2);
	kt_for(nt_use, build_worker, &aux, nt->n_ctg * 2);

	if (mp_verbose >= 3)
		fprintf(stderr, "[M::%s@%.3f*%.2f] collected syncmers\n", "mp_idx_build", mp_realtime(), mp_percent_cpu());
	build_bidx(io, mi, aux.a, nt_use);
	if (mp_verbose >= 3)
		fprintf(stderr, "[M::%s@%.3f*%.2f] %ld kmer-block pairs\n", "mp_idx_build", mp_realtime(), mp_percent_cpu(), (long)mi->n_kb);

	free(aux.a);
	return mi;
}

mp_idx_t *mp_idx_build(const char *fn, const mp_idxopt_t *io, int32_t n_threads)
{
	mp_ntdb_t *nt = mp_ntseq_read(fn);
	if (nt == 0) return 0;
	return mp_idx_build_from_nt(nt, io, n_threads);
}

void mp_idx_print_stat(const mp_idx_t *mi, int32_t max_occ)
{
	int64_t tot = 0, sum_large = 0;
	uint32_t i, n, n_occupied = 0, n_large = 0;
	n = mp_n_bucket(&mi->opt);
	for (i = 0; i < n - 1; ++i) {
		int64_t c = mi->ki[i+1] - mi->ki[i];
		if (c > 0) ++n_occupied;
		if (c > max_occ) ++n_large, sum_large += c;
		else tot += c;
	}
	fprintf(stderr, "[M::%s] %d distinct k-mers; mean occ of infrequent k-mers: %.2f; %d frequent k-mers accounting for %ld occurrences\n", __func__,
			n_occupied, (double)tot / (n_occupied - n_large), n_large, (long)sum_large);
}

void mp_idx_destroy(mp_idx_t *mi)
{
	if (mi == 0) return;
	mp_ntseq_destroy(mi->nt);
	free(mi->ki); free(mi->bo); free(mi->kb);
	free(mi);
}

/*
 * Index I/O
 */

int64_t mp_idx_is_idx_file(const char *fn)
{
	int fd, is_idx = 0;
	int64_t ret, off_end;
	char magic[4];

	if (strcmp(fn, "-") == 0) return 0; // read from pipe; not an index
	fd = open(fn, O_RDONLY);
	if (fd < 0) return -1; // error
#ifdef WIN32
	if ((off_end = _lseeki64(fd, 0, SEEK_END)) >= 4) {
		_lseeki64(fd, 0, SEEK_SET);
#else
	if ((off_end = lseek(fd, 0, SEEK_END)) >= 4) {
		lseek(fd, 0, SEEK_SET);
#endif // WIN32
		ret = read(fd, magic, 4);
		if (ret == 4 && strncmp(magic, MP_IDX_MAGIC, 3) == 0 && strncmp(magic, MP_IDX_MAGIC, 4) <= 0)
			is_idx = 1;
	}
	close(fd);
	return is_idx? off_end : 0;
}

int mp_idx_dump(const char *fn, const mp_idx_t *mi)
{
	FILE *fp;
	fp = strcmp(fn, "-") == 0? stdout : fopen(fn, "wb");
	if (fp == 0) return -1;
	fwrite(MP_IDX_MAGIC, 1, 4, fp);
	fwrite(&mi->opt, sizeof(mi->opt), 1, fp);
	fwrite(&mi->n_kb, 8, 1, fp);
	mp_ntseq_dump(fp, mi->nt);
	fwrite(mi->ki, 8, mp_n_bucket(&mi->opt), fp);
	fwrite(mi->kb, 4, mi->n_kb, fp);
	if (fp != stdout) fclose(fp);
	return 0;
}

mp_idx_t *mp_idx_restore(const char *fn)
{
	FILE *fp;
	char magic[4];
	mp_idx_t *mi;

	fp = strcmp(fn, "-") == 0? stdin : fopen(fn, "rb");
	if (fp == 0) return 0;
	fread(magic, 1, 4, fp);
	if (strncmp(magic, MP_IDX_MAGIC, 4) != 0)
		return 0;
	mi = Kcalloc(0, mp_idx_t, 1);
	fread(&mi->opt, sizeof(mi->opt), 1, fp);
	ns_make_tables(mi->opt.trans_code);
	fread(&mi->n_kb, 8, 1, fp);
	mi->nt = mp_ntseq_restore(fp);
	mi->ki = Kmalloc(0, int64_t, mp_n_bucket(&mi->opt));
	mi->kb = Kmalloc(0, uint32_t, mi->n_kb);
	fread(mi->ki, 8, mp_n_bucket(&mi->opt), fp);
	fread(mi->kb, 4, mi->n_kb, fp);
	if (fp != stdin) fclose(fp);
	mi->bo = mp_idx_boff(mi->nt, mi->opt.bbit, &mi->n_block);
	if (mp_verbose >= 3)
		fprintf(stderr, "[M::%s@%.3f*%.2f] loaded the index\n", __func__, mp_realtime(), mp_percent_cpu());
	return mi;
}

mp_idx_t *mp_idx_load(const char *fn, const mp_idxopt_t *io, int32_t n_threads)
{
	int64_t is_idx;
	is_idx = mp_idx_is_idx_file(fn);
	if (is_idx < 0) return 0;
	return is_idx? mp_idx_restore(fn) : mp_idx_build(fn, io, n_threads);
}

void mp_set_spsc(const char *fn, mp_idx_t *mi, mp_mapopt_t *mo, int32_t keep_io)
{
	int32_t max_sc;
	if (fn == 0) return;
	if (!keep_io) mo->io += 10, mo->io_end += 10;
	max_sc = (mo->io + 1) / 2 - 1;
	if (max_sc > mo->io - mo->go) max_sc = mo->io - mo->go;
	if (max_sc > mo->sp_max_bonus) max_sc = mo->sp_max_bonus;
	mp_ntseq_read_spsc(mi->nt, fn, max_sc);
}
