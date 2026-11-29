/*
 * The MIT License
 *
 * Copyright (c) 2026 Kairyu Bio (VizslaProt)
 *
 * Streaming FASTA/splice-score reader for VizslaProt with parallel libdeflate
 * BGZF block decompression, bounded-memory libdeflate single-member gzip
 * decoding, buffered zlib streaming fallback for huge or multi-member streams,
 * and VIZSLAPROT_FORCE_ZLIB=1 runtime escape hatch.
 */

#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#if defined(WIN32) || defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif
#include <zlib.h>

#include "vizslaprot_io.h"
#include "kthread.h"

#ifdef HAVE_LIBDEFLATE
#include <libdeflate.h>
#endif

#define VIO_BUF_SIZE           (262144)           /* 256 KiB stream buffer */
#define VIO_BGZF_MAX_BLOCK     (65536)            /* BGZF spec max block size */
#define VIO_BGZF_BATCH_MAX     (32)               /* <= 2 MiB uncompressed per batch */
#define VIO_BGZF_RAW_CAP       (VIO_BGZF_BATCH_MAX * 32768) /* 1 MiB compressed read window */
#define VIO_BGZF_MAX_THREADS   (4)                /* cap reader threads to avoid oversubscription */

#define VIO_DEFAULT_COMP_CAP   (16ULL << 20)      /* 16 MiB compressed cap for whole-member libdeflate */
#define VIO_DEFAULT_UNCOMP_CAP (64ULL << 20)      /* 64 MiB uncompressed cap; larger streams use 256 KiB streaming */

static int g_vio_threads = 1;
static uint64_t g_vio_budget_bytes = 0;

void vizslaprot_io_set_config(int n_threads, uint64_t mem_budget_bytes)
{
	g_vio_threads = n_threads > 1 ? n_threads : 1;
	g_vio_budget_bytes = mem_budget_bytes;
}

typedef enum {
	VIO_MODE_ZLIB_GZ = 0,
	VIO_MODE_PLAIN   = 1,
	VIO_MODE_MEM     = 2,
	VIO_MODE_BGZF    = 3,
	VIO_MODE_ZSTREAM = 4
} vio_mode_t;

struct vizslaprot_gz_s {
	vio_mode_t mode;
	int fd;
	int own_fd;
	int eof;

	/* VIO_MODE_ZLIB_GZ */
	gzFile gz;

	/* VIO_MODE_MEM (single-member libdeflate buffer) */
	uint8_t *mem_buf;
	size_t mem_pos, mem_len;

	/* Shared raw input buffer (probe, PLAIN, BGZF, ZSTREAM) */
	uint8_t *raw_buf;
	size_t raw_cap, raw_pos, raw_len;
	int fd_eof;

#ifdef HAVE_LIBDEFLATE
	/* VIO_MODE_BGZF */
	struct libdeflate_decompressor *decomp[VIO_BGZF_MAX_THREADS];
	int n_decomp;
	uint8_t *bgzf_out;
	size_t bgzf_out_len[VIO_BGZF_BATCH_MAX];
	int bgzf_n_blk;
	int bgzf_cur_blk;
	size_t bgzf_cur_off;
	int bgzf_need_fallback;
#endif

	/* VIO_MODE_ZSTREAM */
	z_stream zs;
	int zs_init;
	uint8_t *zout_buf;
	size_t zout_pos, zout_len;
};

#ifdef HAVE_LIBDEFLATE
static int force_zlib_enabled(void)
{
	const char *v = getenv("VIZSLAPROT_FORCE_ZLIB");
	return (v != NULL && v[0] != '\0' && strcmp(v, "0") != 0);
}

static ssize_t read_all_fd(int fd, uint8_t *dst, size_t max_bytes)
{
	size_t got = 0;
	while (got < max_bytes) {
		ssize_t r = read(fd, dst + got, max_bytes - got);
		if (r < 0) {
			if (errno == EINTR) continue;
			return -1;
		}
		if (r == 0) break;
		got += (size_t)r;
	}
	return (ssize_t)got;
}
#endif

static void raw_compact_and_refill(vizslaprot_gz_t *fp, size_t min_want)
{
	size_t avail = fp->raw_len - fp->raw_pos;
	if (avail >= min_want || fp->fd_eof) return;
	if (fp->raw_pos > 0) {
		if (avail > 0) memmove(fp->raw_buf, fp->raw_buf + fp->raw_pos, avail);
		fp->raw_pos = 0;
		fp->raw_len = avail;
	}
	while (fp->raw_len < fp->raw_cap && !fp->fd_eof) {
		ssize_t r = read(fp->fd, fp->raw_buf + fp->raw_len, fp->raw_cap - fp->raw_len);
		if (r < 0) {
			if (errno == EINTR) continue;
			fp->fd_eof = 1;
			break;
		}
		if (r == 0) {
			fp->fd_eof = 1;
			break;
		}
		fp->raw_len += (size_t)r;
		if (fp->raw_len >= min_want && fp->raw_len >= VIO_BUF_SIZE) break;
	}
}

#ifdef HAVE_LIBDEFLATE
/*
 * Parse a BGZF block header at p[0..avail-1].
 * Returns compressed block size in bytes (1..65536) if valid BGZF,
 * 0 if not BGZF, or -1 if more header bytes are needed.
 */
static int parse_bgzf_block_size(const uint8_t *p, size_t avail)
{
	uint16_t xlen;
	size_t off, end;
	if (avail < 12) return -1;
	if (p[0] != 0x1f || p[1] != 0x8b || p[2] != 0x08) return 0;
	if ((p[3] & 0x04) == 0) return 0; /* FEXTRA must be set for BGZF */
	xlen = (uint16_t)p[10] | ((uint16_t)p[11] << 8);
	end = 12 + (size_t)xlen;
	if (avail < end) return -1;
	off = 12;
	while (off + 4 <= end) {
		uint8_t si1 = p[off];
		uint8_t si2 = p[off + 1];
		uint16_t slen = (uint16_t)p[off + 2] | ((uint16_t)p[off + 3] << 8);
		off += 4;
		if (off + slen > end) return 0;
		if (si1 == 'B' && si2 == 'C' && slen == 2) {
			uint16_t bsize_m1 = (uint16_t)p[off] | ((uint16_t)p[off + 1] << 8);
			int bsize = (int)bsize_m1 + 1;
			if (bsize < (int)(end + 8) || bsize > VIO_BGZF_MAX_BLOCK) return 0;
			return bsize;
		}
		off += slen;
	}
	return 0;
}

static int init_zstream_from_raw(vizslaprot_gz_t *fp)
{
	memset(&fp->zs, 0, sizeof(fp->zs));
	if (inflateInit2(&fp->zs, 16 + MAX_WBITS) != Z_OK)
		return -1;
	fp->zs_init = 1;
	if (!fp->zout_buf) {
		fp->zout_buf = (uint8_t*)malloc(VIO_BUF_SIZE);
		if (!fp->zout_buf) {
			inflateEnd(&fp->zs);
			fp->zs_init = 0;
			return -1;
		}
	}
	fp->zout_pos = 0;
	fp->zout_len = 0;
	fp->mode = VIO_MODE_ZSTREAM;
	return 0;
}
#endif

#ifdef HAVE_LIBDEFLATE
typedef struct {
	vizslaprot_gz_t *fp;
	size_t c_off[VIO_BGZF_BATCH_MAX];
	size_t c_len[VIO_BGZF_BATCH_MAX];
	int ok[VIO_BGZF_BATCH_MAX];
} bgzf_job_t;

static void bgzf_worker(void *data, long idx, int tid)
{
	bgzf_job_t *job = (bgzf_job_t*)data;
	vizslaprot_gz_t *fp = job->fp;
	struct libdeflate_decompressor *d = fp->decomp[tid < fp->n_decomp ? tid : 0];
	size_t actual_in = 0, actual_out = 0;
	enum libdeflate_result r = libdeflate_gzip_decompress_ex(
		d,
		fp->raw_buf + job->c_off[idx],
		job->c_len[idx],
		fp->bgzf_out + (size_t)idx * VIO_BGZF_MAX_BLOCK,
		VIO_BGZF_MAX_BLOCK,
		&actual_in,
		&actual_out);
	if (r == LIBDEFLATE_SUCCESS && actual_in == job->c_len[idx]) {
		fp->bgzf_out_len[idx] = actual_out;
		job->ok[idx] = 1;
	} else {
		fp->bgzf_out_len[idx] = 0;
		job->ok[idx] = 0;
	}
}

static int bgzf_fill_batch(vizslaprot_gz_t *fp)
{
	bgzf_job_t job;
	int n_blk = 0, i;
	size_t scan_pos;

	fp->bgzf_n_blk = 0;
	fp->bgzf_cur_blk = 0;
	fp->bgzf_cur_off = 0;

	for (;;) {
		if (fp->bgzf_need_fallback) {
			if (init_zstream_from_raw(fp) != 0) {
				fp->eof = 1;
				return 0;
			}
			return -1; /* caller switches to VIO_MODE_ZSTREAM */
		}

		raw_compact_and_refill(fp, VIO_BGZF_RAW_CAP / 2);
		if (fp->raw_pos >= fp->raw_len && fp->fd_eof) {
			fp->eof = 1;
			return 0;
		}

		n_blk = 0;
		scan_pos = fp->raw_pos;
		while (n_blk < VIO_BGZF_BATCH_MAX) {
			size_t avail = fp->raw_len - scan_pos;
			int bsize;
			if (avail == 0) break;
			bsize = parse_bgzf_block_size(fp->raw_buf + scan_pos, avail);
			if (bsize < 0) {
				if (n_blk > 0) break;
				raw_compact_and_refill(fp, 64);
				scan_pos = fp->raw_pos;
				avail = fp->raw_len - scan_pos;
				bsize = parse_bgzf_block_size(fp->raw_buf + scan_pos, avail);
				if (bsize <= 0) {
					fp->bgzf_need_fallback = 1;
					break;
				}
			}
			if (bsize == 0) {
				if (n_blk == 0) fp->bgzf_need_fallback = 1;
				break;
			}
			if ((size_t)bsize > avail) {
				if (n_blk > 0) break;
				raw_compact_and_refill(fp, (size_t)bsize);
				scan_pos = fp->raw_pos;
				avail = fp->raw_len - scan_pos;
				if ((size_t)bsize > avail) {
					fp->bgzf_need_fallback = 1;
					break;
				}
			}
			job.c_off[n_blk] = scan_pos;
			job.c_len[n_blk] = (size_t)bsize;
			job.ok[n_blk] = 0;
			scan_pos += (size_t)bsize;
			++n_blk;
		}

		if (n_blk == 0) {
			if (fp->bgzf_need_fallback) continue;
			fp->eof = 1;
			return 0;
		}

		job.fp = fp;
		if (n_blk >= 4 && fp->n_decomp > 1) {
			int nt = fp->n_decomp < n_blk ? fp->n_decomp : n_blk;
			kt_for(nt, bgzf_worker, &job, n_blk);
		} else {
			for (i = 0; i < n_blk; ++i) bgzf_worker(&job, i, 0);
		}

		for (i = 0; i < n_blk; ++i) {
			if (!job.ok[i]) {
				fp->raw_pos = job.c_off[i];
				fp->bgzf_need_fallback = 1;
				n_blk = i;
				break;
			}
		}
		if (i == n_blk && !fp->bgzf_need_fallback) {
			fp->raw_pos = scan_pos;
		}

		if (n_blk == 0) continue;

		fp->bgzf_n_blk = n_blk;
		fp->bgzf_cur_blk = 0;
		fp->bgzf_cur_off = 0;

		while (fp->bgzf_cur_blk < fp->bgzf_n_blk && fp->bgzf_out_len[fp->bgzf_cur_blk] == 0)
			++fp->bgzf_cur_blk;
		if (fp->bgzf_cur_blk < fp->bgzf_n_blk)
			return 1;
	}
}
#endif /* HAVE_LIBDEFLATE */

static int zstream_fill_out(vizslaprot_gz_t *fp)
{
	fp->zout_pos = 0;
	fp->zout_len = 0;

	while (fp->zout_len == 0 && !fp->eof) {
		int ret;
		if (fp->raw_pos >= fp->raw_len) {
			raw_compact_and_refill(fp, VIO_BUF_SIZE);
			if (fp->raw_pos >= fp->raw_len && fp->fd_eof) {
				fp->eof = 1;
				break;
			}
		}
		fp->zs.next_in = fp->raw_buf + fp->raw_pos;
		fp->zs.avail_in = (uInt)(fp->raw_len - fp->raw_pos);
		fp->zs.next_out = fp->zout_buf;
		fp->zs.avail_out = (uInt)VIO_BUF_SIZE;

		ret = inflate(&fp->zs, Z_NO_FLUSH);
		fp->raw_pos = (size_t)(fp->zs.next_in - fp->raw_buf);
		fp->zout_len = (size_t)(VIO_BUF_SIZE - fp->zs.avail_out);

		if (ret == Z_STREAM_END) {
			if (fp->raw_len - fp->raw_pos < 2 && !fp->fd_eof)
				raw_compact_and_refill(fp, 2);
			if (fp->raw_len - fp->raw_pos >= 2 &&
				fp->raw_buf[fp->raw_pos] == 0x1f &&
				fp->raw_buf[fp->raw_pos + 1] == 0x8b) {
				if (inflateReset(&fp->zs) != Z_OK) {
					fp->eof = 1;
					break;
				}
			} else {
				fp->eof = 1;
				break;
			}
		} else if (ret == Z_OK) {
			if (fp->zout_len == 0 && fp->zs.avail_in == 0 && fp->fd_eof) {
				fp->eof = 1;
				break;
			}
		} else {
			fp->eof = 1;
			break;
		}
	}
	return fp->zout_len > 0 ? 1 : 0;
}

static vizslaprot_gz_t *open_zlib_gz(const char *fn)
{
	vizslaprot_gz_t *fp;
	gzFile gz = (fn && strcmp(fn, "-") != 0) ? gzopen(fn, "rb") : gzdopen(0, "rb");
	if (gz == NULL) return NULL;
	gzbuffer(gz, VIO_BUF_SIZE);
	fp = (vizslaprot_gz_t*)calloc(1, sizeof(vizslaprot_gz_t));
	if (!fp) {
		gzclose(gz);
		return NULL;
	}
	fp->mode = VIO_MODE_ZLIB_GZ;
	fp->fd = -1;
	fp->gz = gz;
	return fp;
}

#ifdef HAVE_LIBDEFLATE
static int try_single_member_libdeflate(vizslaprot_gz_t *fp, const struct stat *st)
{
	uint64_t comp_cap = VIO_DEFAULT_COMP_CAP;
	uint64_t uncomp_cap = VIO_DEFAULT_UNCOMP_CAP;
	uint64_t fsz;
	uint8_t trailer[4];
	uint32_t isize;
	uint8_t *cbuf = NULL, *obuf = NULL;
	struct libdeflate_decompressor *d = NULL;
	size_t actual_in = 0, actual_out = 0;
	enum libdeflate_result r;

	if (!S_ISREG(st->st_mode) || st->st_size < 18) return 0;
	fsz = (uint64_t)st->st_size;

	if (g_vio_budget_bytes > 0) {
		uint64_t b_uncomp = g_vio_budget_bytes / 16;
		uint64_t b_comp = g_vio_budget_bytes / 32;
		if (b_uncomp < uncomp_cap) uncomp_cap = b_uncomp;
		if (b_comp < comp_cap) comp_cap = b_comp;
	}
	if (fsz > comp_cap) return 0;

	/* Peek 4-byte ISIZE trailer using pread so fd offset is untouched on fallback */
	if (pread(fp->fd, trailer, 4, (off_t)(fsz - 4)) != 4) return 0;
	isize = (uint32_t)trailer[0]
		| ((uint32_t)trailer[1] << 8)
		| ((uint32_t)trailer[2] << 16)
		| ((uint32_t)trailer[3] << 24);
	if (isize == 0 || (uint64_t)isize > uncomp_cap) return 0;

	cbuf = (uint8_t*)malloc((size_t)fsz);
	if (!cbuf) return 0;

	if (fp->raw_len >= (size_t)fsz) {
		memcpy(cbuf, fp->raw_buf, (size_t)fsz);
	} else {
		size_t off = fp->raw_len;
		memcpy(cbuf, fp->raw_buf, off);
		while (off < (size_t)fsz) {
			ssize_t nr = pread(fp->fd, cbuf + off, (size_t)fsz - off, (off_t)off);
			if (nr < 0) {
				if (errno == EINTR) continue;
				free(cbuf);
				return 0;
			}
			if (nr == 0) {
				free(cbuf);
				return 0;
			}
			off += (size_t)nr;
		}
	}

	obuf = (uint8_t*)malloc((size_t)isize);
	d = libdeflate_alloc_decompressor();
	if (!obuf || !d) {
		if (d) libdeflate_free_decompressor(d);
		free(obuf);
		free(cbuf);
		return 0;
	}

	r = libdeflate_gzip_decompress_ex(d, cbuf, (size_t)fsz, obuf, (size_t)isize, &actual_in, &actual_out);
	libdeflate_free_decompressor(d);
	free(cbuf);

	if (r != LIBDEFLATE_SUCCESS || actual_in != (size_t)fsz) {
		free(obuf);
		return 0;
	}

	fp->mode = VIO_MODE_MEM;
	fp->mem_buf = obuf;
	fp->mem_pos = 0;
	fp->mem_len = actual_out;
	free(fp->raw_buf);
	fp->raw_buf = NULL;
	fp->raw_cap = fp->raw_pos = fp->raw_len = 0;
	if (fp->own_fd && fp->fd >= 0) {
		close(fp->fd);
		fp->fd = -1;
	}
	return 1;
}
#endif /* HAVE_LIBDEFLATE */

vizslaprot_gz_t *vizslaprot_io_open(const char *fn)
{
#ifndef HAVE_LIBDEFLATE
	return open_zlib_gz(fn);
#else
	vizslaprot_gz_t *fp;
	int fd, own_fd = 0;
	ssize_t n_probe;
	int bgzf_sz;

	if (force_zlib_enabled())
		return open_zlib_gz(fn);

	if (fn && strcmp(fn, "-") != 0) {
		fd = open(fn, O_RDONLY);
		if (fd < 0) return NULL;
		own_fd = 1;
	} else {
		fd = STDIN_FILENO;
		own_fd = 0;
	}

	fp = (vizslaprot_gz_t*)calloc(1, sizeof(vizslaprot_gz_t));
	if (!fp) {
		if (own_fd) close(fd);
		return NULL;
	}
	fp->fd = fd;
	fp->own_fd = own_fd;
	fp->raw_cap = VIO_BUF_SIZE;
	fp->raw_buf = (uint8_t*)malloc(fp->raw_cap);
	if (!fp->raw_buf) {
		if (own_fd) close(fd);
		free(fp);
		return NULL;
	}

	n_probe = read_all_fd(fd, fp->raw_buf, 65536);
	if (n_probe < 0) {
		vizslaprot_io_close(fp);
		return NULL;
	}
	fp->raw_len = (size_t)n_probe;
	if (n_probe == 0) {
		fp->fd_eof = 1;
		fp->eof = 1;
		fp->mode = VIO_MODE_PLAIN;
		return fp;
	}

	/* Case 1: Plain uncompressed file */
	if (fp->raw_len < 2 || fp->raw_buf[0] != 0x1f || fp->raw_buf[1] != 0x8b) {
		fp->mode = VIO_MODE_PLAIN;
		return fp;
	}

	/* Case 2: BGZF (parallel libdeflate block decompression) */
	bgzf_sz = parse_bgzf_block_size(fp->raw_buf, fp->raw_len);
	if (bgzf_sz > 0) {
		int nt = g_vio_threads;
		int i;
		uint8_t *big_raw;
		if (nt > VIO_BGZF_MAX_THREADS) nt = VIO_BGZF_MAX_THREADS;
		if (nt < 1) nt = 1;

		big_raw = (uint8_t*)realloc(fp->raw_buf, VIO_BGZF_RAW_CAP);
		if (big_raw) {
			fp->raw_buf = big_raw;
			fp->raw_cap = VIO_BGZF_RAW_CAP;
		}
		fp->bgzf_out = (uint8_t*)malloc((size_t)VIO_BGZF_BATCH_MAX * VIO_BGZF_MAX_BLOCK);
		if (fp->bgzf_out) {
			int ok = 1;
			for (i = 0; i < nt; ++i) {
				fp->decomp[i] = libdeflate_alloc_decompressor();
				if (!fp->decomp[i]) { ok = 0; break; }
			}
			if (ok) {
				fp->n_decomp = nt;
				fp->mode = VIO_MODE_BGZF;
				return fp;
			}
			for (i = 0; i < nt; ++i) {
				if (fp->decomp[i]) libdeflate_free_decompressor(fp->decomp[i]);
				fp->decomp[i] = NULL;
			}
			free(fp->bgzf_out);
			fp->bgzf_out = NULL;
		}
	}

	/* Case 3a: Bounded single-member gzip via libdeflate */
	if (own_fd) {
		struct stat st;
		if (fstat(fd, &st) == 0 && try_single_member_libdeflate(fp, &st))
			return fp;
	}

	/* Case 3b: Streaming zlib inflate for arbitrarily large or multi-member gzip */
	if (init_zstream_from_raw(fp) != 0) {
		vizslaprot_io_close(fp);
		return NULL;
	}
	return fp;
#endif /* HAVE_LIBDEFLATE */
}

int vizslaprot_io_read(vizslaprot_gz_t *fp, void *buf, int len)
{
	uint8_t *dst = (uint8_t*)buf;
	int total = 0;

	if (!fp || len <= 0) return 0;

	while (total < len) {
		if (fp->mode == VIO_MODE_ZLIB_GZ) {
			int r = gzread(fp->gz, dst + total, (unsigned int)(len - total));
			if (r <= 0) {
				fp->eof = 1;
				break;
			}
			total += r;
		} else if (fp->mode == VIO_MODE_MEM) {
			size_t avail = fp->mem_len - fp->mem_pos;
			size_t take;
			if (avail == 0) {
				free(fp->mem_buf);
				fp->mem_buf = NULL;
				fp->mem_pos = fp->mem_len = 0;
				fp->eof = 1;
				break;
			}
			take = (size_t)(len - total);
			if (take > avail) take = avail;
			memcpy(dst + total, fp->mem_buf + fp->mem_pos, take);
			fp->mem_pos += take;
			total += (int)take;
			if (fp->mem_pos >= fp->mem_len) {
				free(fp->mem_buf);
				fp->mem_buf = NULL;
				fp->mem_pos = fp->mem_len = 0;
				fp->eof = 1;
				break;
			}
		} else if (fp->mode == VIO_MODE_PLAIN) {
			size_t avail = fp->raw_len - fp->raw_pos;
			if (avail > 0) {
				size_t take = (size_t)(len - total);
				if (take > avail) take = avail;
				memcpy(dst + total, fp->raw_buf + fp->raw_pos, take);
				fp->raw_pos += take;
				total += (int)take;
			} else if (fp->fd_eof) {
				fp->eof = 1;
				break;
			} else {
				ssize_t r = read(fp->fd, dst + total, (size_t)(len - total));
				if (r < 0) {
					if (errno == EINTR) continue;
					fp->fd_eof = 1;
					fp->eof = 1;
					break;
				}
				if (r == 0) {
					fp->fd_eof = 1;
					fp->eof = 1;
					break;
				}
				total += (int)r;
			}
#ifdef HAVE_LIBDEFLATE
		} else if (fp->mode == VIO_MODE_BGZF) {
			if (fp->bgzf_cur_blk < fp->bgzf_n_blk) {
				size_t blen = fp->bgzf_out_len[fp->bgzf_cur_blk];
				size_t avail = blen - fp->bgzf_cur_off;
				size_t take = (size_t)(len - total);
				if (take > avail) take = avail;
				memcpy(dst + total,
					fp->bgzf_out + (size_t)fp->bgzf_cur_blk * VIO_BGZF_MAX_BLOCK + fp->bgzf_cur_off,
					take);
				fp->bgzf_cur_off += take;
				total += (int)take;
				if (fp->bgzf_cur_off >= blen) {
					fp->bgzf_cur_off = 0;
					++fp->bgzf_cur_blk;
					while (fp->bgzf_cur_blk < fp->bgzf_n_blk &&
						fp->bgzf_out_len[fp->bgzf_cur_blk] == 0)
						++fp->bgzf_cur_blk;
				}
			} else {
				int status = bgzf_fill_batch(fp);
				if (status == 0) break;
			}
#endif
		} else if (fp->mode == VIO_MODE_ZSTREAM) {
			size_t avail = fp->zout_len - fp->zout_pos;
			if (avail > 0) {
				size_t take = (size_t)(len - total);
				if (take > avail) take = avail;
				memcpy(dst + total, fp->zout_buf + fp->zout_pos, take);
				fp->zout_pos += take;
				total += (int)take;
			} else {
				if (!zstream_fill_out(fp)) break;
			}
		} else {
			break;
		}
	}
	return total;
}

void vizslaprot_io_close(vizslaprot_gz_t *fp)
{
	if (!fp) return;
	if (fp->gz) gzclose(fp->gz);
	if (fp->zs_init) inflateEnd(&fp->zs);
	free(fp->zout_buf);
	free(fp->mem_buf);
	free(fp->raw_buf);
#ifdef HAVE_LIBDEFLATE
	{
		int i;
		for (i = 0; i < VIO_BGZF_MAX_THREADS; ++i) {
			if (fp->decomp[i]) libdeflate_free_decompressor(fp->decomp[i]);
		}
		free(fp->bgzf_out);
	}
#endif
	if (fp->own_fd && fp->fd >= 0) close(fp->fd);
	free(fp);
}
