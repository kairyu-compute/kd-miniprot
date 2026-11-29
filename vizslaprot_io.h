/*
 * The MIT License
 *
 * Copyright (c) 2026 Kairyu Bio (VizslaProt)
 *
 * Permission is hereby granted, free of charge, to any person obtaining
 * a copy of this software and associated documentation files (the
 * "Software"), to deal in the Software without restriction, including
 * without limitation the rights to use, copy, modify, merge, publish,
 * distribute, sublicense, and/or sell copies of the Software, and to
 * permit persons to whom the Software is furnished to do so, subject to
 * the following conditions:
 *
 * The above copyright notice and this permission notice shall be
 * included in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 * MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 * NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
 * BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
 * ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
 * CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

#ifndef VIZSLAPROT_IO_H
#define VIZSLAPROT_IO_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

struct vizslaprot_gz_s;
typedef struct vizslaprot_gz_s vizslaprot_gz_t;

/* Configure thread count for parallel BGZF reads and memory budget cap (0 = default). */
void vizslaprot_io_set_config(int n_threads, uint64_t mem_budget_bytes);

/* Open a FASTA/splice-score file or "-" for stdin (plain, gzip, or BGZF). */
vizslaprot_gz_t *vizslaprot_io_open(const char *fn);

/*
 * Read up to len uncompressed bytes into buf.
 * Always fills len bytes unless true EOF or an unrecoverable error occurs,
 * returning 0 on EOF (never negative, matching kseq.h invariants).
 */
int vizslaprot_io_read(vizslaprot_gz_t *fp, void *buf, int len);

void vizslaprot_io_close(vizslaprot_gz_t *fp);

#ifdef __cplusplus
}
#endif

#endif /* VIZSLAPROT_IO_H */
