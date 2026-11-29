# Third-Party Notices for VizslaProt 0.1.0rc1

VizslaProt (`kairyu-compute/vizslaprot`, version `0.1.0rc1`) is an optimized MIT-licensed derivative of upstream `lh3/miniprot` tag `v0.18` (commit `671db243f964a68bd724af11cd9964d840f29c43`). All bundled source components and linked runtime libraries use permissive licenses, with 0 GPL, AGPL, or LGPL dependencies.

## Upstream and Bundled Components

### 1. miniprot v0.18
- Upstream repository: `https://github.com/lh3/miniprot`
- Pinned tag and commit: `v0.18` (`671db243f964a68bd724af11cd9964d840f29c43`)
- License: MIT License (see `LICENSE.txt` in this repository)
- Copyright: Copyright (c) 2022- Dana-Farber Cancer Institute (Heng Li)

### 2. klib headers (`kseq.h`, `ksort.h`, `kvec-km.h`, `khashl-km.h`)
- Source: Bundled by upstream `lh3/miniprot`
- License: MIT License
- Copyright: Copyright (c) 2008, 2009, 2011, 2019-2024 Attractive Chaos (Heng Li)

### 3. Win32 `gettimeofday` compatibility helper (`sys.c`, Windows builds only)
- Source: PostgreSQL `src/port/gettimeofday.c`, bundled by upstream `lh3/miniprot`
- License: BSD-3-Clause (permissive)
- Copyright: Copyright (c) 2003 SRA, Inc.; Copyright (c) 2003 SKC, Inc.

### 4. VizslaProt additions (`vizslaprot_io.c`, `vizslaprot_io.h`, `--memory-budget`, `tests/ci_vizslaprot_parity.py`)
- License: MIT License
- Copyright: Copyright (c) 2026 Kairyu Bio

## Linked External Libraries

### 5. libdeflate
- Upstream repository: `https://github.com/ebiggers/libdeflate`
- License: MIT License
- Copyright: Copyright 2016 Eric Biggers
- Role: Parallel BGZF block decompression and bounded single-member gzip decompression for `.fa.gz`, `.faa.gz`, and `--spsc` inputs (optional at build time via `HAVE_LIBDEFLATE=0`; bypassable at runtime via `VIZSLAPROT_FORCE_ZLIB=1`).

### 6. zlib
- Upstream website: `https://zlib.net`
- License: zlib License (permissive)
- Copyright: Copyright (c) 1995-2024 Jean-loup Gailly and Mark Adler
- Role: Streaming multi-member gzip fallback and `VIZSLAPROT_FORCE_ZLIB=1` compatibility backend.
