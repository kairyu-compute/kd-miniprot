CC?=		gcc
CXX?=		g++
CFLAGS=		-std=c99 -g -Wall -O3
CXXFLAGS=	$(CFLAGS)
CPPFLAGS=
INCLUDES=
OBJS=		kalloc.o kthread.o nasw-sse.o nasw-tab.o sys.o misc.o options.o vizslaprot_io.o ntseq.o sketch.o \
			index.o bseq.o chain.o hit.o format.o map.o align.o
PROG=		miniprot
PROG_VIZSLA=	vizslaprot
LIBS=		-lpthread -lz -lm

# Portable SIMD flag auto-detection (never uses -march=native or -mcpu=native)
UNAME_M := $(shell uname -m 2>/dev/null || echo unknown)
ifeq ($(origin arm_neon), undefined)
	ifneq ($(filter arm64 aarch64,$(UNAME_M)),)
		arm_neon=1
		aarch64=1
	else ifneq ($(filter armv7%,$(UNAME_M)),)
		arm_neon=1
	endif
endif

ifneq ($(aarch64),)
	arm_neon=1
endif

ifeq ($(arm_neon),)
	ifneq ($(filter x86_64 amd64,$(UNAME_M)),)
		ifeq ($(sse2only),)
			ifneq ($(avx2),)
				CFLAGS+=-mavx2
			else
				CFLAGS+=-msse4.1
			endif
		else
			CFLAGS+=-msse2
		endif
	endif
else
	ifeq ($(aarch64),)
		CFLAGS+=-mfpu=neon -fsigned-char
	endif
endif

# Portable libdeflate auto-detection (set HAVE_LIBDEFLATE=0 to disable)
LIBDEFLATE_CFLAGS=
LIBDEFLATE_LIBS=
ifeq ($(origin HAVE_LIBDEFLATE), undefined)
	ifeq ($(shell pkg-config --exists libdeflate 2>/dev/null && echo 1),1)
		HAVE_LIBDEFLATE=1
		LIBDEFLATE_CFLAGS:=$(shell pkg-config --cflags libdeflate 2>/dev/null)
		LIBDEFLATE_LIBS:=$(shell pkg-config --libs libdeflate 2>/dev/null)
	else ifneq ($(wildcard /opt/homebrew/include/libdeflate.h),)
		HAVE_LIBDEFLATE=1
		LIBDEFLATE_CFLAGS=-I/opt/homebrew/include
		LIBDEFLATE_LIBS=-L/opt/homebrew/lib -ldeflate
	else ifneq ($(wildcard /usr/local/include/libdeflate.h),)
		HAVE_LIBDEFLATE=1
		LIBDEFLATE_CFLAGS=-I/usr/local/include
		LIBDEFLATE_LIBS=-L/usr/local/lib -ldeflate
	else ifneq ($(wildcard /usr/include/libdeflate.h),)
		HAVE_LIBDEFLATE=1
		LIBDEFLATE_LIBS=-ldeflate
	else
		HAVE_LIBDEFLATE=0
	endif
else ifeq ($(HAVE_LIBDEFLATE),1)
	ifeq ($(shell pkg-config --exists libdeflate 2>/dev/null && echo 1),1)
		LIBDEFLATE_CFLAGS:=$(shell pkg-config --cflags libdeflate 2>/dev/null)
		LIBDEFLATE_LIBS:=$(shell pkg-config --libs libdeflate 2>/dev/null)
	else ifneq ($(wildcard /opt/homebrew/include/libdeflate.h),)
		LIBDEFLATE_CFLAGS=-I/opt/homebrew/include
		LIBDEFLATE_LIBS=-L/opt/homebrew/lib -ldeflate
	else ifneq ($(wildcard /usr/local/include/libdeflate.h),)
		LIBDEFLATE_CFLAGS=-I/usr/local/include
		LIBDEFLATE_LIBS=-L/usr/local/lib -ldeflate
	else
		LIBDEFLATE_LIBS=-ldeflate
	endif
endif

ifeq ($(HAVE_LIBDEFLATE),1)
	CPPFLAGS+=-DHAVE_LIBDEFLATE
	INCLUDES+=$(LIBDEFLATE_CFLAGS)
	LIBS+=$(LIBDEFLATE_LIBS)
endif

ifneq ($(asan),)
	CFLAGS+=-fsanitize=address
	LIBS+=-fsanitize=address -ldl
endif

.SUFFIXES:.c .cpp .o
.PHONY:all clean depend

.c.o:
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

.cpp.o:
		$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

all:$(PROG) $(PROG_VIZSLA)

libminiprot.a:$(OBJS)
		$(AR) -csru $@ $(OBJS)

miniprot:$(OBJS) main.o libminiprot.a
		$(CC) $(CFLAGS) main.o -o $@ -L. -lminiprot $(LIBS)

vizslaprot:$(OBJS) main_vizslaprot.o libminiprot.a
		$(CC) $(CFLAGS) main_vizslaprot.o -o $@ -L. -lminiprot $(LIBS)

main_vizslaprot.o:main.c mppriv.h miniprot.h nasw.h kalloc.h kseq.h ketopt.h vizslaprot_io.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) -DVIZSLAPROT_BIN $(INCLUDES) main.c -o $@

miniprot-lite:example.o libminiprot.a
		$(CC) $(CFLAGS) $< -o $@ -L. -lminiprot $(LIBS)

clean:
		rm -fr *.o a.out $(PROG) $(PROG_VIZSLA) miniprot-lite *~ *.a *.dSYM

depend:
		(LC_ALL=C; export LC_ALL; makedepend -Y -- $(CFLAGS) $(DFLAGS) -- *.c *.cpp)

# DO NOT DELETE

align.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h
bseq.o: kvec-km.h kalloc.h mppriv.h miniprot.h nasw.h kseq.h vizslaprot_io.h
chain.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h
example.o: miniprot.h nasw.h kalloc.h kseq.h
format.o: kseq.h mppriv.h miniprot.h nasw.h kalloc.h
hit.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h
index.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h kvec-km.h kthread.h
kalloc.o: kalloc.h
kthread.o: kthread.h
main.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h ketopt.h vizslaprot_io.h
map.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h kthread.h kvec-km.h
misc.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h ksort.h
nasw-sse.o: nasw.h kalloc.h s2n-lite.h
nasw-tab.o: nasw.h kalloc.h
ntseq.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h khashl-km.h vizslaprot_io.h
options.o: miniprot.h nasw.h kalloc.h
sketch.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h kvec-km.h
sys.o: mppriv.h miniprot.h nasw.h kalloc.h kseq.h
vizslaprot_io.o: vizslaprot_io.h kthread.h
