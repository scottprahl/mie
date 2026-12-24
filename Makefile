#
#  Makefile by Scott Prahl Jan 2012
#
#  Set VERSION here.  `make citation` sets VERSION_DATE just before a release.
#
VERSION = 2-7-0
VERSION_DATE = 2026-12-23

#Base directory - adapt as needed
PREFIX=/usr/local
BIN_INSTALL=$(PREFIX)/bin
LIB_INSTALL=$(PREFIX)/lib
INC_INSTALL=$(PREFIX)/include

ifeq ($(shell uname),Darwin)
    LIB_EXT = .dylib
else
    LIB_EXT = .so
endif

WINDOWS_CC = i686-w64-mingw32-gcc

MAIN = Makefile README.rst CHANGELOG.rst CITATION.cff LICENSE

DOCS = 	doc/mie_doc.pdf

WSRC = 	src/mie_array.w   src/mie.w            src/test_latex.w  src/test_mie.w  \
		src/mie_root.w    src/mie_legendre.w   src/mie_doc.w     src/mie_main.w  \
		src/mie_lobatto.w src/mie_complex.w    src/mie_cylinder.w src/mie_cylinder_main.w

CSRC  = src/mie_array.c   src/mie_lobatto.c    src/mie_complex.c  \
        src/mie_root.c    src/mie_legendre.c   src/mie.c         src/mie_main.c  \
        src/test_mie.c    src/test_mie_array.c src/test_latex.c  src/test_mie_lobatto.c \
        src/mie_cylinder.c src/mie_cylinder_main.c

HSRC  = src/mie_array.h   src/libmie.h         src/mie.h         src/mie_complex.h \
        src/mie_root.h    src/mie_legendre.h   src/mie_lobatto.h src/mie_cylinder.h

OSRC  = src/system.bux    src/mie_doc.bux      src/cobweb.pl     src/version.pl \
        src/mygetopt.c    src/mygetopt.h       src/version.h     src/version.c \
        src/toDOS.pl      src/Makefile

TSRC  = tests/check_mie.c tests/published.txt  tests/miepython.txt \
        tests/make_reference.py tests/test_cli.sh

# everything a program that calls Mie() needs
LIBC  = src/mie.c src/mie_array.c src/mie_complex.c src/mie_legendre.c src/mie_root.c \
        src/mie_lobatto.c src/mie_cylinder.c

SANITIZE = -g -fsanitize=address,undefined -fno-sanitize-recover=all

all : mie

mie:
	$(MAKE) -C src
	cp src/mie src/miecyl .

lib libmie.h libmie$(LIB_EXT):
	$(MAKE) -C src libmie$(LIB_EXT)
	cp -f src/libmie.h src/libmie$(LIB_EXT) .

mie.exe:
	$(MAKE) -C src clean
	$(MAKE) -C src CC=$(WINDOWS_CC) mie
	mv src/mie.exe mie.exe
	$(MAKE) -C src clean

doc docs:
	$(MAKE) -C src doc

install: mie
	mkdir -p $(BIN_INSTALL)
	cp -f mie  $(BIN_INSTALL)

install-lib: lib
	mkdir -p $(LIB_INSTALL)
	mkdir -p $(INC_INSTALL)
	cp -f src/libmie.h $(INC_INSTALL)
	cp -f src/libmie$(LIB_EXT) $(LIB_INSTALL)

install-all: install install-lib

# --------------------------------------------------------------------- tests

test: mie
	$(CC) -O2 -Isrc -o tests/check_mie tests/check_mie.c $(LIBC) -lm
	tests/check_mie tests/published.txt tests/miepython.txt
	sh tests/test_cli.sh ./mie

# print calculated and published values side by side
test-print:
	$(MAKE) -C src test
	src/test_mie
	src/test_latex

# recreate the reference values; needs uv
reference:
	uv run --no-project --with miepython python tests/make_reference.py > tests/miepython.txt

lint: warning-check rst-check yaml-check

warning-check: src/version.c
	$(CC) -std=c99 -Wall -Wextra -Wno-unused-parameter -Werror -fsyntax-only -Isrc $(filter-out src/test_%,$(CSRC)) \
		src/mygetopt.c src/version.c tests/check_mie.c

rst-check:
	uvx -q rstcheck --ignore-languages c README.rst CHANGELOG.rst

yaml-check:
	uvx -q yamllint .github/workflows

# are the .c and .h files the ones that the .w files make?
tangle-check:
	@tmp=$$(mktemp -d) && cp -R Makefile src $$tmp && \
	$(MAKE) -C $$tmp/src tidy > $$tmp/log 2>&1 && \
	for f in $(CSRC) $(HSRC); do cmp $$f $$tmp/$$f || bad=1; done; \
	rm -rf $$tmp; \
	if [ -n "$$bad" ]; then echo "run 'make tidy'"; exit 1; fi

# run the tests looking for memory errors, and with the char type of ARM linux
sanitize-check: src/version.c
	$(CC) $(SANITIZE) -Isrc -o tests/check_mie_san tests/check_mie.c $(LIBC) -lm
	tests/check_mie_san tests/published.txt tests/miepython.txt
	$(CC) $(SANITIZE) -funsigned-char -Isrc -o tests/check_mie_cli src/mie_main.c src/mygetopt.c \
		src/version.c $(LIBC) -lm
	sh tests/test_cli.sh tests/check_mie_cli

src/version.c: Makefile src/version.pl
	cd src ; ./version.pl
	touch src/version.c

# ------------------------------------------------------------------ releases

CITATION_SCRIPT = uv run -q --no-project --with pyyaml python .github/scripts/update_citation.py

citation:
	$(CITATION_SCRIPT)

citation-check:
	$(CITATION_SCRIPT) --check

ALL_RCHECKS = citation-check lint tangle-check test sanitize-check dist-check win-check

rcheck:
	@mkdir -p .rcheck; status=0; \
	for t in $(ALL_RCHECKS); do \
		if $(MAKE) $$t > .rcheck/$$t.log 2>&1; then echo "✅ $$t"; \
		else echo "❌ $$t"; tail -5 .rcheck/$$t.log | sed 's/^/     /'; status=1; fi; \
	done; \
	exit $$status

tidy:
	$(MAKE) -C src tidy

dists: dist windist

# copy everything in a release to the directory $(1)
define copy_release
	cd src ; ./version.pl
	rm -rf $(1)
	mkdir -p $(1)/doc $(1)/src $(1)/tests archives
	cp -p $(MAIN) $(1)
	cp -p $(DOCS) $(1)/doc
	cp -p $(WSRC) $(HSRC) $(CSRC) $(OSRC) $(1)/src
	cp -p $(TSRC) $(1)/tests
endef

dist:
	$(call copy_release,mie-$(VERSION))
	rm -f archives/mie-$(VERSION).zip
	zip -qr archives/mie-$(VERSION) mie-$(VERSION)
	rm -rf mie-$(VERSION)

windist: mie.exe
	$(call copy_release,mie-win-$(VERSION))
	cp -p mie.exe mie-win-$(VERSION)
	perl src/toDOS.pl mie-win-$(VERSION)/src/*.c mie-win-$(VERSION)/src/*.h
	rm mie-win-$(VERSION)/src/*.bak
	rm -f archives/mie-win-$(VERSION).zip
	zip -qr archives/mie-win-$(VERSION) mie-win-$(VERSION)
	rm -rf mie-win-$(VERSION)
	cp archives/mie-win-$(VERSION).zip archives/mie-win-latest.zip

# build and test a release somewhere else, as someone who downloads it would
dist-check:
	rm -rf .rcheck/dist
	$(call copy_release,.rcheck/dist)
	$(MAKE) -C .rcheck/dist HAVE_CTANGLE= test
	rm -rf .rcheck/dist

win-check: src/version.c
	mkdir -p .rcheck
	$(WINDOWS_CC) -O2 -o .rcheck/mie.exe src/mie_main.c src/mygetopt.c src/version.c $(LIBC) -lm

# --------------------------------------------------------------------- clean

clean:
	$(MAKE) -C src clean
	rm -f mie miecyl mie.exe libmie.so libmie.dylib libmie.h
	rm -rf tests/check_mie tests/check_mie_* .rcheck

# this also removes the .c and .h files, which can only be recreated with ctangle
realclean: clean
	$(MAKE) -C src realclean

help:
	@echo "Build Targets:"
	@echo "  mie            - Compile the mie and miecyl programs"
	@echo "  lib            - Compile the library and its interface file"
	@echo "  mie.exe        - Compile mie for Windows using mingw"
	@echo "  docs           - Typeset the source code as doc/mie_doc.pdf"
	@echo "  tidy           - Recreate the .c and .h files from the .w files"
	@echo ""
	@echo "Install Targets:"
	@echo "  install        - Install mie"
	@echo "  install-lib    - Install the library and its interface file"
	@echo "  install-all    - Install both"
	@echo ""
	@echo "Test Targets:"
	@echo "  test           - Compare with published values and miepython, and test options"
	@echo "  test-print     - Print calculated and published values side by side"
	@echo "  lint           - Check compiler warnings, RST files, and YAML files"
	@echo "  reference      - Recreate tests/miepython.txt"
	@echo ""
	@echo "Packaging Targets:"
	@echo "  citation       - Write version and today's date into citation files and changelog"
	@echo "  citation-check - Check that citation files and changelog match the version"
	@echo "  rcheck         - Run every release check"
	@echo "  tangle-check   - Check that the .c and .h files match the .w files"
	@echo "  sanitize-check - Run the tests looking for memory errors"
	@echo "  dist-check     - Build and test a copy of the release"
	@echo "  win-check      - Check that the Windows version compiles"
	@echo "  dist           - Create archives/mie-$(VERSION).zip"
	@echo "  windist        - Create archives/mie-win-$(VERSION).zip"
	@echo "  dists          - Create both"
	@echo ""
	@echo "Clean Targets:"
	@echo "  clean          - Remove compiled files"
	@echo "  realclean      - clean + remove the .c and .h files made by ctangle"

.PHONY: all mie lib mie.exe doc docs install install-lib install-all \
        test test-print reference lint warning-check rst-check yaml-check tangle-check \
        sanitize-check citation citation-check rcheck tidy dists dist windist dist-check \
        win-check clean realclean help
