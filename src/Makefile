#
#  Makefile by Scott Prahl Jan 2012
#

CFLAGS = -fno-common -O3
LOCAL_LIBRARIES = -lm

ifeq ($(shell uname),Darwin)
    LIB_EXT = .dylib
else
    LIB_EXT = .so
    CFLAGS += -fPIC
endif

DYNAMIC_LIB_OPT = -dynamiclib -install_name /usr/local/lib/libmie.dylib \
                  -compatibility_version 2.0 -current_version 2.0.0

# The .c and .h files are in the repository, so ctangle is only needed after
# changing a .w file.  Without ctangle, use the files as they are.
HAVE_CTANGLE := $(shell command -v ctangle 2>/dev/null)

WSRC = 	mie_array.w   mie.w            test_latex.w  test_mie.w  \
		mie_root.w    mie_legendre.w   mie_doc.w     mie_main.w  \
		mie_lobatto.w mie_complex.w    mie_cylinder.w mie_cylinder_main.w

CSRC  = mie_array.c   mie_lobatto.c    mie_complex.c  \
        mie_root.c    mie_legendre.c   mie.c         mie_main.c  \
        test_mie.c    test_mie_array.c test_latex.c  test_mie_lobatto.c \
        mie_cylinder.c mie_cylinder_main.c

HSRC  = mie_array.h   libmie.h         mie.h         mie_complex.h \
        mie_root.h    mie_legendre.h   mie_lobatto.h mie_cylinder.h   

OSRC  = system.bux    mie_doc.bux      cobweb.pl     version.pl \
        mygetopt.c    mygetopt.h       version.h     version.c

OBJ   = mie_array.o   mie.o            mie_complex.o mie_legendre.o  \
        mie_root.o    mie_lobatto.o    mygetopt.o    version.o

TIDY  = mie_array.c mie_lobatto.c mie_complex.c mie_root.c mie_legendre.c mie.c mie_main.c \
        test_mie.c test_mie_array.c test_latex.c test_mie_lobatto.c libmie.h \
        mie_array.h mie_lobatto.h mie_complex.h mie_root.h mie_legendre.h mie.h

INDENT_OPT = -bad -bap -c33 -ci1 -d1 -di20 -i4 -l78 -nbc -nfc1 -psl

all : mie miecyl

test: test_mie test_mie_lobatto test_latex

mie: version $(OBJ) mie_main.o	
	$(CC) -o mie $(OBJ) mie_main.o $(LOCAL_LIBRARIES)

miecyl : version mie_cylinder_main.o mie_cylinder.o mie_complex.o mie_array.o
	$(CC) -o miecyl mie_cylinder_main.o mie_cylinder.o mie_complex.o mie_array.o $(LOCAL_LIBRARIES)
	
libmie.a: version $(OBJ) libmie.h
	ar rs libmie.a $(OBJ)

libmie.so: version $(OBJ) libmie.h
	$(CC) -shared -o libmie.so $(OBJ) $(LOCAL_LIBRARIES)

libmie.dylib: version $(OBJ) libmie.h
	$(CC) $(DYNAMIC_LIB_OPT) -o libmie.dylib $(OBJ)

test_mie: version $(OBJ) test_mie.o
	$(CC) -o test_mie $(OBJ) test_mie.o $(LOCAL_LIBRARIES)

test_mie_lobatto: version $(OBJ) test_mie_lobatto.o
	$(CC) -o test_mie_lobatto $(OBJ) test_mie_lobatto.o $(LOCAL_LIBRARIES)

test_latex: version $(OBJ) test_latex.o
	$(CC) -o test_latex $(OBJ) test_latex.o $(LOCAL_LIBRARIES)

# recreate the .c and .h files from the .w files; needs ctangle and BSD indent
tidy:
	for f in $(WSRC); do ctangle -bph $$f || exit 1; done
	./version.pl
	./cobweb.pl $(CSRC) $(HSRC)
	for f in $(TIDY); do indent $(INDENT_OPT) $$f; done
	rm -f *.bak *.BAK

clean:
	rm -f libmie.a libmie.so libmie.dylib
	rm -f mpgraph.mp mprun.mp texexec.tmp texexec.tui
	rm -f $(OBJ) test_latex.o test_mie_lobatto.o mie_main.o test_mie.o
	rm -f test_latex test_mie_lobatto test_mie mie
	rm -f mie_cylinder.o mie_cylinder_main.o miecyl
	rm -f version.c version.o version.tex
	
realclean:
	make clean
	rm -f *.tex *.dvi *.log *.aux *.sref *.o
	rm -f *.idx *.scn *.ref *.toc *.dylib
	rm -f libmie.a
	rm -f $(CSRC) $(HSRC)
	rm -f mie_doc.c version.c
	
doc : version $(WSRC)
	cweave mie_doc
	pdftex mie_doc
	pdftex mie_doc
	qpdf mie_doc.pdf --pages . z,1-r2 -- ../doc/mie_doc.pdf
	rm mie_doc.pdf

version:
	./version.pl
	$(CC) $(CFLAGS)   -c -o version.o version.c

mie.o : mie_complex.h mie.h mie_array.h
mie_cylinder.o: mie_cylinder.h mie_complex.h mie_array.h
mie_cylinder_main.o: mie_cylinder.h mie_complex.h mie_array.h
mie_main.o: mie.h mie_complex.h mie_array.h mygetopt.h version.h

# never use make's own rule for .w files
%.c : %.w

ifneq ($(HAVE_CTANGLE),)
mie.c mie.h libmie.h : mie.w
	ctangle -bph mie

mie_array.c mie_array.h test_mie_array.c : mie_array.w
	ctangle -bph mie_array

mie_complex.c mie_complex.h : mie_complex.w
	ctangle -bph mie_complex

mie_cylinder.c mie_cylinder.h : mie_cylinder.w
	ctangle -bph mie_cylinder

mie_legendre.c mie_legendre.h : mie_legendre.w
	ctangle -bph mie_legendre

mie_lobatto.c mie_lobatto.h test_mie_lobatto.c : mie_lobatto.w
	ctangle -bph mie_lobatto

mie_root.c mie_root.h : mie_root.w
	ctangle -bph mie_root

mie_main.c : mie_main.w
	ctangle -bph mie_main

mie_cylinder_main.c : mie_cylinder_main.w
	ctangle -bph mie_cylinder_main

test_mie.c : test_mie.w
	ctangle -bph test_mie

test_latex.c : test_latex.w
	ctangle -bph test_latex
endif

.PHONY : all clean realclean tidy version doc test

.SECONDARY : $(CSRC) $(HSRC)
