Changelog
=========

2.7.0 (2026-12-23)
------------------
Changed results:

* correct the backscattering of small perfectly conducting spheres, which had a wrong sign.  The error was 0.15% at x=0.1
* correct ``g`` and the efficiencies of small spheres that are just too large for the small-sphere formulas.  The logarithmic derivatives started at the wrong order and the last one was missing.  The largest error found was 0.02%, in ``g``
* always calculate the logarithmic derivatives by downward recurrence, because upward recurrence loses accuracy for small spheres
* use more terms for small perfectly conducting spheres, so that the relative error is below 1e-7

The mie program:

* ``-L`` with ``-p`` printed only one wavelength, or never stopped if there were few angles.  Now it prints the angles for every wavelength
* ``-p`` and ``-P`` can be used together, in either order
* ``-i 0.1`` was ignored.  Now it is the same as ``-i -0.1``
* options work on Linux computers with ARM processors, where they only printed the help
* an option value that is not a number, or is out of range, is an error instead of being ignored
* a sphere that is too large is an error instead of having efficiencies of -1
* an unknown option exits with status 1
* ``-v`` shows the BSD license, which is the one in ``LICENSE``, and the release date
* ``ez_Mie_Full`` works when there are no angles

Tests and releases:

* ``make test`` fails when a value is wrong.  It compares with published values and with values from miepython, and tests the options of ``mie``.  The old output is now ``make test-print``
* add ``make help``, ``lint``, ``rcheck``, ``citation``, ``citation-check``, ``tangle-check``, ``sanitize-check``, ``dist-check``, and ``win-check``
* ``make dist`` and ``make windist`` work again.  They include the tests, license, changelog, and citation, and write to ``archives``
* ``make lib`` works on Linux without editing the Makefile
* ctangle is only needed after changing a ``.w`` file
* the table of contents is again the first page of ``doc/mie_doc.pdf``
* remove the Mathematica interface, ``make mma``, and ``make install-mma``.  It is still in version 2.6.3
* remove ``make zip`` and ``make mie_doc_old``, which no longer worked
* remove ``citation.yaml``, since ``make citation`` is run before a release
* add this changelog

2.6.3 (2023-11-09)
------------------
* improve the README
* add ``CITATION.cff``
* add a GitHub action to test releases

2.6.2 (2019-10-01)
------------------
* support cross-compiling for Windows on macOS or Linux using mingw

2.6.1 (2019-10-01)
------------------
* include all the ``.c`` and ``.h`` files needed to compile the program

2.6.0 (2019-02-10)
------------------
* make calculations for large spheres more robust.  Tested up to size parameters of 10,000
* use downward recurrence like Wiscombe
* remove the limit on the size of the sphere
