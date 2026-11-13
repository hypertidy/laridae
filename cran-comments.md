## laridae 0.1.0

First CRAN submission (resubmission after copyright/authorship feedback).

## Resubmission

CRAN asked that all authors, contributors and copyright holders of copied or
derived code be listed in Authors@R. This was an omission on my part and is
now fixed:

* `src/lari_mesher_2.h` is a modified copy of CGAL's `Delaunay_mesher_2.h`
  (Copyright (c) 2004-2006 INRIA Sophia-Antipolis, author Laurent Rineau;
  GPL-3.0-or-later). The `Quality` struct in `src/laridae.cpp` is adapted from
  CGAL's `Delaunay_mesh_size_criteria_2.h` (Copyright (c) 2003-2004 INRIA
  Sophia-Antipolis, author Laurent Rineau). INRIA Sophia-Antipolis is now a
  `cph` and Laurent Rineau a `ctb` in Authors@R.
* `src/boost-extra/` holds three unchanged Boost.STLInterfaces headers
  (Copyright (C) 2019-2020 T. Zachary Laine, Boost Software License 1.0,
  GPL-compatible). T. Zachary Laine is now a `ctb` and `cph` in Authors@R.
* The generic "The CGAL Project" `cph` entry was replaced by the actual
  copyright holder named in the copied files.
* `inst/COPYRIGHTS` now lists every copied or adapted component with its
  holder, author, licence and source, and DESCRIPTION has a `Copyright:` field
  pointing to it. The original copyright and licence statements are kept in
  the source files, with an attribution note added to `src/laridae.cpp`.

## R CMD check results

0 errors | 0 warnings | 2 notes

* This is a new submission.
* On some platforms the installed size is reported as a NOTE (about 25 Mb,
  almost all in 'libs'); see Comments.

## Comments

* The 'CGAL' headers themselves are provided by 'RcppCGAL' via LinkingTo and
  are not bundled; the only bundled third-party code is the derived and
  copied files listed above. The package is GPL (>= 3), matching 'CGAL'.

* The installed size is driven by 'CGAL''s header-only, heavily templated
  geometry code (constrained triangulation and the Mesh_2 refiner) compiled
  into the shared object. It is inherent to the 'CGAL' dependency and cannot
  be reduced without removing functionality.
