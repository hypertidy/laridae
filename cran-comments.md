## laridae 0.1.1

Patch release fixing the valgrind error reported on the CRAN check results
for 0.1.0 (invalid read in the test "a sharp corner on the hull does not
cascade"). Now builds with `CGAL_ALWAYS_ROUND_TO_NEAREST`
and the edge conformity test no longer reads an unset face handle. 
There are no other changes.

Thanks! 

## R CMD check results

0 errors | 0 warnings | 1 note

* Installed size: almost all of it is debug symbols in 'libs' from R's
  default compile flags, and 'CGAL''s header-only templated code.
