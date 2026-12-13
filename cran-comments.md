## laridae 0.1.1

Patch release fixing the valgrind error reported on the CRAN check results
for 0.1.0 (invalid read in the test "a sharp corner on the hull does not
cascade"). Valgrind ignores the FPU rounding mode that CGAL's filtered exact
predicates rely on; laridae now builds with `CGAL_ALWAYS_ROUND_TO_NEAREST`
and the edge conformity test no longer reads an unset face handle. All tests
and examples now run under valgrind with 0 errors. There are no other changes.

## R CMD check results

0 errors | 0 warnings | 1 note

* Installed size: almost all of it is debug symbols in 'libs' from R's
  default compile flags, and 'CGAL''s header-only templated code.
