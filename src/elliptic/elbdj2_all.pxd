cimport cython


cdef extern from "elbdj2_all.h" nogil:
    void c_elbdj2 "elbdj2"(double phi, double phic, double n, double mc, double *b, double *d, double *j)


@cython.ufunc
cdef (double, double, double) elbdj2(double phi, double phic, double n, double mc) noexcept nogil:
    cdef double b, d, j
    c_elbdj2(phi, phic, n, mc, &b, &d, &j)
    return b, d, j
