cimport cython


cdef extern from "gscd.h" nogil:
    void c_gscd "gscd"(double u, double mc, double *s, double *c, double *d)
    void c_rgscd "rgscd"(float u, float mc, float *s, float *c, float *d)


@cython.ufunc
cdef (double, double, double) gscd(double u, double mc) noexcept nogil:
    cdef double s, c, d
    c_gscd(u, mc, &s, &c, &d)
    return s, c, d

@cython.ufunc
cdef (float, float, float) rgscd(float u, float mc) noexcept nogil:
    cdef float s, c, d
    c_rgscd(u, mc, &s, &c, &d)
    return s, c, d
