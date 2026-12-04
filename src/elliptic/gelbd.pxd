cimport cython


cdef extern from "gelbd.h" nogil:
    void c_gelbd "gelbd"(double phi, double mc, double *elb, double *eld)
    void c_rgelbd "rgelbd"(float phi, float mc, float *elb, float *eld)


@cython.ufunc
cdef (double, double) gelbd(double phi, double mc) noexcept nogil:
    cdef double elb, eld
    c_gelbd(phi, mc, &elb, &eld)
    return elb, eld

@cython.ufunc
cdef (float, float) rgelbd(float phi, float mc) noexcept nogil:
    cdef float elb, eld
    c_rgelbd(phi, mc, &elb, &eld)
    return elb, eld
