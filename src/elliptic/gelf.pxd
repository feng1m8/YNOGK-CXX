cimport cython


cdef extern from "gelf.h" nogil:
    double c_gelf "gelf"(double phi, double m)
    float c_rgelf "rgelf"(float phi, float m)


@cython.ufunc
cdef double gelf(double phi, double m) nogil:
    return c_gelf(phi, m)

@cython.ufunc
cdef float rgelf(float phi, float m) nogil:
    return c_rgelf(phi, m)
