cimport cython


cdef extern from "icelke.h" nogil:
    double c_icelk "icelk"(double K)
    double c_icele "icele"(double EP)


@cython.ufunc
cdef double icelk(double K) nogil:
    return c_icelk(K)

@cython.ufunc
cdef double icele(double EP) nogil:
    return c_icele(EP)
