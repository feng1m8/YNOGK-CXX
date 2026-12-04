cimport cython


cdef extern from "qcei.h" nogil:
    long double c_qceik "qceik" (long double m, long double mc)
    long double c_qceie "qceie" (long double m, long double mc)
    long double c_qceib "qceib" (long double m, long double mc)
    long double c_qceid "qceid" (long double m, long double mc)


@cython.ufunc
cdef long double qceik(long double m, long double mc) nogil:
    return c_qceik(m, mc)

@cython.ufunc
cdef long double qceie(long double m, long double mc) nogil:
    return c_qceie(m, mc)

@cython.ufunc
cdef long double qceib(long double m, long double mc) nogil:
    return c_qceib(m, mc)

@cython.ufunc
cdef long double qceid(long double m, long double mc) nogil:
    return c_qceid(m, mc)
