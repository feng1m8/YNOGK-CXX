cimport cython
cimport numpy as np


cdef extern from "qcei.h" nogil:
    long double c_qceik "qceik" (long double m, long double mc)
    long double c_qceie "qceie" (long double m, long double mc)
    long double c_qceib "qceib" (long double m, long double mc)
    long double c_qceid "qceid" (long double m, long double mc)


@cython.ufunc
cdef np.longdouble_t qceik(np.longdouble_t m, np.longdouble_t mc) nogil:
    return c_qceik(m, mc)

@cython.ufunc
cdef np.longdouble_t qceie(np.longdouble_t m, np.longdouble_t mc) nogil:
    return c_qceie(m, mc)

@cython.ufunc
cdef np.longdouble_t qceib(np.longdouble_t m, np.longdouble_t mc) nogil:
    return c_qceib(m, mc)

@cython.ufunc
cdef np.longdouble_t qceid(np.longdouble_t m, np.longdouble_t mc) nogil:
    return c_qceid(m, mc)
