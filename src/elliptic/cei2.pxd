cimport cython


cdef extern from 'cei2.h' nogil:
    double c_ceik 'ceik' (double)
    double c_ceie 'ceie' (double)
    double c_ceib 'ceib' (double)
    double c_ceid 'ceid' (double)
    double c_ceis 'ceis' (double)
    double c_sceik 'sceik' (double)
    double c_sceie 'sceie' (double)
    double c_sceib 'sceib' (double)
    double c_sceid 'sceid' (double)
    double c_sceis 'sceis' (double)    


@cython.ufunc
cdef double ceik(double mc) nogil:
    return c_ceik(mc)

@cython.ufunc
cdef double ceie(double mc) nogil:
    return c_ceie(mc)

@cython.ufunc
cdef double ceib(double mc) nogil:
    return c_ceib(mc)

@cython.ufunc
cdef double ceid(double mc) nogil:
    return c_ceid(mc)

@cython.ufunc
cdef double ceis(double mc) nogil:
    return c_ceis(mc)

@cython.ufunc
cdef double sceik(double mc) nogil:
    return c_sceik(mc)

@cython.ufunc
cdef double sceie(double mc) nogil:
    return c_sceie(mc)

@cython.ufunc
cdef double sceib(double mc) nogil:
    return c_sceib(mc)

@cython.ufunc
cdef double sceid(double mc) nogil:
    return c_sceid(mc)

@cython.ufunc
cdef double sceis(double mc) nogil:
    return c_sceis(mc)
