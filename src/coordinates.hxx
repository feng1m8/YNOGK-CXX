#ifndef YNOGK_CXX_COORDINATES_HXX
#define YNOGK_CXX_COORDINATES_HXX

#include <complex>


#include "BLcoordinates_new.hxx"
#include "ellCarlsons.hxx"

namespace ynogk
{
    class Coordinates
    {
    public:
#define static
#include "BLcoordinates_new.cxx"
#undef static

    private:
        void exit(int) {}
    };
}

#endif
