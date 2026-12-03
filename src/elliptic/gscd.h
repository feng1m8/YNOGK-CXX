#ifndef GSCD_H
#define GSCD_H

#ifdef __cplusplus
extern "C"
{
#endif
    void gscd(double u, double mc, double *s, double *c, double *d);
    void scd2(double u, double mc, double *s, double *c, double *d);

    void rgscd(float u, float mc, float *s, float *c, float *d);
    void rscd2(float u, float mc, float *s, float *c, float *d);
#ifdef __cplusplus
}
#endif

#endif
