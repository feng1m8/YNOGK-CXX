#ifndef GELF_H
#define GELF_H

#ifdef __cplusplus
extern "C"
{
#endif
    double gelf(double phi, double m);
    double elf(double phi, double phic, double mc);
    double acn(double c, double mc);
    double asn(double s, double m);
    double serf(double y, double m);

    float rgelf(float phi, float m);
    float relf(float phi, float phic, float mc);
    float racn(float c, float mc);
    float rasn(float s, float m);
    float rserf(float y, float m);
#ifdef __cplusplus
}
#endif

#endif
