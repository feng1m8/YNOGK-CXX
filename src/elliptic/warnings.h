#ifndef ELLIPTIC_WARNINGS_H
#define ELLIPTIC_WARNINGS_H

#ifdef Warnings
#include <stdarg.h>
#include <stdio.h>

typedef struct
{
    enum
    {
        DOUBLE_T
    } type;
    const char *name;
    union
    {
        double g;
    } value;
} VarsInfo;

#define WITH(x) _Generic((x),                            \
    float: (VarsInfo){DOUBLE_T, #x, {.g = (double)(x)}}, \
    double: (VarsInfo){DOUBLE_T, #x, {.g = (x)}})

static void warnings(const char *file, int line, const char *func, const char *message, int n, const VarsInfo *vars)
{
    fprintf(stderr, "%s:%d: RuntimeWarning: %s\n", file, line, message);
    fprintf(stderr, "  In function '%s':\n", func);

    for (int i = 1; i < n; ++i)
    {
        const VarsInfo *v = &vars[i];

        switch (v->type)
        {
        case DOUBLE_T:
            fprintf(stderr, "    %s = %.17g\n", v->name, v->value.g);
            break;
        default:
            fprintf(stderr, "    %s\n", v->name);
        }
    }
}

static const char *formatf(const char *fmt, ...)
{
    static _Thread_local char buf[128];

    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);

    return buf;
}

#define MESSAGE(...) formatf(__VA_ARGS__)

#define RuntimeWarning(condition, message, ...)                      \
    do                                                               \
    {                                                                \
        if (condition)                                               \
        {                                                            \
            const char *msg = message;                               \
            const VarsInfo vars[] = {{0}, __VA_ARGS__};              \
            int size = sizeof(vars) / sizeof(vars[0]);               \
            warnings(__FILE__, __LINE__, __func__, msg, size, vars); \
        }                                                            \
    } while (0)

#else
#define RuntimeWarning(...) ((void)0)
#endif

#endif
