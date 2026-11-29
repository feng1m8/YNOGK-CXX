#ifndef WARNINGS_H
#define WARNINGS_H

#ifdef Warnings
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

#define RAISE(x) _Generic((x),                           \
    float: (VarsInfo){DOUBLE_T, #x, {.g = (double)(x)}}, \
    double: (VarsInfo){DOUBLE_T, #x, {.g = (x)}})

static void warnings(const char *file, int line, const char *func, const char *what, int n, const VarsInfo *vars)
{
    fprintf(stderr, "%s:%d: RuntimeWarning: %s\n", file, line, what);
    fprintf(stderr, "  In function '%s':\n", func);

    for (int i = 0; i < n; ++i)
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

#define RuntimeWarning(condition, what, ...)                          \
    do                                                                \
    {                                                                 \
        if (condition)                                                \
        {                                                             \
            const VarsInfo vars[] = {__VA_ARGS__};                    \
            int size = sizeof(vars) / sizeof(vars[0]);                \
            warnings(__FILE__, __LINE__, __func__, what, size, vars); \
        }                                                             \
    } while (0)

#else
#define RuntimeWarning(...) ((void)0)
#endif

#endif
