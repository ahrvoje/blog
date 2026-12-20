---
title: Python’s brave atan2
date: 2015-12-07
author: Hrvoje Abraham
source: https://web.archive.org/web/20181125111634/https://enjoyingthedetails.com/feed/
---

Recently I browsed through the Python 2 source. As in any thriller, there were some surprises. First, it was a strange feeling to see an `atan2(y, -1.)` call inside of `copysign(x, y)`. A creative solution for handling some of the edge cases.

[copysign.c](copysign.c)

```c
/* \src\Python-2.7.10\Python\pymath.c  */
double
copysign(double x, double y)
{
    /* use atan2 to distinguish -0. from 0. */
    if (y > 0. || (y == 0. && atan2(y, -1.) > 0.)) {
        return fabs(x);
    } else {
        return -fabs(x);
    }
}
```

But the real thing followed. The most intense use of `copysign(x, y)` can be found inside Python’s `atan2(y, x)`, also to handle edge cases similarly as in the previous situation. Seven calls, no more, no less. It isn’t a circular construction, as it all comes down to the native `atan2`, but I hope it successfully passed all the tests.

[m_atan2.c](m_atan2.c)

```c
/* \src\Python-2.7.10\Modules\mathmodule.c */
/*
   wrapper for atan2 that deals directly with special cases before
   delegating to the platform libm for the remaining cases.  This
   is necessary to get consistent behaviour across platforms.
   Windows, FreeBSD and alpha Tru64 are amongst platforms that don't
   always follow C99.
*/

static double
m_atan2(double y, double x)
{
    if (Py_IS_NAN(x) || Py_IS_NAN(y))
        return Py_NAN;
    if (Py_IS_INFINITY(y)) {
        if (Py_IS_INFINITY(x)) {
            if (copysign(1., x) == 1.)
                /* atan2(+-inf, +inf) == +-pi/4 */
                return copysign(0.25*Py_MATH_PI, y);
            else
                /* atan2(+-inf, -inf) == +-pi*3/4 */
                return copysign(0.75*Py_MATH_PI, y);
        }
        /* atan2(+-inf, x) == +-pi/2 for finite x */
        return copysign(0.5*Py_MATH_PI, y);
    }
    if (Py_IS_INFINITY(x) || y == 0.) {
        if (copysign(1., x) == 1.)
            /* atan2(+-y, +inf) = atan2(+-0, +x) = +-0. */
            return copysign(0., y);
        else
            /* atan2(+-y, -inf) = atan2(+-0., -x) = +-pi. */
            return copysign(Py_MATH_PI, y);
    }
    return atan2(y, x);
}
```
