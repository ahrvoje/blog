/* Calculating ULP of double precision x
 * using nextafter convenience method.
 * Author: Hrvoje Abraham
 * Date  : 12.12.2015
 * MIT License https://opensource.org/licenses/MIT */
#include <math.h>

double ulp(double x)
{
    if (isnan(x)) {
        return NAN;
    }

    double t = fabs(x);
    return t - nextafter(t, -INFINITY);
}