---
title: Computing ulp
date: 2015-12-13
author: Hrvoje Abraham
source: https://web.archive.org/web/20181125111634/https://enjoyingthedetails.com/feed/
---

[ULP](<https://en.wikipedia.org/wiki/Unit_in_the_last_place>) (unit in the last place) is the most convenient method for measuring numerical error. It is common to see absolute or relative errors being used, but these approaches do not come naturally in most cases. Using ULP, one can intuitively see how bad the result is, whether it could be a little or much better, whether there is a need for some additional improvements… The most elementary numerical operations (e.g. addition, division) should be calculated within 0.5 ulps, simple transcendental methods (e.g. sin, atan2) usually guarantee an error below 5 ulps, while the most complicated functions can have an error of about 20 ulps and more.

ULP was invented by [William M. Kahan](<http://people.eecs.berkeley.edu/~wkahan/>) in 1960, who originally defined it as: **ulp(x) is the gap between the two floating-point numbers nearest x, even if x is one of them**. Although this definition is simple and has many advantages over others, more modern developments have been made since [[Muller, 2005]](<https://dci.dci-gitlab.cines.fr/webextranet/_downloads/3dcece7eb6f5e034991e8d171c994c5b/muller.ulp.pdf>).

The following figure presents the basic concepts:

<figure><a href="ulp4.svg"><img src="ulp4.svg" width="760" height="122" alt="Representable numbers around 1 with the spacing at x, 1 and z indicated"></a></figure>

Vertical lines represent the values of consecutive representable double precision numbers. Their distribution is not uniform. As a consequence of the format defined by the IEEE-754 standard, density changes at every perfect power of 2. In this example, 1 is used for reference, although any perfect power of 2 could have been used. The connection between **ulp(1)** and machine $\epsilon$ is clearly visible. Although the value of **z** is not representable within the format, **ulp(z)** is simply the distance between two representable numbers enclosing it.

The error of some result **x** is estimated relative to the correct value scaled to ulp ‘units’:

$$
error(x) = \frac{x - correct}{ulp(correct)}.
$$

Always use the correct value to calculate ULP!

As an example, for two double precision numbers $x=2.5445347236749\color{red}{499}$ and $correct=2.5445347236749\color{green}{384}$, the error is: 

$$
error(x) = \frac{x - correct}{ulp(correct)} \approx \frac{1.154\text{e-}14}{4.44\text{e-}16} \approx 26 \, ulps.
$$

In this post I will focus on IEEE-754 double precision numbers. The following battery of tests should be used to check some double precision ULP calculation implementation. Although it is possible to construct many others, these are carefully selected to detect the most common pitfalls.

$$
\begin{aligned}\mathcal{min} &\approx 2.2250738585072014\text{e-}308 &\text{(minimal normal double)}\\
\mathcal{max} &\approx 1.7976931348623157\text{e+}308 &\text{(maximal double)}\\
\epsilon &\approx 2.220446049250313\text{e-}16 &\text{(double precision epsilon)} \end{aligned}
$$

|  | $x$ | $ulp(x)$ |
| --- | --- | --- |
| 1 | 0.0 | $2^{-1074}\approx 5\text{e-}324$ |
| 2 | $\epsilon\, min\approx 4.9406564584124654\text{e-}324$ | $2^{-1074}\approx 5\text{e-}324$ |
| 3 | $min\approx 2.2250738585072014\text{e-}308$ | $2^{-1074}\approx 5\text{e-}324$ |
| 4 | $2\,min*(1-\epsilon)\approx 4.4501477170144018\text{e-}308$ | $2^{-1074}\approx 5\text{e-}324$ |
| 5 | $2^i,\,i\in[-1021,1023]$ | $2^{i-53}$ |
| 6 | $2^i*(1+\epsilon),\,i\in[-1021,1023]$ | $2^{i-52}$ |
| 7 | $max\approx 1.7976931348623157\text{e+}308$ | $2^{971}\approx 1.99584030953472\text{e+}292$ |

It is not an easy task to find implementations of **ulp(x)** containing no errors and passing all the tests. This topic can be considered simple, but there are a lot of misconceptions and bugs out there. The most common are messing up the sign, using the next representable number to get **ulp(x)** for positive x and not handling denormalized numbers correctly. For positive x, the previous representable number should be used, as clearly demonstrated in the illustration. Otherwise you could end up with an underestimated error or overflow for **ulp(max)**. It is advisable to use **nextafter** in C or **struct.pack** in Python to obtain the most robust result. If not available, **ulp(x)** can be calculated via explicit calculation, an approach most convenient for porting to other languages and architectures, but make sure the implementation passes all the tests!

All of these approaches are demonstrated in the following C, Python and Mathematica implementations that served me well over the years. The C version utilizes **nextafter** and the Python version exploits the lexicographic ordering property of positive IEEE-754 numbers. The Wolfram Mathematica version could be tested a little bit more and maybe written more elegantly, but no problems so far. A few more are planned, for instance a C version exploiting the **frexp** method.

C:

[ulp.c](ulp.c)

```c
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
```

Python:

[ulp.py](ulp.py)

```python
from math import isnan
from struct import pack, unpack
from sys import float_info


def ulp(x):
    """
    Computing ULP of input double precision number x exploiting
    lexicographic ordering property of positive IEEE-754 numbers.

    The implementation correctly handles the special cases:
      - ulp(NaN) = NaN
      - ulp(-Inf) = Inf
      - ulp(Inf) = Inf

    Author: Hrvoje Abraham
    Date: 11.12.2015
    Revisions: 15.08.2017
               26.11.2017
    MIT License https://opensource.org/licenses/MIT

    :param x: (float) float ULP will be calculated for
    :returns: (float) the input float number ULP value
    """

    # setting sign bit to 0, e.g. -0.0 becomes 0.0
    t = abs(x)

    # converting IEEE-754 64-bit format bit content to unsigned integer
    ll = unpack('Q', pack('d', t))[0]

    # computing first smaller integer, bigger in a case of ll=0 (t=0.0)
    near_ll = abs(ll - 1)

    # converting back to float, its value will be float nearest to t
    near_t = unpack('d', pack('Q', near_ll))[0]

    # abs takes care of case t=0.0
    return abs(t - near_t)


if __name__ == '__main__':
    assert ulp(-0.0) == 5e-324
    assert ulp(0.0) == 5e-324
    assert ulp(4.9406564584124654e-324) == 5e-324
    assert ulp(4.4501477170144018e-308) == 5e-324
    assert ulp(2.220446049250313e-16) == 2.465190328815662e-32
    assert ulp(1.7976931348623157e+308) == 1.99584030953472e+292
    assert isnan(ulp(float('nan')))
    assert ulp(float('-inf')) == float('inf')
    assert ulp(float('inf')) == float('inf')

    for e in range(-1021, 1023 + 1):
        assert ulp(float(2 ** e)) == float(2 ** (e - 53))
        assert ulp(float(2 ** e) * (1 + float_info.epsilon)) == float(2 ** (e - 52))
```

Wolfram Mathematica:

[ulp.wl](ulp.wl)

```wolfram
(* Calculating ULP of double precision x by explicitly calculating
 * the value of the least significant bit towards the nearest representable double.
 * Author: Hrvoje Abraham
 * Date: 21.12.2015
 * Revisions: 15.08.2017
 * MIT License https://opensource.org/licenses/MIT 
 *)

ulp[x_]:=
  Module[{machEps, machMin, t, l, u},
    {machEps, machMin, t} =
      SetPrecision[{$MachineEpsilon, $MinMachineNumber, Abs[x]}, \[Infinity]];
    If[t <= 2 machMin,
      machEps*machMin,
      l = Log[2, t];
      u = Floor[l];
      If[l > u, 2^(u - 52), 2^(u - 53)]
    ]
  ];
```

[ulp_2015.py](ulp_2015.py) · [ulp1.py](ulp1.py) · [ulp1.c](ulp1.c) · [ulp.nb](ulp.nb)
