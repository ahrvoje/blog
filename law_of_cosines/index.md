---
title: Numerically stable law of cosines
date: 2015-12-08
author: Hrvoje Abraham
source: https://web.archive.org/web/20181125111634/https://enjoyingthedetails.com/feed/
---

Far too often, software implementations of various numerical algorithms use the following relation for the triangle law of cosines: 

$$
\tag{1} c^2=a^2+b^2-2ab\,\cos(\gamma).
$$

Although mathematically correct, this relation is numerically unstable. In the case of $a\approx b$ and $\gamma\approx 0$, the triangle side $c$ will be calculated with a considerable numerical error. The reason is that in this case the difference of two large quantities, $a^{2}+b^{2}$ and $2ab\,\cos(\gamma)$, is very small, so most of the significant bits are canceled out.

This situation can be avoided using a numerically stable formula. It seems this can’t be googled out, so I hope this post will make a difference. According to William M. Kahan’s [Miscalculating Area and Angles of a Needle-like Triangle](<https://people.eecs.berkeley.edu/~wkahan/Triangle.pdf>) one should use: 

$$
\tag{2} c^2=(a-b)^2+4ab\,\sin^2(\gamma/2).
$$

In (2) the result is obtained by taking the sum of two small terms, not taking the difference of two large terms as in (1).

A comparison of both relations in the case $a=b=1$ computed in double precision is shown in the following table. The result is completely contained within the second term of (2), which is calculated without cancellation.

| $\gamma$ | $c^2$ eq. (1) | $c^2$ eq. (2) | $c^2$ reference |
| --- | --- | --- | --- |
| 1 | 0.9193953882637207 | 0.9193953882637206 | 0.919395388263720565 |
| 0.01 | 9.999916666947328e-05 | 9.999916666944443e-05 | 9.99991666694444394e-5 |
| 1e-6 | 1.000088900582341e-12 | 9.999999999999166e-13 | 9.99999999999916666e-13 |
| 1e-12 | 0.0 | 1e-24 | 9.99999999999999999999999917e-25 |
