---
title: Floating point error estimation with Mathematica
date: 2015-12-22
author: Hrvoje Abraham
source: https://www.tumblr.com/ahrvoje-blog/135731116738/floating-point-error-estimation-with-mathematica
---

Floating point calculation is rarely correct to all significant bits. Operating in some fixed precision format, most often there are no means to take care of all bits needed to get a perfectly correct result. Some of just a few exceptions are multiplication by $0.5$ and division by $2$, which can be executed without losing a single significant bit for most representable values. But, for instance, this is not the case for division by $3$, and in a lot of cases you will lose the last significant bit so after multiplying by $3$ you will not get the original value back.

Combining more numerical operations into some complex method, it is possible to lose a lot of precision (bits) in the process. This is the main distinction between great, good, bad or catastrophic implementations. It is said that only 5% of developers are even aware of this aspect of programming, and only a few pursue enhancements in this aspect.

To be able to analyse the quality of any floating point result, it is essential to obtain a more precise one, even infinitely precise if possible. This is a perfect task for Wolfram Mathematica. The default floating point format in WM is the IEEE-754 compliant double precision format, obtained with `N[x]` without additional arguments, i.e. do not use something like `N[x,5]` for this purpose. The other way around, the exact (infinitely precise) value of some double precision number $x$ is obtained with `SetPrecision[x,\[Infinity]]`. Now let’s check the error of the WM `Sqrt[x]` function for the double precision value $x=11.13$.

[ulp.wl](../computing_ulp/ulp.wl) · [fperror.nb](fperror.nb)

```wolfram
(* double precision x *)
xDouble = 11.13
(* double precision sqrt(double x) *)
sqrtDouble = Sqrt[xDouble]
(* exact value of double precision sqrt(double x) *)
sqrtDoubleExact = SetPrecision[sqrtDouble, \[Infinity]]
(* exact value of double precision x *)
xExact = SetPrecision[xDouble, \[Infinity]]
(* exact value of sqrt(exact x) *)
sqrtExact = Sqrt[xExact]
(* error of exact value of double precision sqrt(double x)
 * compared to exact value of sqrt(exact x) *)
sqrtError = (sqrtDoubleExact - sqrtExact)/ulp[sqrtExact]
(* error to 2 significant digits *)
(* -0.47 ulps *)
N[sqrtError, 2]
```

The result is $-0.47$ ulps. On most architectures the `sqrt(x)` method is implemented to maximal accuracy, so the error should never be larger than $0.5$ ulps in absolute value, meaning all bits are correct. It is **very important** to note that the exact value of the double precision value $11.13$ is not $1113/100$, as it is not representable by the format, but it is equal to: 

$$
xExact=11.1300000000000007815970093361102044582366943359375,
$$

or more compactly: 

$$
xExact=6265632981579203/562949953421312.
$$

This value, calculated on line 8, has to be used to calculate the exact result, not $1113/100$! There are some more details in the workflow so it should be followed precisely.

The following WM code computes and plots the ULP error of WM’s `Sqrt[x]` for $i/100,\, i\in[1,10000]$ double precision values. This approach is suitable for every function which can be evaluated to high precision in WM.

[sqrterror.nb](sqrterror.nb)

```wolfram
f[x_] := Sqrt[x]

infPrec[x_] := SetPrecision[x, \[Infinity]];
error[f_, x_] := Block[{correct = f[infPrec[x]]}, (infPrec[f[x]] - correct)/ulp[correct]]

errors = Table[{i/100, error[f, N[i/100]]}, {i, 1, 10000}];
ListPlot[errors,
 PlotRange -> All, Frame -> True, Axes -> True,
 GridLines -> {{}, {{-0.5, {Red, Dashed, Thick}}, {0.5, {Red, Dashed, Thick}}}},
 FrameLabel -> {Style["x", FontSize -> 20], 
   Style["error(Sqrt[x]) [ULPs]", FontSize -> 20]}
]
```

As expected, `Sqrt[x]` does not show any sign of weakness. The most likely scenario is that for a double precision argument the calculation ends up on the processor’s (hardware) implementation of the method which is most surely superb. It would be a HUGE deal if the error turns out to be larger than $0.5$ ulps for any input value!

[![Error in Mathematica square roots with reference lines at plus and minus half an ULP](sqrt_error_ULPs.png){width=760}](sqrt_error_ULPs.png)
