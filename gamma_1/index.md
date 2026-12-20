---
title: Gamma function: Mathematica vs. Python vs. SciPy
date: 2015-12-24
author: Hrvoje Abraham
source: https://www.tumblr.com/ahrvoje-blog/135605849363/gamma-function-mathematica-vs-python-vs-scipy
---

Using the methods and criteria established in the previous posts, I will compare the accuracy of the Wolfram Mathematica 10, Python 3 and SciPy 0.16 implementations of the [gamma function](https://en.wikipedia.org/wiki/Gamma_function) for double precision arguments.

As presented in the plots below, both the Python `math.gamma(x)` and the SciPy `scipy.special.gamma(x)` implementations are very accurate with an average error below $1\, ulp$ and a maximal error below $6\, ulps$ on most of the domain.

On the other hand, the Mathematica implementation excels for $x \lt 10$, but something goes very wrong starting from $x \approx 34$, and gets totally out of control for $x \gt 50$. The error becomes larger than $500\, ulps$, reaching $1800\, ulps$ at some points. It also gets seriously disbalanced with the error being spread asymmetrically about the x axis.

After a short review of what could go wrong, I recalled that some tend to use the **loggamma(x)** function to evaluate **gamma(x)** for large arguments. After checking Mathematica’s `LogGamma[x]` ‘error signature’, the proof was in that this really is the case. As illustrated in the last plot, `LogGamma[x]` has the same domain cut-points and disbalances. This most certainly means Mathematica exponentiates `LogGamma[x]` to evaluate `Gamma[x]` for $x\gt 50$. This approach is a classical numerical pitfall which generates inaccuracy in the last 10 mantissa bits and catapults the error into the $1000\, ulps$ range. The Log-Exp interplay was the very reason why [extended precision](https://en.wikipedia.org/wiki/Extended_precision#Need_for_the_80-bit_format) formats were introduced in the first place! Wolfram should seriously rework the implementation by either removing the dependency on `LogGamma[x]` or by computing it in extended precision format.

Due to large differences, some results are presented in separate plots for $x\lt 50$ and the rest of the domain.

[![Gamma error in ULPs for Mathematica 10, Python 3 and SciPy 0.16 up to x = 50](gamma_1.png){width=760}](gamma_1.png)

[![Moving average of the gamma error for all three implementations up to x = 50](gamma_2.png){width=760}](gamma_2.png)

[![Gamma error in ULPs for Python 3 and SciPy 0.16 over the full interval](gamma_3.png){width=760}](gamma_3.png)

[![Moving average of the gamma error for Python 3 and SciPy 0.16](gamma_4.png){width=760}](gamma_4.png)

[![Gamma error in ULPs for Mathematica 10 over the full interval](gamma_5.png){width=760}](gamma_5.png)

[![Moving average of the gamma error for Mathematica 10](gamma_6.png){width=760}](gamma_6.png)

[![LogGamma error in ULPs for Mathematica 10](gamma_7.png){width=760}](gamma_7.png)
