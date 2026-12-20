---
title: Gamma function part 2: Matlab vs. Maple vs. Netlib
date: 2016-01-07
author: Hrvoje Abraham
source: https://www.tumblr.com/ahrvoje-blog/136838862828/gamma-function-part 2-matlab-vs-maple-vs-netlib
---

Motivated by the discovery of the high error level of Wolfram Mathematica’s implementation of gamma function for positive real arguments, as described in the previous post, I investigated the quality of the following three notable implementations: [Matlab](http://www.mathworks.com/products/matlab/) R2015b, [Maple](http://www.maplesoft.com/products/maple/) 2015 and [Netlib](http://www.netlib.org/) [Cephes Math Library](http://www.netlib.org/cephes).

Matlab and Maple are well known commercial products. Netlib is a collection of free numerical library sources in C and Fortran available without restrictions, widely used in projects such as CERN’s [ROOT](https://root.cern.ch/) framework. The gamma function is available in the Cephes cprob.tgz archive.

Again, the results are a bit surprising. Matlab exhibits a high level of inaccuracy with an error signature similar to that of Mathematica. Looks like it uses a good approximation for $x \lt 12$, but then most probably switches to the `loggamma` technique which soon generates errors in the range of a few hundred ULPs.

Maple is an interesting case. I have never seen such an error signature. Also, the error is very low for $0.75 \lt x \lt 2.25$ with the value mostly below 0.5 ULPs (theoretical limit) and always below 0.6 ULPs. This is very impressive! It escalates from that point forward in an interesting step pattern and soon reaches the level of hundreds of ULPs. It is generally better than Matlab and Mathematica.

Netlib results are excellent with the error always below 6 ULPs. It is clearly visible that the Netlib error is equivalent to the SciPy error, suggesting it uses this implementation as well. I was not aware of this fact before starting to write this post. According to the source code, recurrence reduction is used for $x \le 33$ and Stirling’s formula for $x \gt 33$. Judging from the error plot, it would probably be better to put this domain cut at $x = 15$. It could potentially reduce the maximal error level.

Conclusion: all proprietary commercial implementations of the gamma function are bad, Matlab being the worst and Maple being great in the $0.75 \lt x \lt 2.25$ interval, almost within the theoretical limit. Open source solutions take a clear victory. All should take a good look at how Netlib (used by SciPy, ROOT, …) did it!

[![Gamma error in ULPs for Matlab R2015b and Maple 2015](matlab_maple_gamma.png){width=760}](matlab_maple_gamma.png)

[![Gamma error near the origin for Matlab R2015b and Maple 2015](matlab_maple_gamma_small.png){width=760}](matlab_maple_gamma_small.png)

[![Netlib gamma error in ULPs over the full interval](netlib_gamma_green.png){width=760}](netlib_gamma_green.png)
