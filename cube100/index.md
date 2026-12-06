---
title: The capacitance of a cube to 100 decimal places
date: 2026-12-06
author: Hrvoje Abraham, Fable 5.2, GPT-6.2 Astra
doi: 10.5281/zenodo.24898847
---

The capacitance of a metal cube of side $s$ is $4\pi\varepsilon_0 s$ times a fixed number $\kappa$. [The first post](../cube/) gave $\kappa$ to 60 decimal places. This post gives 100:

$$
\small
\begin{gathered}
C_{\rm cube}=4\pi\varepsilon_0 s\,\kappa,\\[2pt]
\begin{aligned}
\kappa\approx0.&66067\,81540\,99567\,99915\,62901\\
&45458\,39985\,95531\,81766\,13259\\
&29534\,44905\,46159\,63927\,47892\\
&03198\,85104\,67626\,52104\,98997 .
\end{aligned}
\end{gathered}
$$

Two meshes give this estimate when rounded to 100 decimal places. On each mesh the last two readings round to it, and the rounded string was the same in six more steps. The two meshes differ by $4.2\cdot10^{-102}$. The estimated error of the 100-place value is $3\cdot10^{-101}$: the rounding to 100 places gives $2.2\cdot10^{-101}$ of it, and the difference between the meshes $0.4\cdot10^{-101}$. This is an estimate, as in all earlier work on this number. It is not a proved bound, and the places 80 to 100 rest on one method.

The method is Ramm’s iteration, as in Part IV of the first post. The program is new. It ran on a desktop processor, an Intel Core i9-13900K with 64 GB of memory and no graphics card, for 13 hours and 49 minutes. A second program then made all stages on a graphics card, with exact matrix products in residue arithmetic. It gave the same readings at each step to $3\cdot10^{-117}$, and it took 2 hours and 19 minutes for the two meshes: [a second run on a graphics card](#a-second-run-on-a-graphics-card). [Technical paper (PDF)](cube_capacitance_100.pdf) and [programs and run records](cube100-programs.zip)

The post answers four questions.

- What was known? [The history of the number](#what-was-known) from 1947 to 2026.
- Why does the method work, and what limits it? [Ramm’s iteration](#ramm-s-iteration), [edges and vertices](#edges-and-vertices), [the mesh and its error](#the-mesh-and-its-error).
- How can a desktop processor do it? [A sum of Gaussians](#the-kernel-as-a-sum-of-gaussians), [a hierarchy of blocks](#one-transfer-as-a-hierarchy-of-blocks), [exact arithmetic](#exact-arithmetic-with-20-bit-limbs), [Chebyshev steps](#chebyshev-steps-from-a-warm-start), [two readings](#two-readings-of-one-field).
- How good is the evidence, and how can you do it again? [The four-value rule](#the-four-value-rule), [what supports which digits](#what-supports-which-digits), [how to reproduce the result](#how-to-reproduce-the-result).

## What was known

Put a charge $Q$ on an isolated conductor. The charge moves until the surface has one potential $V$ against infinity, and $C=Q/V$ is the capacitance. A sphere of radius $R$ has $C=4\pi\varepsilon_0R$. A cube of side $s$ has $C=4\pi\varepsilon_0 s\,\kappa$, and the literature gives no closed form for $\kappa$. In units where a point charge $q$ gives the potential $q/r$ at the distance $r$, a unit cube with the charge 1 has the potential $V=1/\kappa$.

**Bounds.** The first results were bounds. Pólya compared the cube with other solids and proved $0.62033<\kappa<0.71055$. Daboni gave $0.654<\kappa<0.676$, and Payne and Weinberger proved $0.653\le\kappa\le0.672$. Two more bounds are known to me only from abstracts: the lower bound $0.639273$ of McMahon and the upper bound $0.66755$ of Parr. [Pólya (1947), p. 205](https://doi.org/10.1080/00029890.1947.11991813), Daboni (1953), equation (10), [Payne and Weinberger (1954), equation (2.27)](https://doi.org/10.1002/sapm1954331291), McMahon (1953) and [Parr (1961)](https://doi.org/10.1137/0109030)

**Subareas.** The first values came from the method of subareas. Divide the surface into small squares, put a constant charge density on each square, and solve a linear system that makes the potential equal at the centres of all squares. Maxwell used 36 subareas for a square plate. Reitan and Higgins used 216 subareas for the cube and got $0.6555$. [Maxwell’s Note 22 in Cavendish (1879), pp. 426–427](https://archive.org/details/electricalresear00caveuoft) and [Reitan and Higgins (1951)](https://doi.org/10.1063/1.1699929)

**Extrapolation.** A finer division gives a better value, and the values of a sequence of divisions can be extrapolated to an infinite number of subareas. Goto, Shi and Yoshida did this with subareas and gave $0.6606747\pm5\cdot10^{-7}$. Read did it with boundary elements and gave $0.6606785\pm6\cdot10^{-7}$. In 2004 Mascagni and Simonov still named the value of Read as the most accurate. [Goto, Shi and Yoshida (1992)](https://doi.org/10.1016/0021-9991(92)90313-N), [Read (1997)](https://doi.org/10.1006/jcph.1996.5519) and [Mascagni and Simonov (2004), Table 1](https://www.cs.fsu.edu/~mascagni/papers/RIJP2003_6.pdf)

**Random walks.** A walk needs no mesh, and its error falls only as the square root of the number of walks. Given, Hubbard and Douglas reached 5 places in 1997. Hwang and Mascagni reached $0.6606782\pm10^{-7}$ with walks on planes, the first value that is nearer than the value of Read. Hwang, Mascagni and Won ran a Monte Carlo method in parallel and gave $0.66067813$. Helsing and Perfekt name its relative precision, $10^{-7}$, as the highest before their work. [Given, Hubbard and Douglas (1997), equation (4.3)](https://zenodo.org/record/1232952), [Hwang and Mascagni (2004)](https://doi.org/10.1063/1.1664031), [Mascagni and Simonov (2004)](https://www.cs.fsu.edu/~mascagni/papers/RIJP2003_6.pdf) and [Hwang, Mascagni and Won (2010)](https://doi.org/10.1016/j.matcom.2008.03.003)

**Integral equations.** Boundary element programs gave 5 to 7 places. Then Helsing and Perfekt solved an integral equation of the second kind with a Nyström method and a recursive treatment of the edges and vertices. Their value $0.66067815409957$ has a relative error of $10^{-13}$. In 2019 Betcke, Haberl and Praetorius still used it as “the best approximation available”. [Helsing and Perfekt (2013), Table 1](https://arxiv.org/abs/1203.5997) and [Betcke, Haberl and Praetorius (2019)](https://arxiv.org/abs/1901.08393)

Before 2026 I found no published value with more than 14 correct places. The collection of constants of Finch and the OEIS have no more. [Finch (2014)](https://oeis.org/A249205/a249205.pdf)

The table has each published value that I confirmed in its source or in a table of a later paper. The error is the difference from the 100-place value of this post. The error in brackets is the estimated error of the 100-place value: it is an estimate and not a difference. A row in bold is the most accurate value at its time.

| Year | Authors | Method | $\kappa$ | Error |
|---:|:---|:---|:---|---:|
| **1951** | **Reitan, Higgins** | **216 subareas** | **0.6555** | $\mathbf{5.2\cdot10^{-3}}$ |
| 1953 | Cahill, Davis | fit on points | 0.6835 | $2.3\cdot10^{-2}$ |
| **1961** | **Van Bladel, Mei** | **subareas** | **0.65565** | $\mathbf{5.0\cdot10^{-3}}$ |
| **1967** | **Cochran** | **charge distribution** | **0.6596** | $\mathbf{1.1\cdot10^{-3}}$ |
| **1992** | **Goto, Shi, Yoshida** | **extrapolated subareas** | **0.6606747** | $\mathbf{3.5\cdot10^{-6}}$ |
| **1997 Mar** | **Given, Hubbard, Douglas** | **first-passage walks** | **0.660675** | $\mathbf{3.2\cdot10^{-6}}$ |
| **1997 May** | **Read** | **extrapolated boundary elements** | **0.6606785** | $\mathbf{3.5\cdot10^{-7}}$ |
| 2001 | Mansfield, Douglas, Garboczi | path integration | 0.660692 | $1.4\cdot10^{-5}$ |
| **2004 Apr 1** | **Hwang, Mascagni** | **walks on planes** | **0.6606782** | $\mathbf{4.6\cdot10^{-8}}$ |
| 2004 Apr 10 | Mascagni, Simonov | walks on the boundary | 0.6606780 | $1.5\cdot10^{-7}$ |
| 2004 Sep | Wintle | walks, Kelvin inversion | 0.6606 | $7.8\cdot10^{-5}$ |
| 2008 | Lazić, Štefančić, Abraham | boundary elements | 0.66067786 | $2.9\cdot10^{-7}$ |
| 2009 | Mukhopadhyay, Majumdar | boundary elements | 0.6606746 | $3.6\cdot10^{-6}$ |
| **2010** | **Hwang, Mascagni, Won** | **walks, in parallel** | **0.66067813** | $\mathbf{2.4\cdot10^{-8}}$ |
| **2013** | **Helsing, Perfekt** | **integral equation** | **0.66067815409957** | $\mathbf{2.0\cdot10^{-15}}$ |
| 2019 | Betcke, Haberl, Praetorius | adaptive boundary elements | 0.6606774253 | $7.3\cdot10^{-7}$ |
| **2026 Dec 1** | **Abraham et al. (first post)** | **Ramm’s iteration** | **60 places** | $\mathbf{4.6\cdot10^{-61}}$ |
| **2026 Dec 5** | **Abraham et al. (this post)** | **Ramm’s iteration** | **100 places** | ($\mathbf{3\cdot10^{-101}}$) |

Notes on the table. I know the value of Cochran only from the abstract of his thesis. The values of Goto, Shi and Yoshida and of Read are from Table 1 of Mascagni and Simonov. The value of Hwang, Mascagni and Won is from Table 1 of Helsing and Perfekt. The value of Betcke, Haberl and Praetorius is their own best value; they did not try to pass Helsing and Perfekt. [Lazić, Štefančić and Abraham (2008)](https://doi.org/10.1016/j.enganabound.2007.06.004)

Two more works are known to me only from their records: Bontzios, Dimopoulos and Hatzopoulos (2011), with a genetic algorithm on the method of images, and Yu, Zhai, Zhuang and Chen (2013), with a floating random walk for conductors with rectangular faces. I could not read their values for the cube, so they are not in the table. [Bontzios, Dimopoulos and Hatzopoulos (2011)](https://doi.org/10.1016/j.simpat.2010.10.002) and [Yu, Zhai, Zhuang and Chen (2013)](https://doi.org/10.1016/j.simpat.2013.01.003)

**Stated errors.** None of these values has a proved error bound. The authors give a statistical error or an estimate from a sequence of meshes. This post gives an estimate of the same kind in the section on [the four-value rule](#the-four-value-rule).

<figure>
<svg viewBox="0 0 720 400" width="720" role="img" aria-label="Accuracy of published values of the cube capacitance against the year. From 1951 to 2010 the values have 2 to 8 correct places. Helsing and Perfekt have 14 in 2013. This project has 60, 72 and 100 places in 2026." style="max-width:100%;height:auto;font-family:inherit">
<line x1="41.6" y1="351.9" x2="699.2" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="41.6" y1="292" x2="699.2" y2="292" stroke="var(--rule)" stroke-width="1"/>
<line x1="41.6" y1="232.2" x2="699.2" y2="232.2" stroke="var(--rule)" stroke-width="1"/>
<line x1="41.6" y1="172.3" x2="699.2" y2="172.3" stroke="var(--rule)" stroke-width="1"/>
<line x1="41.6" y1="112.4" x2="699.2" y2="112.4" stroke="var(--rule)" stroke-width="1"/>
<line x1="41.6" y1="52.5" x2="699.2" y2="52.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="79.4" y1="28.6" x2="79.4" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="155" y1="28.6" x2="155" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="230.6" y1="28.6" x2="230.6" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="306.2" y1="28.6" x2="306.2" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="381.7" y1="28.6" x2="381.7" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="457.3" y1="28.6" x2="457.3" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="532.9" y1="28.6" x2="532.9" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="608.5" y1="28.6" x2="608.5" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="41.6" y1="351.9" x2="699.2" y2="351.9" stroke="var(--ink)" stroke-width="1.6"/>
<text x="33.8" y="356.3" font-size="13" fill="var(--muted)" text-anchor="end">0</text>
<text x="33.8" y="296.4" font-size="13" fill="var(--muted)" text-anchor="end">20</text>
<text x="33.8" y="236.6" font-size="13" fill="var(--muted)" text-anchor="end">40</text>
<text x="33.8" y="176.7" font-size="13" fill="var(--muted)" text-anchor="end">60</text>
<text x="33.8" y="116.8" font-size="13" fill="var(--muted)" text-anchor="end">80</text>
<text x="33.8" y="57" font-size="13" fill="var(--muted)" text-anchor="end">100</text>
<text x="79.4" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">1950</text>
<text x="155" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">1960</text>
<text x="230.6" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">1970</text>
<text x="306.2" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">1980</text>
<text x="381.7" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">1990</text>
<text x="457.3" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">2000</text>
<text x="532.9" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">2010</text>
<text x="608.5" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">2020</text>
<text x="370.4" y="392.9" font-size="15.6" fill="var(--ink)" text-anchor="middle">year of publication</text>
<text x="7.8" y="16.3" font-size="13.7" fill="var(--muted)" text-anchor="start">decimal places (−log<tspan dy="3.5" font-size="10.4">10</tspan><tspan dy="-3.5"> of the difference to the 100-place value)</tspan></text>
<circle cx="87" cy="345.1" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Reitan and Higgins (1951): 0.6555, 2.3 places</title></circle>
<circle cx="102.1" cy="347" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Cahill and Davis (1953): 0.6835, 1.6 places</title></circle>
<circle cx="162.5" cy="345" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Van Bladel and Mei (1961): 0.65565, 2.3 places</title></circle>
<circle cx="207.9" cy="343" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Cochran (1967): 0.6596, 3.0 places</title></circle>
<polygon points="434.6,330 440.1,335.4 434.6,340.9 429.2,335.4" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>Given, Hubbard and Douglas (1997): 0.660675, 5.5 places</title></polygon>
<polygon points="464.9,331.9 470.3,337.4 464.9,342.8 459.4,337.4" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>Mansfield, Douglas and Garboczi (2001): 0.660692, 4.9 places</title></polygon>
<polygon points="487.6,324.5 493,329.9 487.6,335.4 482.1,329.9" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>Hwang and Mascagni (2004): 0.6606782, 7.3 places</title></polygon>
<polygon points="490.6,326 496,331.5 490.6,337 485.1,331.5" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>Mascagni and Simonov (2004): 0.6606780, 6.8 places</title></polygon>
<polygon points="493.6,334.1 499.1,339.6 493.6,345.1 488.1,339.6" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>Wintle (2004): 0.6606, 4.1 places</title></polygon>
<circle cx="396.9" cy="335.6" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Goto, Shi and Yoshida (1992): 0.6606747, 5.5 places</title></circle>
<circle cx="437.7" cy="332.6" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Read (1997): 0.6606785, 6.5 places</title></circle>
<circle cx="517.8" cy="332.3" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Lazić, Štefančić and Abraham (Robin Hood method) (2008): 0.66067786, 6.5 places</title></circle>
<circle cx="525.4" cy="335.6" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Mukhopadhyay and Majumdar (2009): 0.6606746, 5.4 places</title></circle>
<polygon points="532.9,323.6 538.4,329.1 532.9,334.6 527.5,329.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>Hwang, Mascagni and Won (2010): 0.66067813, 7.6 places</title></polygon>
<circle cx="555.6" cy="307.9" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Helsing and Perfekt (2013): 0.66067815409957, 14.7 places</title></circle>
<circle cx="600.9" cy="333.5" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Betcke, Haberl and Praetorius (2019): 0.6606774253, 6.1 places</title></circle>
<rect x="656.9" y="167.5" width="7.6" height="7.6" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>first post: 60 places</title></rect>
<rect x="656.9" y="129.7" width="7.6" height="7.6" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>earlier meshes of this project: 72 places</title></rect>
<rect x="655.8" y="47.7" width="9.7" height="9.7" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>this post: 100 places</title></rect>
<text x="650.3" y="57" font-size="13" fill="var(--ink)" text-anchor="end">this post: 100 places</text>
<text x="650.3" y="137.9" font-size="13" fill="var(--ink)" text-anchor="end">earlier meshes: 72</text>
<text x="650.3" y="175.7" font-size="13" fill="var(--ink)" text-anchor="end">first post: 60</text>
<text x="550.4" y="301.4" font-size="13" fill="var(--ink)" text-anchor="end">Helsing and Perfekt 2013: 14</text>
<text x="83.1" y="333.4" font-size="13" fill="var(--ink)" text-anchor="start">Reitan and Higgins 1951: 2</text>
<text x="492.8" y="319.5" font-size="13" fill="var(--ink)" text-anchor="end">Hwang and Mascagni 2004: 7</text>
<circle cx="70.2" cy="41.6" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<text x="89.7" y="46" font-size="13" fill="var(--ink)" text-anchor="start">subareas, boundary elements, integral equations</text>
<polygon points="70.2,55.6 75.7,61.1 70.2,66.6 64.7,61.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"></polygon>
<text x="89.7" y="65.5" font-size="13" fill="var(--ink)" text-anchor="start">random walks</text>
<rect x="66.4" y="76.8" width="7.6" height="7.6" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"></rect>
<text x="89.7" y="85" font-size="13" fill="var(--ink)" text-anchor="start">this project (Ramm’s iteration)</text>
</svg>
<figcaption>Correct decimal places of the published values of κ against the year of publication. One mark is one row of the table; its height is −log<sub>10</sub> of the error. Circles: subareas, boundary elements and integral equations. Diamonds: random walks. Squares: Ramm’s iteration in this project (60 places in the first post, 72 places on the earlier meshes, 100 places here).</figcaption>
</figure>

The first post reached 20 and 26 places with a boundary element method, and 60 places with Ramm’s iteration on a graphics card. A later form of that program, with a charge reading of its own, then ran 15 meshes from $(52,36)$ to $(132,94)$. Its two finest meshes, with 131 and 132 nodes for each interval, agree to 72 places. I call these 15 meshes the earlier meshes. They are not published. Their records are in the package of this post, and I use them here as tests.

**In SI units.** A cube of side 1 m has the capacitance 73.510 358 53 pF. The last digit is uncertain by 1, because the electric constant $\varepsilon_0$ is known to a relative uncertainty of $1.6\cdot10^{-10}$. Thus $\kappa$ is now known much better than any capacitance in farads can be. [CODATA 2022 value of $\varepsilon_0$](https://physics.nist.gov/cgi-bin/cuu/Value?ep0)

## The method as a recipe

This section gives the full method in ten steps. The later sections give the reasons, the tests and the details.

**Terms.**

- **Cube.** A metal cube of side 1. A point charge $q$ makes the potential $q/r$ at the distance $r$.
- **Surface.** The six faces of the cube.
- **Equilibrium charge $\sigma$.** The surface charge density of the cube at rest, when its total charge is 1. It is not known. It is dense near the edges and the vertices.
- **Voltage $V$.** The potential that $\sigma$ makes. It has the same value at each point of the surface. The capacitance is the total charge divided by $V$, thus $\kappa=1/V$.
- **Field.** A function on the surface: one number for each surface point. Each field of this method is a potential. No field is a charge.
- **Mean of a field $f$ with the weight $w$.** The number $\int w\,f\,dS\,/\int w\,dS$, with the two integrals over the surface. The area mean has $w=1$. The $\sigma$-mean has $w=\sigma$.
- **Transfer.** The operation $P$ that makes a new field $Pf$ from a field $f$. Take a point $x$ of one face, not on an edge. The value of $Pf$ at $x$ is a mean of the values $f(y)$ over all points $y$ of the five faces that do not contain $x$.

$$
(Pf)(x)=\int K(x,y)\,f(y)\,dS_y,\qquad K(x,y)=\frac{n_y\cdot(y-x)}{2\pi\,|x-y|^3}.
$$

Here $n_y$ is the unit normal of the face of $y$, and it points out of the cube. The weight $K(x,y)\,dS_y$ is positive, and the weights of all $y$ add up to 1.

**Four facts.**

1. A transfer does not change a constant field: if $f$ has the same value at each point, then $Pf=f$.
2. A transfer does not change the $\sigma$-mean of a field. In general it changes the area mean.
3. A transfer makes a field more even: the difference between its largest and its smallest value falls.
4. Let $g$ be the potential that a charge of total 1 makes on the surface when its density is the same at each point. The field $g$ is not constant. Its $\sigma$-mean is $V$.

Consequence: the fields $g$, $Pg$, $PPg$, … go to a constant field (fact 3). Each of them has the $\sigma$-mean $V$ (facts 2 and 4). A constant field is equal to each of its means. So the constant is $V$. This is [Ramm’s iteration](#ramm-s-iteration). It finds $V$, and it does not compute $\sigma$.

**The steps.**

**1. Make the mesh.** Store a field on one quarter of one face: the points with $0<s,t<1/2$, where $s$ and $t$ are the distances from the two edges of the face that meet at one vertex. The symmetry of the cube gives the field at each other surface point. Cut the range of $s$ into $L$ intervals:

$$
\left[\tfrac18,\tfrac12\right],\quad\left[\tfrac1{32},\tfrac18\right],\quad\left[\tfrac1{128},\tfrac1{32}\right],\quad\dots,\quad\left[0,\;\tfrac12\,4^{1-L}\right].
$$

Each interval is 4 times shorter than the one before it, and the last one ends at the edge. Put $k$ Gauss–Legendre nodes in each interval. Do the same for $t$. One interval of $s$ and one interval of $t$ make a patch with $k^2$ nodes. A field is stored as its values at the nodes. Inside a patch the field is the polynomial of degree $k-1$ in $s$ and in $t$ that has these values. Use two meshes: mesh A with $k=192$ and $L=120$, and mesh B with $k=189$ and $L=119$.

**2. Compute a transfer.** For each node $x$, the integral over $y$ is a sum over all patches of the five faces. In each patch, $f$ is its polynomial. Replace $1/r^3$, with $r=|x-y|$, by a sum of Gaussians:

$$
\small
\frac{1}{r^{3}}\approx\frac{4h}{\sqrt\pi}\sum_{\nu=-4747}^{9664}\tau_\nu^{3}\,e^{-r^2\tau_\nu^2},\qquad \tau_\nu=e^{\nu h},\quad h=\frac{\ln4}{75}.
$$

The relative error of this sum is $1.1\cdot10^{-113}$. A Gaussian of $r$ is a product of one Gaussian for each coordinate. So the integral over a patch is a product of two integrals in one dimension, each of a Gaussian times a polynomial over one interval. These have a closed form. Keep each field value with 420 fraction bits, and make each matrix product as an exact sum of integers.

**3. Test the transfer.** Compute the transfer of the field that is 1 at each node. By fact 1 the result is 1 at each node. On mesh A the largest difference from 1 was $2.1\cdot10^{-115}$.

**4. Make the start field $v_0$.** Two choices have the $\sigma$-mean $V$.

- $v_0=g$, computed at each node from its closed form. Its largest value is 0.35 above its smallest.
- $v_0=g+PH-H$, where $H$ is a field from a smaller mesh that is near a solution of $H-PH=g-V$. The field $PH-H$ has the $\sigma$-mean 0 (fact 2). In the run, no node value of this $v_0$ differed from $V$ by more than $5.5\cdot10^{-28}$. The run used this choice.

**5. Do the steps.** Ramm’s step is $v_{j+1}=Pv_j$. The run used a faster step, which also computes one transfer. Set $m=7/20$ and $z=13/7$. Let $T_0=1$, $T_1=z$ and $T_{j+1}=2z\,T_j-T_{j-1}$. For a field $f$, let $Qf$ be the field of the first line. Then

$$
\begin{aligned}
Qf&=\frac{Pf-m\,f}{1-m},\\[2pt]
v_1&=Qv_0,\\[2pt]
v_{j+1}&=(1+\beta_j)\,Qv_j-\beta_j\,v_{j-1},\qquad \beta_j=\frac{T_{j-1}}{T_{j+1}}.
\end{aligned}
$$

Each field $v_j$ has the $\sigma$-mean $V$. The run made 58 steps on each mesh.

**6. Estimate $V$ from the field $v_j$.** On the mesh $(k,L)$ the fields $v_j$ go to a constant field. Call its value $V_{k,L}$. It is not exactly $V$; step 9 gives the difference. A reading of $v_j$ is its mean with known weights $w_i$ at the nodes $x_i$:

$$
V_j=\frac{\sum_i w_i\,v_j(x_i)}{\sum_i w_i},\qquad \kappa_j=\frac{1}{V_j}.
$$

The error of a reading is

$$
V_j-V_{k,L}=\sum_i\left(\hat w_i-\hat\sigma_i\right)\bigl(v_j(x_i)-V_{k,L}\bigr).
$$

Here $\hat w_i$ is $w_i$ divided by the sum of all weights. The numbers $\hat\sigma_i$ are the equilibrium charge of the mesh: the weights with the sum 1 that a transfer on the mesh does not change. They are not known. The error is small when the weights are near $\hat\sigma$, or when $v_j$ is near a constant. The run used both.

- **The charge reading** has weights near the equilibrium charge. They come from a fit of the equilibrium charge on 56 320 nodes, with the power $-1/3$ of the distance from an edge and the power $-0.546$ of the distance from a vertex. This reading gives the result.
- **The area reading** has the area of each node as its weight. It is the area mean of Ramm’s method. Here it is a check.

**7. Watch three numbers at each step.**

- The largest difference between a node value of $v_j$ and the charge reading $V_j$. On mesh A it fell from $5.5\cdot10^{-28}$ at the start to $1.2\cdot10^{-51}$ at step 58.
- The change of $\kappa_j$ of the charge reading from step $j-1$ to step $j$. It fell by the factor 0.287 for each step.
- The difference between $\kappa_j$ of the area reading and $\kappa_j$ of the charge reading. It must go to 0. At step 58 the area reading had 83 correct places.

**8. Stop.** Let $\kappa_A(j)$ and $\kappa_B(j)$ be the number $\kappa_j$ of the charge reading on mesh A and on mesh B. At step $j$, round the four numbers $\kappa_A(j-1)$, $\kappa_A(j)$, $\kappa_B(j-1)$ and $\kappa_B(j)$ to 100 decimal places, with exact rational arithmetic. Step $j$ qualifies when the four rounded numbers are equal. The result is the rounded number of the first qualifying step, on the condition that each later step qualifies with the same number. The first qualifying step was 52, and the steps 53 to 58 gave the same number.

**9. Estimate the error.** Let $\kappa_{k,L}=1/V_{k,L}$. It is not $\kappa$, because the polynomials of the mesh do not follow a field exactly near the edges. A model gives the difference:

$$
\small
\kappa_{k,L}-\kappa\approx-a\,3^{-k}\left(k+\tfrac12\right)^{-4.2875}-c_k\,\eta^{4/3},\qquad \eta=\tfrac12\,4^{1-L}.
$$

Here $\eta$ is the length of the last interval. The numbers $a$ and $c_k$ come from smaller meshes: $a=0.0406$ for even $k$ and $0.0303$ for odd $k$, $c_{192}=1.34\cdot10^{-7}$ and $c_{189}=1.40\cdot10^{-7}$. The model is not proved. It gives $-3.2\cdot10^{-103}$ for mesh A and $-4.5\cdot10^{-102}$ for mesh B, thus the difference $4.198\cdot10^{-102}$. The run gave $\kappa_A(58)-\kappa_B(58)=4.204\cdot10^{-102}$.

The result is $\kappa_A(58)$, rounded to 100 places. Its estimated error is the sum of four parts.

- Rounding of $\kappa_A(58)$ to 100 places: $2.21\cdot10^{-101}$.
- Mesh, as the full difference $\kappa_A(58)-\kappa_B(58)$: $4.2\cdot10^{-102}$.
- Steps not made, as the sum of all later changes of $\kappa_A$, if each is 0.287 times the change before it: $5.8\cdot10^{-105}$.
- Errors that are equal on both meshes, as the largest difference found in a test: $2.1\cdot10^{-115}$.

The sum is $2.6\cdot10^{-101}$. I state $3\cdot10^{-101}$. It is an estimate and not a proved bound.

**10. Get the capacitance.** $\kappa=1/V$. In SI units, the capacitance of a cube is $4\pi\varepsilon_0\,\kappa$ times the length of its side.

## The plan

A result with 100 places must control five errors and one cost.

1. **The mesh.** The charge density is infinite at the edges, so a uniform mesh gives few places. The meshes here get smaller toward the edges by a factor 4 for each interval, down to $10^{-72}$, and have 189 or 192 nodes for each interval.
2. **The kernel.** The transfer integrates a kernel with $|x-y|^{-3}$. The program replaces it by a sum of 14 412 Gaussians with a relative error of $1.1\cdot10^{-113}$.
3. **The arithmetic.** Each field value has 420 fraction bits. All matrix products are exact sums of products of 20-bit numbers.
4. **The iteration.** The transfers must continue until one more step changes the reading by less than $10^{-103}$. With a Chebyshev recurrence and a start from an earlier field, 58 steps are sufficient.
5. **The reading.** A weighted mean of the field gives the voltage. With weights near the true charge, the reading is good long before the field is constant.
6. **The cost.** One mesh has 531 million nodes. A hierarchy of blocks makes one step take 3 to 4.5 minutes on all cores.

Then two meshes must agree. The decision uses the four last readings and exact rational arithmetic.

<figure>
<svg viewBox="0 0 720 372" width="720" role="img" aria-label="Flow of the calculation. The tables of the kernel sum, a parent field, the closed form of the start potential and a fit of the charge are the inputs. The parent field is lifted and transferred once. The start field goes through 58 Chebyshev steps. Each step gives one reading of the voltage. The readings of two meshes go into the four-value rule." style="max-width:100%;height:auto;font-family:inherit">
<rect x="12" y="14" width="158" height="46" rx="5" fill="none" stroke="var(--muted)" stroke-width="1.2"/>
<text x="91" y="33.8" font-size="13" fill="var(--ink)" text-anchor="middle">tables of the kernel sum</text>
<text x="91" y="50.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">27 190 tables for k = 192</text>
<rect x="186" y="14" width="164" height="46" rx="5" fill="none" stroke="var(--muted)" stroke-width="1.2"/>
<text x="268" y="33.8" font-size="13" fill="var(--ink)" text-anchor="middle">parent field H<tspan dy="3.4" font-size="9.9">0</tspan></text>
<text x="268" y="50.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">128 nodes, 92 intervals</text>
<rect x="366" y="14" width="164" height="46" rx="5" fill="none" stroke="var(--muted)" stroke-width="1.2"/>
<text x="448" y="33.8" font-size="13" fill="var(--ink)" text-anchor="middle">start potential g</text>
<text x="448" y="50.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">closed form</text>
<rect x="546" y="14" width="162" height="46" rx="5" fill="none" stroke="var(--muted)" stroke-width="1.2"/>
<text x="627" y="33.8" font-size="13" fill="var(--ink)" text-anchor="middle">fit of the charge p</text>
<text x="627" y="50.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">56 320 nodes</text>
<rect x="186" y="98" width="164" height="46" rx="5" fill="none" stroke="var(--muted)" stroke-width="1.2"/>
<text x="268" y="117.8" font-size="13" fill="var(--ink)" text-anchor="middle">lift H<tspan dy="3.4" font-size="9.9">0</tspan><tspan dy="-3.4"> to the mesh,</tspan></text>
<text x="268" y="134.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">one transfer: P H<tspan dy="3.2" font-size="9.3">0</tspan></text>
<rect x="366" y="98" width="164" height="46" rx="5" fill="none" stroke="var(--muted)" stroke-width="1.2"/>
<text x="448" y="117.8" font-size="13" fill="var(--ink)" text-anchor="middle">e<tspan dy="3.4" font-size="9.9">0</tspan><tspan dy="-3.4"> = g + P H</tspan><tspan dy="3.4" font-size="9.9">0</tspan><tspan dy="-3.4"> − H</tspan><tspan dy="3.4" font-size="9.9">0</tspan><tspan dy="-3.4"> − V</tspan><tspan dy="3.4" font-size="9.9">ref</tspan></text>
<text x="448" y="134.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">largest value 5.5e-28</text>
<rect x="12" y="190" width="518" height="54" rx="5" fill="var(--accent)" fill-opacity="0.12" stroke="var(--accent)" stroke-width="1.2"/>
<text x="271" y="213.8" font-size="13" fill="var(--ink)" text-anchor="middle">58 Chebyshev steps: e<tspan dy="3.4" font-size="9.9">j+1</tspan><tspan dy="-3.4"> from P e</tspan><tspan dy="3.4" font-size="9.9">j</tspan><tspan dy="-3.4">, e</tspan><tspan dy="3.4" font-size="9.9">j</tspan><tspan dy="-3.4"> and e</tspan><tspan dy="3.4" font-size="9.9">j−1</tspan></text>
<text x="271" y="230.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">one transfer for each step; three field files on disk change their roles</text>
<rect x="546" y="190" width="162" height="54" rx="5" fill="none" stroke="var(--muted)" stroke-width="1.2"/>
<text x="627" y="213.8" font-size="13" fill="var(--ink)" text-anchor="middle">reading V<tspan dy="3.4" font-size="9.9">j</tspan></text>
<text x="627" y="230.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">V<tspan dy="3.2" font-size="9.3">ref</tspan><tspan dy="-3.2"> + Σ p e</tspan><tspan dy="3.2" font-size="9.3">j</tspan><tspan dy="-3.2"> / Σ p, exact</tspan></text>
<rect x="150" y="296" width="420" height="54" rx="5" fill="var(--code-function)" fill-opacity="0.12" stroke="var(--code-function)" stroke-width="1.2"/>
<text x="360" y="319.8" font-size="13" fill="var(--ink)" text-anchor="middle">four-value rule on mesh A (192, 120) and mesh B (189, 119)</text>
<text x="360" y="336.7" font-size="12.2" fill="var(--muted)" text-anchor="middle">four readings that round alike to 100 places, and stay so</text>
<line x1="268" y1="60" x2="268" y2="93.8" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="268,98 265.1,91.6 270.9,91.6" fill="var(--muted)"/>
<line x1="448" y1="60" x2="448" y2="93.8" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="448,98 445.1,91.6 450.9,91.6" fill="var(--muted)"/>
<line x1="350" y1="121" x2="361.8" y2="121" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="366,121 359.6,123.9 359.6,118.1" fill="var(--muted)"/>
<line x1="91" y1="60" x2="91" y2="185.8" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="91,190 88.1,183.6 93.9,183.6" fill="var(--muted)"/>
<path d="M91 121 H177" fill="none" stroke="var(--muted)" stroke-width="1.3" stroke-linejoin="round" stroke-linecap="round"/>
<line x1="174" y1="121" x2="181.8" y2="121" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="186,121 179.6,123.9 179.6,118.1" fill="var(--muted)"/>
<line x1="448" y1="144" x2="448" y2="185.8" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="448,190 445.1,183.6 450.9,183.6" fill="var(--muted)"/>
<line x1="530" y1="217" x2="541.8" y2="217" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="546,217 539.6,219.9 539.6,214.1" fill="var(--muted)"/>
<line x1="627" y1="60" x2="627" y2="185.8" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="627,190 624.1,183.6 629.9,183.6" fill="var(--muted)"/>
<path d="M627 244 V323 H579" fill="none" stroke="var(--muted)" stroke-width="1.3" stroke-linejoin="round" stroke-linecap="round"/>
<line x1="582" y1="323" x2="574.2" y2="323" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="570,323 576.4,320.1 576.4,325.9" fill="var(--muted)"/>
<text x="271" y="264.8" font-size="13" fill="var(--muted)" text-anchor="middle" font-style="italic">the same flow runs for each of the two meshes</text>
</svg>
<figcaption>The flow of the calculation for one mesh. Grey boxes: inputs and one-time work. Red box: the 58 Chebyshev steps, each with one transfer. Blue box: the decision on the readings of mesh A (192 nodes for each interval, 120 intervals) and mesh B (189 nodes, 119 intervals). The largest value of the start field is 5.5·10<sup>−28</sup> on both meshes.</figcaption>
</figure>

## Ramm’s iteration

Put the charge 1 on the cube. At equilibrium the surface has one potential $V$, and $\kappa=1/V$. Ramm’s iteration finds $V$ without the solution of a linear system. [Ramm (1970), equation (8)](https://www.math.ksu.edu/~ramm/papers/57j.pdf#page=3) and [Ramm (2005), §3.1](https://www.math.ksu.edu/~ramm/papers/476.pdf#page=43)

Write $\Gamma$ for the surface of the unit cube and $n_y$ for the outward unit normal at $y$. For $x$ and $y$ on different faces, the kernel is

$$
K(x,y)=\frac{n_y\cdot(y-x)}{2\pi\,|x-y|^3}.
$$

For two points of one face the kernel is zero.

**The transfer.** One transfer replaces a function $f$ on $\Gamma$ by a new function,

$$
(Pf)(x)=\int_\Gamma K(x,y)\,f(y)\,dS_y .
$$

The kernel has a geometric meaning. Seen from $x$, the piece of surface $dS_y$ covers the fraction $K(x,y)\,dS_y$ of the inward half-sphere. Each inward ray from $x$ meets one of the other five faces. Thus $(Pf)(x)$ is a mean of $f$ over the other five faces, and a constant stays a constant: $P1=1$.

**The invariant.** Let $\sigma$ be the equilibrium charge of total 1. The electric field in the metal is zero. Just inside the face at $y$, the charge at $y$ gives the inward normal field $2\pi\sigma(y)$, and the charge of the other five faces gives an equal outward field. This balance is the integral equation of Robin, $\sigma(y)=\int_\Gamma K(x,y)\,\sigma(x)\,dS_x$. [Robin (1886), equation (1)](https://www.numdam.org/item/ASENS_1886_3_3__S3_0/)

The equation says that a transfer does not change a mean over the equilibrium charge:

$$
\int_\Gamma (Pf)\,d\sigma=\int_\Gamma f\,d\sigma .
$$

**The start.** Let $g$ be the potential of the charge 1 when it is spread evenly on $\Gamma$. The potential of $\sigma$ is $V$ at each point of $\Gamma$. Change the order of the two integrals:

$$
\small
\begin{aligned}
g(x)&=\frac16\int_\Gamma\frac{dS_y}{|x-y|},\\[4pt]
\int_\Gamma g\,d\sigma&=\frac16\int_\Gamma\!\left(\int_\Gamma\frac{d\sigma(x)}{|x-y|}\right)dS_y=V .
\end{aligned}
$$

Thus each field $v_j=P^jg$ has the mean $V$ over $\sigma$. A transfer makes a field more even. If $v_j$ goes to a constant, that constant is $V$. No step uses the unknown $\sigma$. [Appendix A](#a-the-start-potential) gives $g$ in closed form.

Ramm reads the area mean of $v_j$ and takes $\kappa_j$ as its reciprocal. On a small mesh, with 52 nodes for each interval and 36 intervals, the first values are $0.648\,818$, $0.659\,592$, $0.661\,692$, $0.660\,735$ and $0.660\,669$. The first number is the reciprocal of the mean of $g$. Ramm shows that it is a lower bound. The later numbers use the Chebyshev steps of a later section. [Ramm (2005), equation (3.15)](https://www.math.ksu.edu/~ramm/papers/476.pdf#page=43)

**What is proved.** The idea is old. The method of the arithmetic mean of Neumann solves the Dirichlet problem by repeated means of this kind, and his proof needs a convex surface that is not made of two cones. Robin’s note of 1887 iterates his equation for the charge; I know its content only from a review. For a smooth surface the operator is compact, and Ramm proves that the error of $\kappa_j$ falls as $q^j$ with a number $q<1$. The proofs that I read use the compact operator. On the cube the operator is not compact, so I treat the cube as a separate question. [Neumann (1877), chapter 5](https://archive.org/details/untersuchungen00neumiala), [Ramm (1969)](https://www.mathnet.ru/eng/dan34603) and [Ramm (1970), Theorem 2](https://www.math.ksu.edu/~ramm/papers/57j.pdf#page=3)

Three results cover the cube.

- **A bound for the exact iteration.** The first post shows that the rays from any two points share a part of their landing distribution, of mass $\delta\approx0.2235$ after the symmetries of the cube are used. Each exact transfer then reduces the range of a symmetric field by the factor $1-\delta$. This property has the name Doeblin’s condition. The bound is far from sharp. [The first post, “Error of the exact iteration”](../cube/#error-of-the-exact-iteration), [Doeblin (1940)](https://doi.org/10.24033/asens.883) and [Meyn and Tweedie (1993), Theorem 16.2.4](https://probability.ca/MT/BOOK.pdf)
- **Solvability on polyhedra.** Rathsfeld proved that the equations of the second kind with this operator have a unique continuous solution on a polyhedron, and that a panel method converges. I know this result from its review. [Rathsfeld (1992)](https://doi.org/10.1080/00036819208840093) and [Elschner (1992)](https://doi.org/10.1080/00036819208840092)
- **The spectrum.** De León-Contreras and Perfekt proved that the essential spectrum on a polyhedron is the union of the spectra of its vertex cones, in the energy norm. For the vertex of a cube they quote the numerical value 0.34726 for the upper end. Their kernel has $4\pi$ where $P$ has $2\pi$, so this is 0.6945 for $P$. [De León-Contreras and Perfekt (2023), Theorems 5.29 and 5.33](https://arxiv.org/abs/2103.13071)

The Chebyshev steps of this post use the interval $[0,\,0.70]$ for the spectrum below 1. This interval is a fit from earlier runs. It agrees with the value 0.6945. It is not a proved bound for the operator of the mesh.

**Why this method.** The first post solved a linear system for the charge. Its conjugate gradient solver gained a factor 0.90 for each step and gave 26 places. A transfer needs no solver, the steps below gain a factor 0.29 for each transfer, and the quantity of interest is a mean of the field. The field goes to a constant, so its mean needs no cancellation of large numbers.

## Edges and vertices

The charge density of a conductor is not bounded at an edge. Near an edge of the cube it grows as $d^{-1/3}$, where $d$ is the distance to the edge. The rule for an edge with the outside angle $\beta$ is $d^{\pi/\beta-1}$, and the cube has $\beta=3\pi/2$. Jackson (1999), §2.11, and [Meixner (1972)](https://doi.org/10.1109/TAP.1972.1140243)

A vertex has its own exponent. Near a vertex the potential outside the cube rises as $r^{\alpha}$ with the distance $r$ to the vertex. Fichera proved $0.4335<\alpha<0.4645$. Bažant computed 0.4533 with finite differences. A recent value is $\alpha=0.454\,173\,734\,301\,36$. [Fichera (1975), §3](https://www.mathnet.ru/eng/rm4119), [Bažant (1974), p. 240](http://www.civil.northwestern.edu/people/bazant/PDFs/Papers/064.pdf) and [Hua, Lai, Xie and Zhang (2026), §5.1](https://arxiv.org/abs/2610.35664)

These two exponents set the form of the fields. Argument: near an edge a field $v_j$ behaves as $a+b\,d^{2/3}$, and near a vertex it has a term $s^{\alpha}$ along the edge, where $s$ is the distance to the vertex. The powers $2/3$ and $\alpha$ are the powers of the potential outside the cube. A polynomial cannot follow $d^{2/3}$ near $d=0$, but it follows $d^{2/3}$ well on an interval that is far from 0 for its length. This is the reason for the mesh of the next section.

<figure>
<svg viewBox="0 0 720 330" width="720" role="img" aria-label="Left: a cube with a point x on one face and a point y on another face; one quarter of a face is marked. Middle: one quarter of a face at true scale with intervals that get smaller toward the edges. Right: the same mesh with all intervals at equal size, from depth 0 at the face centre to depth 119 at the edge." style="max-width:100%;height:auto;font-family:inherit">
<rect x="30" y="122" width="75" height="75" fill="var(--accent)" fill-opacity="0.14"/>
<path d="M30 122 h150 v150 h-150 Z M30 122 l56 -46 h150 l-56 46 M180 272 l56 -46 v-150" fill="none" stroke="var(--ink)" stroke-width="1.5" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M105 122 v150 M30 197 h150" fill="none" stroke="var(--muted)" stroke-width="1" stroke-dasharray="4 3" stroke-linejoin="round" stroke-linecap="round"/>
<line x1="74" y1="162" x2="209.1" y2="194.1" stroke="var(--code-function)" stroke-width="1.6"/>
<path d="M203 190.1 L215.3 180 L215.3 198 L203 208.1 Z" fill="var(--code-function)" fill-opacity="0.25" stroke="var(--code-function)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<line x1="209.1" y1="194.1" x2="239" y2="201.1" stroke="var(--muted)" stroke-width="1.3"/>
<polygon points="243.1,202.1 236.2,203.4 237.6,197.8" fill="var(--muted)"/>
<circle cx="74" cy="162" r="3.6" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="209.1" cy="194.1" r="3.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<text x="68" y="154" font-size="15" fill="var(--ink)" text-anchor="end" font-style="italic">x</text>
<text x="205.1" y="180.1" font-size="15" fill="var(--ink)" text-anchor="end" font-style="italic">y</text>
<text x="246.1" y="199.1" font-size="14.3" fill="var(--ink)" text-anchor="start" font-style="italic">n<tspan dy="3.7" font-size="10.9">y</tspan></text>
<text x="115.6" y="164" font-size="13" fill="var(--muted)" text-anchor="start" font-style="italic">r = |x − y|</text>
<text x="133" y="318" font-size="15" fill="var(--ink)" text-anchor="middle">the cube, side 1</text>
<path d="M268 262 V62 H468" fill="none" stroke="var(--ink)" stroke-width="1.5" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M268 262 H468 V62" fill="none" stroke="var(--muted)" stroke-width="1" stroke-dasharray="4 3" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M318 62 V262 M268 112 H468" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M280.5 62 V262 M268 74.5 H468" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M271.1 62 V262 M268 65.1 H468" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<text x="268" y="52.9" font-size="13" fill="var(--ink)" text-anchor="start">vertex of the cube</text>
<text x="261.5" y="116.4" font-size="13" fill="var(--muted)" text-anchor="end">1/8</text>
<text x="261.5" y="266.4" font-size="13" fill="var(--muted)" text-anchor="end">1/2</text>
<text x="468" y="278.9" font-size="13" fill="var(--ink)" text-anchor="end">face centre</text>
<text x="393" y="190" font-size="13" fill="var(--muted)" text-anchor="middle">interval 0:</text>
<text x="393" y="206.9" font-size="13" fill="var(--muted)" text-anchor="middle">from 1/8 to 1/2</text>
<text x="368" y="318" font-size="15" fill="var(--ink)" text-anchor="middle">one quarter of a face, true scale</text>
<rect x="484" y="62" width="33.3" height="200" fill="var(--accent)" fill-opacity="0.14"/>
<rect x="517.3" y="62" width="166.7" height="33.3" fill="var(--accent)" fill-opacity="0.14"/>
<path d="M517.3 62 V262 M484 95.3 H684" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M550.7 62 V262 M484 128.7 H684" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M584 62 V262 M484 162 H684" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M617.3 62 V262 M484 195.3 H684" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M650.7 62 V262 M484 228.7 H684" fill="none" stroke="var(--rule)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M484 262 V62 H684" fill="none" stroke="var(--ink)" stroke-width="1.5" stroke-linejoin="round" stroke-linecap="round"/>
<path d="M484 262 H684 V62" fill="none" stroke="var(--muted)" stroke-width="1" stroke-dasharray="4 3" stroke-linejoin="round" stroke-linecap="round"/>
<circle cx="619.6" cy="164.3" r="1.7" fill="var(--accent)"/>
<circle cx="619.6" cy="173" r="1.7" fill="var(--accent)"/>
<circle cx="619.6" cy="184.3" r="1.7" fill="var(--accent)"/>
<circle cx="619.6" cy="193" r="1.7" fill="var(--accent)"/>
<circle cx="628.3" cy="164.3" r="1.7" fill="var(--accent)"/>
<circle cx="628.3" cy="173" r="1.7" fill="var(--accent)"/>
<circle cx="628.3" cy="184.3" r="1.7" fill="var(--accent)"/>
<circle cx="628.3" cy="193" r="1.7" fill="var(--accent)"/>
<circle cx="639.7" cy="164.3" r="1.7" fill="var(--accent)"/>
<circle cx="639.7" cy="173" r="1.7" fill="var(--accent)"/>
<circle cx="639.7" cy="184.3" r="1.7" fill="var(--accent)"/>
<circle cx="639.7" cy="193" r="1.7" fill="var(--accent)"/>
<circle cx="648.4" cy="164.3" r="1.7" fill="var(--accent)"/>
<circle cx="648.4" cy="173" r="1.7" fill="var(--accent)"/>
<circle cx="648.4" cy="184.3" r="1.7" fill="var(--accent)"/>
<circle cx="648.4" cy="193" r="1.7" fill="var(--accent)"/>
<text x="500.7" y="278.3" font-size="13" fill="var(--muted)" text-anchor="middle">119</text>
<text x="690.5" y="83.1" font-size="13" fill="var(--muted)" text-anchor="start">119</text>
<text x="534" y="278.3" font-size="13" fill="var(--muted)" text-anchor="middle">118</text>
<text x="690.5" y="116.4" font-size="13" fill="var(--muted)" text-anchor="start">118</text>
<text x="567.3" y="278.3" font-size="13" fill="var(--muted)" text-anchor="middle">…</text>
<text x="690.5" y="149.8" font-size="13" fill="var(--muted)" text-anchor="start">…</text>
<text x="600.7" y="278.3" font-size="13" fill="var(--muted)" text-anchor="middle">2</text>
<text x="690.5" y="183.1" font-size="13" fill="var(--muted)" text-anchor="start">2</text>
<text x="634" y="278.3" font-size="13" fill="var(--muted)" text-anchor="middle">1</text>
<text x="690.5" y="216.4" font-size="13" fill="var(--muted)" text-anchor="start">1</text>
<text x="667.3" y="278.3" font-size="13" fill="var(--muted)" text-anchor="middle">0</text>
<text x="690.5" y="249.8" font-size="13" fill="var(--muted)" text-anchor="start">0</text>
<text x="484" y="52.9" font-size="13" fill="var(--ink)" text-anchor="start">depth of the interval:</text>
<text x="584" y="318" font-size="15" fill="var(--ink)" text-anchor="middle">all intervals at equal size</text>
</svg>
<figcaption>Left: the unit cube. One transfer takes the potential at x as a weighted mean of the potential at all points y of the other five faces. The program stores the shaded quarter of one face. Middle: the intervals on that quarter at true scale. Each interval is 4 times shorter than the one before it, so only three interval limits can be seen. Right: the same mesh with all intervals at equal size, for mesh A. The depth runs from 0 at the face centre to 119 at the edge. The dots are the Gauss nodes of one patch, drawn for 4 nodes for each interval in place of 192. The shaded strips are the last intervals, from 0 to 1.13·10<sup>−72</sup>.</figcaption>
</figure>

## The mesh and its error

**The mesh.** The program stores a field on one quarter of a face, $0<s,t<1/2$. The symmetries of the cube give the other quarters and the other faces. Each half-edge has $L$ intervals. The interval of depth $\ell$ is $[b_\ell/4,\;b_\ell]$ with $b_\ell=4^{-\ell}/2$, and the last interval is $[0,\;b_{L-1}]$. Depth 0 is at the face centre. Each interval has $k$ Gauss–Legendre nodes: the zeros of the Legendre polynomial of degree $k$, moved to the interval. Two intervals, one on each axis, form a patch with $k^2$ nodes. [Gauss (1816)](https://archive.org/details/bub_gb_guYGAAAAYAAJ) and [Hale and Townsend (2013)](https://doi.org/10.1137/120889873)

| Mesh | $k$ | $L$ | Nodes on a half-edge | Nodes on the quarter face | Last interval |
|:---|---:|---:|---:|---:|---:|
| A | 192 | 120 | 23 040 | 530 841 600 | $[0,\;1.13\cdot10^{-72}]$ |
| B | 189 | 119 | 22 491 | 505 845 081 | $[0,\;4.53\cdot10^{-72}]$ |

The node of mesh A that is nearest to an edge is at the distance $4.4\cdot10^{-77}$.

**The field on a patch.** On a patch the field is the polynomial of degree $k-1$ in each coordinate that has the stored values at the nodes,

$$
f(u,v)=\sum_{a=1}^{k}\sum_{b=1}^{k}\ell_a(u)\,\ell_b(v)\,f_{ab}.
$$

One basis function is the product $\ell_a(u)\,\ell_b(v)$ of two Lagrange polynomials. The polynomial $\ell_a$ is 1 at node $a$ of its interval and 0 at the other $k-1$ nodes. The unknowns are the values $f_{ab}$ at the nodes. A transfer integrates the kernel against this polynomial and gives the result at the nodes. This is a Nyström method with product integration. A Nyström method replaces an integral equation by equations for the values at the nodes of a quadrature rule. Product integration means that the difficult factor, here the kernel, is integrated in closed form against each basis function. [Nyström (1930)](https://doi.org/10.1007/BF02547521), [Atkinson (1997), chapter 4](https://doi.org/10.1017/CBO9780511626340), [Young (1954)](https://doi.org/10.1098/rspa.1954.0180) and [Berrut and Trefethen (2004)](https://people.maths.ox.ac.uk/trefethen/barycentric.pdf)

A mesh with intervals in a fixed ratio and polynomials of a high degree is the mesh of the $hp$ methods: $h$ is the size of an interval and $p$ the degree. For boundary elements on a polyhedron such meshes give exponential convergence. [Maischak and Stephan (1997)](https://doi.org/10.1002/(SICI)1099-1476(19970325)20:5%3C461::AID-MMA819%3E3.0.CO;2-X) and [Helsing and Ojala (2008)](https://lup.lub.lu.se/search/files/2843793/3878574.pdf)

**Why the ratio 4.** Take a function with a branch point at the edge, such as $d^{2/3}$, on the interval $[b/q,\;b]$. Its polynomial interpolant with $k$ nodes has an error near $\rho^{-k}$, where $\rho$ is the parameter of the largest ellipse with foci at the interval ends that does not contain the branch point. For this interval $\rho=(\sqrt q+1)/(\sqrt q-1)$. The ratio 4 gives $\rho=3$. A larger ratio needs fewer intervals and more nodes for each interval. The table gives the number of nodes that this model needs along a half-edge for each decade of distance and each decimal digit. [Trefethen (2013), chapter 8](https://doi.org/10.1137/1.9781611975949)

| Ratio $q$ | $\rho$ | Digits for each node | Intervals for each decade | Nodes for each decade and digit |
|---:|---:|---:|---:|---:|
| 2 | 5.83 | 0.766 | 3.32 | 4.34 |
| 4 | 3.00 | 0.477 | 1.66 | 3.48 |
| 8 | 2.09 | 0.321 | 1.11 | 3.45 |
| 16 | 1.67 | 0.222 | 0.83 | 3.74 |

This is a model: it has only the factor $\rho^{-k}$. In it the ratios 4 and 8 are equal within 1 %. All meshes of this project have the ratio 4. It has a second use: the scales of the kernel sum repeat from one depth to the next.

**The error of one mesh.** Let $\kappa_{k,L}$ be the value that the iteration gives on the mesh $(k,L)$ after many steps. The error model of this project has two terms,

$$
\small
\begin{aligned}
\kappa_{k,L}-\kappa&\approx-a\,S_k-\kappa^2B_{k,L},\\[4pt]
S_k&=3^{-k}\left(k+\tfrac12\right)^{-p},\quad p=\tfrac52+\tfrac43+\alpha,\\[4pt]
B_{k,L}&=108\,\pi^2 I_e\,E_k\,\eta^{4/3},\quad \eta=\frac{4^{1-L}}{2}.
\end{aligned}
$$

The first term is the error along an edge. The factor $3^{-k}$ is the value $\rho=3$ of the ratio 4. The coefficient $a$ is a fit, and it is not equal for even and odd $k$: $a=0.040\,565$ from the mesh with $k=132$ and $a=0.030\,280$ from the mesh with $k=131$.

The second term is the error across an edge. The last interval has the length $\eta$. There the polynomial cannot follow $d^{2/3}$. The field error of the size $\eta^{2/3}$ meets the charge of the last strip, which is of the size $\eta^{2/3}$ too, and the product is $\eta^{4/3}$. One more interval divides this term by $4^{4/3}=6.35$. The number $I_e=0.006\,145$ is the integral along an edge of the square of the edge coefficient of the charge. The number $E_k$ comes from a problem in one dimension, the transfer in a wedge, and falls as $(k+\tfrac12)^{-8/3}$: $E_{189}=4.90\cdot10^{-8}$ and $E_{192}=4.70\cdot10^{-8}$.

Both terms are a model. I did not prove it. Its coefficients are fits to the earlier meshes. It has two tests. With one coefficient for each parity, it gives the errors of the 12 meshes from $k=111$ to $k=132$ to 0.1 %. And with coefficients from those meshes only, it gives the difference between mesh A and mesh B, which the next paragraphs compare with the run.

<figure>
<svg viewBox="0 0 720 420" width="720" role="img" aria-label="The error of earlier meshes against the 100-place value falls from 4e-34 at 52 nodes to 3e-74 at 132 nodes, along the curve of the error model. The model gives 4.5e-102 for mesh B with 189 nodes and 3.2e-103 for mesh A with 192 nodes." style="max-width:100%;height:auto;font-family:inherit">
<line x1="65" y1="371.9" x2="699.2" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="329" x2="699.2" y2="329" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="286.1" x2="699.2" y2="286.1" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="243.2" x2="699.2" y2="243.2" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="200.3" x2="699.2" y2="200.3" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="157.3" x2="699.2" y2="157.3" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="114.4" x2="699.2" y2="114.4" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="71.5" x2="699.2" y2="71.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="28.6" x2="699.2" y2="28.6" stroke="var(--rule)" stroke-width="1"/>
<line x1="118.1" y1="28.6" x2="118.1" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="189" y1="28.6" x2="189" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="259.9" y1="28.6" x2="259.9" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="330.7" y1="28.6" x2="330.7" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="401.6" y1="28.6" x2="401.6" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="472.4" y1="28.6" x2="472.4" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="543.3" y1="28.6" x2="543.3" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="371.9" x2="699.2" y2="371.9" stroke="var(--ink)" stroke-width="1.6"/>
<text x="57.2" y="376.3" font-size="13" fill="var(--muted)" text-anchor="end">1e-110</text>
<text x="57.2" y="333.4" font-size="13" fill="var(--muted)" text-anchor="end">1e-100</text>
<text x="57.2" y="290.5" font-size="13" fill="var(--muted)" text-anchor="end">1e-90</text>
<text x="57.2" y="247.6" font-size="13" fill="var(--muted)" text-anchor="end">1e-80</text>
<text x="57.2" y="204.7" font-size="13" fill="var(--muted)" text-anchor="end">1e-70</text>
<text x="57.2" y="161.8" font-size="13" fill="var(--muted)" text-anchor="end">1e-60</text>
<text x="57.2" y="118.8" font-size="13" fill="var(--muted)" text-anchor="end">1e-50</text>
<text x="57.2" y="75.9" font-size="13" fill="var(--muted)" text-anchor="end">1e-40</text>
<text x="57.2" y="33" font-size="13" fill="var(--muted)" text-anchor="end">1e-30</text>
<text x="118.1" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">60</text>
<text x="189" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">80</text>
<text x="259.9" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">100</text>
<text x="330.7" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">120</text>
<text x="401.6" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">140</text>
<text x="472.4" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">160</text>
<text x="543.3" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">180</text>
<text x="382.1" y="412.9" font-size="15.6" fill="var(--ink)" text-anchor="middle">nodes for each interval (k)</text>
<text x="10.4" y="16.3" font-size="13.7" fill="var(--muted)" text-anchor="start">error of the capacitance of one mesh</text>
<line x1="65" y1="330.3" x2="699.2" y2="330.3" stroke="var(--ink)" stroke-width="1.3" stroke-dasharray="2 4"/>
<polyline points="75.6,35.1 82.7,39.5 89.8,44 96.9,48.3 104,52.7 111.1,57.1 118.1,61.5 125.2,65.8 132.3,70.2 139.4,74.5 146.5,78.8 153.6,83.2 160.7,87.5 167.7,91.8 174.8,96.1 181.9,100.4 189,104.7 196.1,109 203.2,113.3 210.3,117.6 217.3,121.8 224.4,126.1 231.5,130.4 238.6,134.6 245.7,138.9 252.8,143.2 259.9,147.4 267,151.7 274,155.9 281.1,160.2 288.2,164.4 295.3,168.6 302.4,172.9 309.5,177.1 316.6,181.4 323.6,185.6 330.7,189.8 337.8,194 344.9,198.3 352,202.5 359.1,206.7 366.2,210.9 373.2,215.1 380.3,219.4 387.4,223.6 394.5,227.8 401.6,232 408.7,236.2 415.8,240.4 422.8,244.6 429.9,248.8 437,253 444.1,257.2 451.2,261.4 458.3,265.6 465.4,269.8 472.4,274 479.5,278.2 486.6,282.4 493.7,286.6 500.8,290.8 507.9,295 515,299.2 522,303.3 529.1,307.5 536.2,311.7 543.3,315.9 550.4,320.1 557.5,324.3 564.6,328.4 571.7,332.6 578.7,336.8 585.8,341" fill="none" stroke="var(--muted)" stroke-width="1.4" stroke-dasharray="6 4" stroke-linejoin="round" stroke-linecap="round"/>
<rect x="156.7" y="82.5" width="7.9" height="7.9" fill="var(--paper)" stroke="var(--ink)" stroke-width="1.8"><title>first post, mesh (72, 48): 3.2e-44</title></rect>
<rect x="241.7" y="134.9" width="7.9" height="7.9" fill="var(--paper)" stroke="var(--ink)" stroke-width="1.8"><title>first post, mesh (96, 64): 2.1e-56</title></rect>
<rect x="273.6" y="153.5" width="7.9" height="7.9" fill="var(--paper)" stroke="var(--ink)" stroke-width="1.8"><title>first post, mesh (105, 68): 9.5e-61</title></rect>
<rect x="284.3" y="159.8" width="7.9" height="7.9" fill="var(--paper)" stroke="var(--ink)" stroke-width="1.8"><title>first post, mesh (108, 70): 3.3e-62</title></rect>
<rect x="305.5" y="172.8" width="7.9" height="7.9" fill="var(--paper)" stroke="var(--ink)" stroke-width="1.8"><title>first post, mesh (114, 74): 3.0e-65</title></rect>
<circle cx="89.8" cy="43.2" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (52, 36): 4.0e-34</title></circle>
<circle cx="100.4" cy="50.7" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (55, 38): 7.2e-36</title></circle>
<circle cx="288.2" cy="163.7" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (108, 70): 3.3e-62</title></circle>
<circle cx="298.8" cy="171.3" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (111, 76): 5.5e-64</title></circle>
<circle cx="305.9" cy="175.6" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (113, 79): 5.7e-65</title></circle>
<circle cx="316.6" cy="181.4" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (116, 81): 2.5e-66</title></circle>
<circle cx="327.2" cy="188.2" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (119, 83): 6.3e-68</title></circle>
<circle cx="337.8" cy="194" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (122, 86): 2.8e-69</title></circle>
<circle cx="344.9" cy="198.3" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (124, 88): 2.9e-70</title></circle>
<circle cx="352" cy="202.5" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (126, 90): 3.0e-71</title></circle>
<circle cx="359.1" cy="206.7" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (128, 92): 3.1e-72</title></circle>
<circle cx="362.6" cy="209.4" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (129, 93): 7.5e-73</title></circle>
<circle cx="366.2" cy="210.9" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (130, 93): 3.2e-73</title></circle>
<circle cx="369.7" cy="213.6" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (131, 95): 7.8e-74</title></circle>
<circle cx="373.2" cy="215.1" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>mesh (132, 94): 3.4e-74</title></circle>
<polygon points="575.2,328.8 581.2,334.8 575.2,340.7 569.2,334.8" fill="var(--paper)" stroke="var(--accent)" stroke-width="1.8"><title>mesh B (189, 119), error model: 4.5e-102</title></polygon>
<polygon points="585.8,333.7 591.8,339.7 585.8,345.7 579.8,339.7" fill="var(--paper)" stroke="var(--accent)" stroke-width="1.8"><title>mesh A (192, 120), error model: 3.2e-103</title></polygon>
<text x="597.5" y="321.8" font-size="13" fill="var(--ink)" text-anchor="start">B: 4.5e-102</text>
<text x="597.5" y="354.6" font-size="13" fill="var(--ink)" text-anchor="start">A: 3.2e-103</text>
<text x="72.1" y="323.8" font-size="13" fill="var(--ink)" text-anchor="start">half a unit of place 100</text>
<text x="383.6" y="212.5" font-size="13" fill="var(--ink)" text-anchor="start">(132, 94): 3.4e-74</text>
<text x="100.2" y="40.6" font-size="13" fill="var(--ink)" text-anchor="start">(52, 36): 4.0e-34</text>
<circle cx="475.6" cy="42.9" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<text x="495.1" y="47.3" font-size="13" fill="var(--ink)" text-anchor="start">earlier meshes, measured</text>
<rect x="471.8" y="58.6" width="7.6" height="7.6" fill="var(--paper)" stroke="var(--ink)" stroke-width="1.8"></rect>
<text x="495.1" y="66.8" font-size="13" fill="var(--ink)" text-anchor="start">meshes of the first post, measured</text>
<polygon points="475.6,76.4 481.1,81.9 475.6,87.4 470.1,81.9" fill="var(--paper)" stroke="var(--accent)" stroke-width="1.8"></polygon>
<text x="495.1" y="86.3" font-size="13" fill="var(--ink)" text-anchor="start">the two new meshes, error model</text>
<line x1="462.6" y1="101.4" x2="488.6" y2="101.4" stroke="var(--muted)" stroke-width="1.4" stroke-dasharray="6 4" stroke-linecap="round"/>
<text x="495.1" y="105.8" font-size="13" fill="var(--ink)" text-anchor="start">first term of the model</text>
</svg>
<figcaption>The error of one mesh against the number of nodes for each interval. Dots: the 15 earlier meshes, from (52, 36) to (132, 94); error is the difference of the last reading from the 100-place value. Open squares: the five meshes of the first post. Dashed line: the first term of the model with the coefficient of even k. Open diamonds: the model for mesh B (189, 119) and mesh A (192, 120). These two are not measured: no better value exists. Dotted line: half a unit of place 100.</figcaption>
</figure>

**The choice of the two meshes.** The model gives $4.5\cdot10^{-102}$ for the error of mesh B and $3.2\cdot10^{-103}$ for mesh A. Both are below half a unit of place 100, which is $5\cdot10^{-101}$. The two meshes differ in all that the model has: the number of nodes, its parity, and the depth. Then no term of the model is equal in both meshes. With 117 intervals the second term alone is $4.2\cdot10^{-101}$ for $k=189$, too near to the limit.

| Term of the model | Mesh A | Mesh B |
|:---|---:|---:|
| along an edge, $-aS_k$ | $-1.61\cdot10^{-103}$ | $-3.47\cdot10^{-102}$ |
| across an edge, $-\kappa^2B_{k,L}$ | $-1.59\cdot10^{-103}$ | $-1.05\cdot10^{-102}$ |
| sum | $-3.20\cdot10^{-103}$ | $-4.52\cdot10^{-102}$ |

The model gives $4.198\cdot10^{-102}$ for the difference between the two meshes. The run gave $4.204\cdot10^{-102}$. The model is 0.13 % below the measurement.

Two cheaper designs are possible: basis functions with the powers $s^{\alpha}$ and $d^{2/3}$, and fewer nodes on the deep intervals. I did not use them. Their gain at this size was not measured, and the error model was tested only for the plain mesh.

## The kernel as a sum of Gaussians

The transfer needs the integral of $K(x,y)\,f(y)$ over five faces. For two faces with a common edge, the factor $|x-y|^{-3}$ grows without bound near that edge. A quadrature rule in $y$ for each $x$ is not possible: mesh A has $2.8\cdot10^{17}$ pairs of nodes.

The program writes the factor as an integral of Gaussians and applies the trapezoidal rule with the step $h$. Write $r=|x-y|$.

$$
\small
\begin{aligned}
r^{-3}&=\frac{4}{\sqrt\pi}\int_{-\infty}^{\infty}e^{3v-r^2e^{2v}}\,dv\\[4pt]
&\approx\frac{4h}{\sqrt\pi}\sum_{j}t_j^{3}\,e^{-r^2t_j^2},\quad t_j=e^{jh}.
\end{aligned}
$$

Each term is a Gaussian of $r$ with the width $1/t_j$. I call $t_j$ a scale. The integral is a form of the integral for the gamma function. [DLMF 5.9.1](https://dlmf.nist.gov/5.9.E1)

**Why the trapezoidal rule.** For an analytic function that falls fast at both ends, the trapezoidal rule converges exponentially in $1/h$. For a power $r^{-\beta}$ the result is a sum of Gaussians with one bound on the relative error for all $r>0$. [Trefethen and Weideman (2014)](https://doi.org/10.1137/130932132), [Goodwin (1949)](https://doi.org/10.1017/S0305004100024786) and [Beylkin and Monzón (2010), §2.1](https://amath.colorado.edu/faculty/beylkin/papers/BEY-MON-2010.pdf)

**The error.** The relative error of the sum is a periodic function of $\ln r$ with the period $h$. Argument: by the Poisson summation formula its largest value is near $2\,|\Gamma(\tfrac32+i\pi/h)|/\Gamma(\tfrac32)$. I computed the error with 1200-bit arithmetic for 18 values of the step. The runs use $h=\ln4/75$: 75 scales for each factor 4 in $t$. Their largest relative error is $1.085\cdot10^{-113}$, and the formula gives $1.086\cdot10^{-113}$.

<figure>
<svg viewBox="0 0 720 330" width="720" role="img" aria-label="Left: the function that is integrated to give the kernel, a bell shape in the logarithm of the scale, with the points of the trapezoidal rule. Right: the largest relative error of the sum of Gaussians falls from 1e-6 at 5 scales for each factor 4 to 1e-113 at 75 scales and 1e-136 at 90 scales." style="max-width:100%;height:auto;font-family:inherit">
<line x1="33.8" y1="281.9" x2="352.2" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="33.8" y1="155.3" x2="352.2" y2="155.3" stroke="var(--rule)" stroke-width="1"/>
<line x1="33.8" y1="28.6" x2="352.2" y2="28.6" stroke="var(--rule)" stroke-width="1"/>
<line x1="59.3" y1="28.6" x2="59.3" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="123" y1="28.6" x2="123" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="186.6" y1="28.6" x2="186.6" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="250.3" y1="28.6" x2="250.3" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="314" y1="28.6" x2="314" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="33.8" y1="281.9" x2="352.2" y2="281.9" stroke="var(--ink)" stroke-width="1.6"/>
<text x="26" y="286.3" font-size="13" fill="var(--muted)" text-anchor="end">0</text>
<text x="26" y="159.7" font-size="13" fill="var(--muted)" text-anchor="end">0.5</text>
<text x="26" y="33" font-size="13" fill="var(--muted)" text-anchor="end">1</text>
<text x="59.3" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">-3</text>
<text x="123" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">-2</text>
<text x="186.6" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">-1</text>
<text x="250.3" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">0</text>
<text x="314" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">1</text>
<text x="193" y="322.9" font-size="15.6" fill="var(--ink)" text-anchor="middle">v = ln t</text>
<text x="5.2" y="16.3" font-size="13.7" fill="var(--muted)" text-anchor="start">(4/√π) t<tspan dy="-5.5" font-size="10.4">3</tspan><tspan dy="5.5"> exp(−t</tspan><tspan dy="-5.5" font-size="10.4">2</tspan><tspan dy="5.5">)</tspan></text>
<line x1="51.7" y1="281.9" x2="51.7" y2="281.9" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="73.8" y1="281.9" x2="73.8" y2="281.8" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="95.8" y1="281.9" x2="95.8" y2="281.5" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="117.9" y1="281.9" x2="117.9" y2="280.8" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="140" y1="281.9" x2="140" y2="278.8" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="162" y1="281.9" x2="162" y2="273.5" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="184.1" y1="281.9" x2="184.1" y2="259.6" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="206.2" y1="281.9" x2="206.2" y2="226.3" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="228.2" y1="281.9" x2="228.2" y2="159.3" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="250.3" y1="281.9" x2="250.3" y2="71.6" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="272.4" y1="281.9" x2="272.4" y2="63.1" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="294.5" y1="281.9" x2="294.5" y2="198.1" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="316.5" y1="281.9" x2="316.5" y2="277.6" stroke="var(--code-function)" stroke-width="1.3"/>
<line x1="338.6" y1="281.9" x2="338.6" y2="281.9" stroke="var(--code-function)" stroke-width="1.3"/>
<polyline points="33.8,281.9 35.1,281.9 36.3,281.9 37.6,281.9 38.9,281.9 40.2,281.9 41.4,281.9 42.7,281.9 44,281.9 45.3,281.9 46.5,281.9 47.8,281.9 49.1,281.9 50.4,281.9 51.6,281.9 52.9,281.8 54.2,281.8 55.5,281.8 56.7,281.8 58,281.8 59.3,281.8 60.5,281.8 61.8,281.8 63.1,281.8 64.4,281.8 65.6,281.8 66.9,281.8 68.2,281.8 69.5,281.8 70.7,281.8 72,281.8 73.3,281.8 74.6,281.8 75.8,281.7 77.1,281.7 78.4,281.7 79.6,281.7 80.9,281.7 82.2,281.7 83.5,281.7 84.7,281.7 86,281.7 87.3,281.6 88.6,281.6 89.8,281.6 91.1,281.6 92.4,281.6 93.7,281.5 94.9,281.5 96.2,281.5 97.5,281.5 98.8,281.5 100,281.4 101.3,281.4 102.6,281.4 103.8,281.3 105.1,281.3 106.4,281.3 107.7,281.2 108.9,281.2 110.2,281.1 111.5,281.1 112.8,281 114,281 115.3,280.9 116.6,280.9 117.9,280.8 119.1,280.7 120.4,280.7 121.7,280.6 123,280.5 124.2,280.4 125.5,280.3 126.8,280.2 128,280.1 129.3,280 130.6,279.9 131.9,279.8 133.1,279.7 134.4,279.5 135.7,279.4 137,279.2 138.2,279.1 139.5,278.9 140.8,278.7 142.1,278.5 143.3,278.3 144.6,278.1 145.9,277.9 147.2,277.6 148.4,277.4 149.7,277.1 151,276.8 152.2,276.5 153.5,276.2 154.8,275.9 156.1,275.5 157.3,275.1 158.6,274.7 159.9,274.3 161.2,273.8 162.4,273.4 163.7,272.9 165,272.3 166.3,271.8 167.5,271.2 168.8,270.5 170.1,269.9 171.3,269.2 172.6,268.4 173.9,267.6 175.2,266.8 176.4,265.9 177.7,265 179,264 180.3,263 181.5,262 182.8,260.8 184.1,259.6 185.4,258.4 186.6,257 187.9,255.7 189.2,254.2 190.5,252.6 191.7,251 193,249.3 194.3,247.6 195.5,245.7 196.8,243.7 198.1,241.7 199.4,239.5 200.6,237.3 201.9,234.9 203.2,232.5 204.5,229.9 205.7,227.2 207,224.4 208.3,221.5 209.6,218.4 210.8,215.3 212.1,212 213.4,208.6 214.7,205 215.9,201.3 217.2,197.5 218.5,193.6 219.7,189.5 221,185.4 222.3,181 223.6,176.6 224.8,172 226.1,167.4 227.4,162.6 228.7,157.7 229.9,152.7 231.2,147.7 232.5,142.5 233.8,137.3 235,132 236.3,126.7 237.6,121.4 238.8,116.1 240.1,110.8 241.4,105.5 242.7,100.3 243.9,95.1 245.2,90.1 246.5,85.2 247.8,80.5 249,75.9 250.3,71.6 251.6,67.5 252.9,63.7 254.1,60.3 255.4,57.1 256.7,54.4 258,52.1 259.2,50.2 260.5,48.8 261.8,47.9 263,47.6 264.3,47.8 265.6,48.6 266.9,50 268.1,52 269.4,54.6 270.7,57.8 272,61.7 273.2,66.2 274.5,71.2 275.8,76.9 277.1,83.1 278.3,89.9 279.6,97.1 280.9,104.8 282.2,112.8 283.4,121.2 284.7,129.9 286,138.8 287.2,147.8 288.5,156.9 289.8,166 291.1,175 292.3,183.9 293.6,192.6 294.9,201 296.2,209.1 297.4,216.8 298.7,224.1 300,231 301.3,237.4 302.5,243.3 303.8,248.7 305.1,253.6 306.4,257.9 307.6,261.8 308.9,265.3 310.2,268.2 311.4,270.8 312.7,273 314,274.8 315.3,276.3 316.5,277.6 317.8,278.6 319.1,279.4 320.4,280 321.6,280.5 322.9,280.9 324.2,281.2 325.5,281.4 326.7,281.6 328,281.7 329.3,281.7 330.5,281.8 331.8,281.8 333.1,281.9 334.4,281.9 335.6,281.9 336.9,281.9 338.2,281.9 339.5,281.9 340.7,281.9 342,281.9 343.3,281.9 344.6,281.9 345.8,281.9 347.1,281.9 348.4,281.9 349.7,281.9 350.9,281.9 352.2,281.9" fill="none" stroke="var(--accent)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>
<circle cx="51.7" cy="281.9" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="73.8" cy="281.8" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="95.8" cy="281.5" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="117.9" cy="280.8" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="140" cy="278.8" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="162" cy="273.5" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="184.1" cy="259.6" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="206.2" cy="226.3" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="228.2" cy="159.3" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="250.3" cy="71.6" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="272.4" cy="63.1" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="294.5" cy="198.1" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="316.5" cy="277.6" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<circle cx="338.6" cy="281.9" r="3.4" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<text x="40.2" y="53.9" font-size="13" fill="var(--ink)" text-anchor="start">one point of the rule</text>
<text x="40.2" y="70.8" font-size="13" fill="var(--muted)" text-anchor="start">= one Gaussian exp(−r<tspan dy="-5.2" font-size="9.9">2</tspan><tspan dy="5.2">t</tspan><tspan dy="3.4" font-size="9.9">j</tspan><tspan dy="-8.6" font-size="9.9">2</tspan><tspan dy="5.2">)</tspan></text>
<line x1="417.2" y1="281.9" x2="704.4" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="245.7" x2="704.4" y2="245.7" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="209.5" x2="704.4" y2="209.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="173.3" x2="704.4" y2="173.3" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="137.2" x2="704.4" y2="137.2" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="101" x2="704.4" y2="101" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="64.8" x2="704.4" y2="64.8" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="28.6" x2="704.4" y2="28.6" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="28.6" x2="417.2" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="492.8" y1="28.6" x2="492.8" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="568.4" y1="28.6" x2="568.4" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="643.9" y1="28.6" x2="643.9" y2="281.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="417.2" y1="281.9" x2="704.4" y2="281.9" stroke="var(--ink)" stroke-width="1.6"/>
<text x="409.4" y="286.3" font-size="13" fill="var(--muted)" text-anchor="end">1e-140</text>
<text x="409.4" y="250.1" font-size="13" fill="var(--muted)" text-anchor="end">1e-120</text>
<text x="409.4" y="213.9" font-size="13" fill="var(--muted)" text-anchor="end">1e-100</text>
<text x="409.4" y="177.8" font-size="13" fill="var(--muted)" text-anchor="end">1e-80</text>
<text x="409.4" y="141.6" font-size="13" fill="var(--muted)" text-anchor="end">1e-60</text>
<text x="409.4" y="105.4" font-size="13" fill="var(--muted)" text-anchor="end">1e-40</text>
<text x="409.4" y="69.2" font-size="13" fill="var(--muted)" text-anchor="end">1e-20</text>
<text x="409.4" y="33" font-size="13" fill="var(--muted)" text-anchor="end">1</text>
<text x="417.2" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">0</text>
<text x="492.8" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">25</text>
<text x="568.4" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">50</text>
<text x="643.9" y="298.2" font-size="13" fill="var(--muted)" text-anchor="middle">75</text>
<text x="560.8" y="322.9" font-size="15.6" fill="var(--ink)" text-anchor="middle">scales for each factor 4 (Q)</text>
<text x="370.4" y="16.3" font-size="13.7" fill="var(--muted)" text-anchor="start">largest relative error of the sum</text>
<polyline points="432.3,39.3 447.4,52.8 462.5,66.4 477.7,80.2 492.8,94 507.9,107.8 523,121.7 538.1,135.6 553.2,149.5 568.4,163.4 583.5,177.3 598.6,191.2 613.7,205.1 628.8,219.1 643.9,233 659.1,246.9 674.2,260.9 689.3,274.8" fill="none" stroke="var(--muted)" stroke-width="1.4" stroke-dasharray="6 4" stroke-linejoin="round" stroke-linecap="round"/>
<circle cx="432.3" cy="39.3" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 5: 1.2e-6</title></circle>
<circle cx="447.4" cy="52.8" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 10: 4.4e-14</title></circle>
<circle cx="462.5" cy="66.4" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 15: 1.2e-21</title></circle>
<circle cx="477.7" cy="80.2" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 20: 3.1e-29</title></circle>
<circle cx="492.8" cy="94" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 25: 7.2e-37</title></circle>
<circle cx="507.9" cy="107.8" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 30: 1.6e-44</title></circle>
<circle cx="523" cy="121.7" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 35: 3.5e-52</title></circle>
<circle cx="538.1" cy="135.6" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 40: 7.3e-60</title></circle>
<circle cx="553.2" cy="149.5" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 45: 1.5e-67</title></circle>
<circle cx="568.4" cy="163.4" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 50: 3.2e-75</title></circle>
<circle cx="583.5" cy="177.3" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 55: 6.6e-83</title></circle>
<circle cx="598.6" cy="191.2" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 60: 1.3e-90</title></circle>
<circle cx="613.7" cy="205.1" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 65: 2.7e-98</title></circle>
<circle cx="628.8" cy="219.1" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 70: 5.4e-106</title></circle>
<circle cx="643.9" cy="233" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 75: 1.1e-113</title></circle>
<circle cx="659.1" cy="246.9" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 80: 2.2e-121</title></circle>
<circle cx="674.2" cy="260.9" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 85: 4.3e-129</title></circle>
<circle cx="689.3" cy="274.8" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>Q = 90: 8.3e-137</title></circle>
<rect x="639.8" y="228.8" width="8.3" height="8.3" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>Q = 75 (the runs): 1.1e-113</title></rect>
<line x1="643.9" y1="226" x2="643.9" y2="122.7" stroke="var(--muted)" stroke-width="1"/>
<text x="698.4" y="97.4" font-size="13" fill="var(--ink)" text-anchor="end">the runs: Q = 75,</text>
<text x="698.4" y="114.3" font-size="13" fill="var(--ink)" text-anchor="end">error 1.1e-113</text>
<circle cx="441.9" cy="244.2" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<text x="461.4" y="248.6" font-size="13" fill="var(--ink)" text-anchor="start">computed</text>
<line x1="428.9" y1="263.7" x2="454.9" y2="263.7" stroke="var(--muted)" stroke-width="1.4" stroke-dasharray="6 4" stroke-linecap="round"/>
<text x="461.4" y="268.1" font-size="13" fill="var(--ink)" text-anchor="start">leading term</text>
</svg>
<figcaption>Left: the integrand as a function of v = ln t (red) and the points of the trapezoidal rule (blue), drawn for 4 points for each factor 4 in t. The runs use 75. Each point is one Gaussian of the sum. Right: the largest relative error of the sum for Q = 5 to 90 scales for each factor 4, computed with 1200-bit arithmetic (dots), and the leading term of the argument (dashed line). The square is the setting of the runs, Q = 75.</figcaption>
</figure>

**The range.** The sum must be finite. On mesh A the program keeps the scales from $j_0=-4747$ to $j_1=9664$: 14 412 Gaussians. The widest has $1.3\cdot10^{38}$ times the side of the cube. The narrowest has the width $2.6\cdot10^{-78}$, which is 17 times smaller than the distance $4.4\cdot10^{-77}$ of the nearest node from an edge. One number, the decimal setting $D=105$, gives the step and the two limits. [Appendix B](#b-the-rule-for-the-scales) has the rule.

**Separation.** A Gaussian of a distance is a product of Gaussians of the coordinates. Take a target $x$ and a source face. Let $\delta$ be the distance of $x$ from the plane of the source face, and $(u_0,v_0)$ the foot of $x$ in that plane. Then $r^2=\delta^2+(u-u_0)^2+(v-v_0)^2$, and one scale $t$ adds to $(Pf)(x)$ from one source patch the term

$$
\small
\begin{gathered}
\frac{2h}{\pi^{3/2}}\,(t\delta)\,e^{-(t\delta)^2}\sum_{a,b}G_a(t,u_0)\,f_{ab}\,G_b(t,v_0),\\[4pt]
G_a(t,u_0)=\int t\,e^{-t^2(u-u_0)^2}\,\ell_a(u)\,du .
\end{gathered}
$$

The number $G_a$ is the integral of a polynomial times a Gaussian over one interval. The program computes it in closed form with recurrences for Legendre polynomials. It cuts each Gaussian at $t\,|u-u_0|=A=17.02$, where the Gaussian is $1.4\cdot10^{-126}$. All numbers $G_a$ of one interval and one scale form a small matrix, a table. The kernel is now in the tables, and the transfer is a sum of matrix products.

## One transfer as a hierarchy of blocks

**Two adjacent faces.** Take a target at the distance $x$ from the common edge, and a source on the other face at the distance $z$ from that edge. Let $u_0$ and $u$ be their positions along the edge. Then $\delta=x$ and $r^2=x^2+z^2+(u-u_0)^2$. One scale has one factor for each coordinate:

1. a Gaussian of $z$ that is centred on the edge. It collapses the source field across the edge. This is the edge projection.
2. a Gaussian of $u-u_0$. It smooths the result along the edge.
3. the weight $t\,x\,e^{-(tx)^2}$ of the target distance.

So one scale adds a matrix of rank one to the field of the target face: the weight of step 3 times a function of $u_0$. All four adjacent faces work this way. Only the opposite face needs tables on two sides. It is at the distance 1, and only the 4 901 scales with $t\le17.2$ see it.

**Three sizes of intervals.** The mesh has intervals of all sizes from $1/2$ to $10^{-72}$, and the sum has Gaussians of all these widths. The program groups the scales into blocks. Block $q$ has the 75 scales with $1.01\le t\,b_q\le3.96$: their width is near the size $b_q=4^{-q}/2$ of the interval of depth $q$. Measure all lengths in the unit $b_q$. Then the block sees three kinds of intervals.

- **The region.** All intervals deeper than $q$ are in $[0,\tfrac14]$. They are small against the Gaussian. The program does not use their nodes one by one. It describes the field on the region by 96 numbers: moments against Legendre polynomials on the source side, values at 96 points on the target side. One pass from the deepest interval upward makes the moments of all regions, and one pass downward gives the results to the nodes.
- **Ten intervals with dense tables.** The intervals of depth $q$ to $q-9$ reach from $\tfrac14$ to $4^9$ units. Each has a dense table for each scale.
- **The far intervals.** From depth $q-10$ on, an interval is so long that the cut Gaussian around each node is inside the interval. A full Gaussian smooths a polynomial $f$ by a short series,
$$
\int t\,e^{-t^2(u-u_0)^2}f(u)\,du=\sqrt\pi\,\sum_{n\ge0}\frac{f^{(2n)}(u_0)}{n!\,(2t)^{2n}} .
$$
The program stores the matrices of the derivatives once and needs no table for each scale.

Up to the factor $\sqrt\pi$, the series is the solution of the heat equation with the start $f$ at the time $1/(4t^2)$. This smoothing has the name Weierstrass transform, and I call the series the heat series. [Hirschman and Widder (1955), chapter VIII](https://doi.org/10.1515/9781400877072) and [Rosenbloom and Widder (1959)](https://www.ams.org/journals/tran/1959-092-02/S0002-9947-1959-0107118-2/)

The edge projection and the weight of step 3 are still more local. A Gaussian at the edge ends at $A/t\le16.9$ units, inside the interval of depth $q-3$.

<figure>
<svg viewBox="0 0 720 318" width="720" role="img" aria-label="Top: the scales of the kernel sum from index −4747 to 9664 form 130 blocks: one block of 4785 wide Gaussians and 129 blocks of at most 75. Bottom: one block sees the half-edge as a region next to the edge, ten intervals with dense tables and the far intervals with a heat series." style="max-width:100%;height:auto;font-family:inherit">
<text x="30" y="22" font-size="14.3" fill="var(--ink)" text-anchor="start">the 14 412 scales t<tspan dy="3.7" font-size="10.9">j</tspan><tspan dy="-3.7"> of mesh A, as 130 blocks</tspan></text>
<rect x="30" y="46" width="219.1" height="32" fill="var(--code-function)" fill-opacity="0.16" stroke="var(--code-function)" stroke-width="1"/>
<rect x="249.1" y="46" width="440.9" height="32" fill="var(--accent)" fill-opacity="0.1" stroke="var(--accent)" stroke-width="1"/>
<line x1="249.1" y1="46" x2="249.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="252.6" y1="46" x2="252.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="256" y1="46" x2="256" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="259.4" y1="46" x2="259.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="262.9" y1="46" x2="262.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="266.3" y1="46" x2="266.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="269.8" y1="46" x2="269.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="273.2" y1="46" x2="273.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="276.6" y1="46" x2="276.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="280.1" y1="46" x2="280.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="283.5" y1="46" x2="283.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="286.9" y1="46" x2="286.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="290.4" y1="46" x2="290.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="293.8" y1="46" x2="293.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="297.2" y1="46" x2="297.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="300.7" y1="46" x2="300.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="304.1" y1="46" x2="304.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="307.5" y1="46" x2="307.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="311" y1="46" x2="311" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="314.4" y1="46" x2="314.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="317.8" y1="46" x2="317.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="321.3" y1="46" x2="321.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="324.7" y1="46" x2="324.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="328.1" y1="46" x2="328.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="331.6" y1="46" x2="331.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="335" y1="46" x2="335" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="338.5" y1="46" x2="338.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="341.9" y1="46" x2="341.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="345.3" y1="46" x2="345.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="348.8" y1="46" x2="348.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="352.2" y1="46" x2="352.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="355.6" y1="46" x2="355.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="359.1" y1="46" x2="359.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="362.5" y1="46" x2="362.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="365.9" y1="46" x2="365.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="369.4" y1="46" x2="369.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="372.8" y1="46" x2="372.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="376.2" y1="46" x2="376.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="379.7" y1="46" x2="379.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="383.1" y1="46" x2="383.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="386.5" y1="46" x2="386.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="390" y1="46" x2="390" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="393.4" y1="46" x2="393.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="396.8" y1="46" x2="396.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="400.3" y1="46" x2="400.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="403.7" y1="46" x2="403.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="407.1" y1="46" x2="407.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="410.6" y1="46" x2="410.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="414" y1="46" x2="414" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="417.5" y1="46" x2="417.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="420.9" y1="46" x2="420.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="424.3" y1="46" x2="424.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="427.8" y1="46" x2="427.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="431.2" y1="46" x2="431.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="434.6" y1="46" x2="434.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="438.1" y1="46" x2="438.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="441.5" y1="46" x2="441.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="444.9" y1="46" x2="444.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="448.4" y1="46" x2="448.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="451.8" y1="46" x2="451.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="455.2" y1="46" x2="455.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="458.7" y1="46" x2="458.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="462.1" y1="46" x2="462.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="465.5" y1="46" x2="465.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="469" y1="46" x2="469" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="472.4" y1="46" x2="472.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="475.8" y1="46" x2="475.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="479.3" y1="46" x2="479.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="482.7" y1="46" x2="482.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="486.2" y1="46" x2="486.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="489.6" y1="46" x2="489.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="493" y1="46" x2="493" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="496.5" y1="46" x2="496.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="499.9" y1="46" x2="499.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="503.3" y1="46" x2="503.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="506.8" y1="46" x2="506.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="510.2" y1="46" x2="510.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="513.6" y1="46" x2="513.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="517.1" y1="46" x2="517.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="520.5" y1="46" x2="520.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="523.9" y1="46" x2="523.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="527.4" y1="46" x2="527.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="530.8" y1="46" x2="530.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="534.2" y1="46" x2="534.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="537.7" y1="46" x2="537.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="541.1" y1="46" x2="541.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="544.5" y1="46" x2="544.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="548" y1="46" x2="548" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="551.4" y1="46" x2="551.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="554.8" y1="46" x2="554.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="558.3" y1="46" x2="558.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="561.7" y1="46" x2="561.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="565.2" y1="46" x2="565.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="568.6" y1="46" x2="568.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="572" y1="46" x2="572" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="575.5" y1="46" x2="575.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="578.9" y1="46" x2="578.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="582.3" y1="46" x2="582.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="585.8" y1="46" x2="585.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="589.2" y1="46" x2="589.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="592.6" y1="46" x2="592.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="596.1" y1="46" x2="596.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="599.5" y1="46" x2="599.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="602.9" y1="46" x2="602.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="606.4" y1="46" x2="606.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="609.8" y1="46" x2="609.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="613.2" y1="46" x2="613.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="616.7" y1="46" x2="616.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="620.1" y1="46" x2="620.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="623.5" y1="46" x2="623.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="627" y1="46" x2="627" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="630.4" y1="46" x2="630.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="633.9" y1="46" x2="633.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="637.3" y1="46" x2="637.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="640.7" y1="46" x2="640.7" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="644.2" y1="46" x2="644.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="647.6" y1="46" x2="647.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="651" y1="46" x2="651" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="654.5" y1="46" x2="654.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="657.9" y1="46" x2="657.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="661.3" y1="46" x2="661.3" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="664.8" y1="46" x2="664.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="668.2" y1="46" x2="668.2" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="671.6" y1="46" x2="671.6" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="675.1" y1="46" x2="675.1" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="678.5" y1="46" x2="678.5" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="681.9" y1="46" x2="681.9" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="685.4" y1="46" x2="685.4" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<line x1="688.8" y1="46" x2="688.8" y2="78" stroke="var(--accent)" stroke-width="0.6"/>
<text x="139.6" y="66.4" font-size="13" fill="var(--ink)" text-anchor="middle">block −1: 4 785 scales</text>
<text x="30" y="94" font-size="13" fill="var(--muted)" text-anchor="start">j = −4747: Gaussians 1e38 times wider than the cube</text>
<text x="690" y="94" font-size="13" fill="var(--muted)" text-anchor="end">j = 9664: width 1e-78 of the side</text>
<text x="469.6" y="38" font-size="13" fill="var(--muted)" text-anchor="middle">blocks 0 to 128: 75 scales each (the last: 27), a factor 4 in width</text>
<text x="30" y="143" font-size="14.3" fill="var(--ink)" text-anchor="start">what block q sees along one half-edge (unit of length: b<tspan dy="3.7" font-size="10.9">q</tspan><tspan dy="-3.7"> = 4</tspan><tspan dy="-5.7" font-size="10.9">−q</tspan><tspan dy="5.7">/2)</tspan></text>
<rect x="30" y="205" width="46" height="40" fill="var(--accent)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<text x="53" y="229.4" font-size="12" fill="var(--ink)" text-anchor="middle">region</text>
<rect x="76" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="99" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">0</text>
<rect x="122" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="145" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">1</text>
<rect x="168" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="191" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">2</text>
<rect x="214" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="237" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">3</text>
<rect x="260" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="283" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">4</text>
<rect x="306" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="329" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">5</text>
<rect x="352" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="375" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">6</text>
<rect x="398" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="421" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">7</text>
<rect x="444" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="467" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">8</text>
<rect x="490" y="205" width="46" height="40" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="513" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">9</text>
<rect x="536" y="205" width="46" height="40" fill="var(--code-function)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<text x="559" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">10</text>
<rect x="582" y="205" width="46" height="40" fill="var(--code-function)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<text x="605" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">11</text>
<rect x="628" y="205" width="46" height="40" fill="var(--code-function)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<text x="651" y="229.4" font-size="13" fill="var(--ink)" text-anchor="middle">…</text>
<text x="30" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">0</text>
<text x="76" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">¼</text>
<text x="122" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">1</text>
<text x="168" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4</text>
<text x="214" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">2</tspan></text>
<text x="260" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">3</tspan></text>
<text x="306" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">4</tspan></text>
<text x="352" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">5</tspan></text>
<text x="398" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">6</tspan></text>
<text x="444" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">7</tspan></text>
<text x="490" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">8</tspan></text>
<text x="536" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">9</tspan></text>
<text x="582" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">10</tspan></text>
<text x="628" y="261.3" font-size="13" fill="var(--muted)" text-anchor="middle">4<tspan dy="-5.2" font-size="9.9">11</tspan></text>
<line x1="30" y1="205" x2="30" y2="245" stroke="var(--ink)" stroke-width="2.2"/>
<text x="26" y="193" font-size="12" fill="var(--muted)" text-anchor="start">edge</text>
<path d="M78 198 V191 H534 V198" fill="none" stroke="var(--muted)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<text x="306" y="184.5" font-size="13" fill="var(--ink)" text-anchor="middle">intervals of depth q − 0 to q − 9: dense tables</text>
<path d="M538 198 V191 H672 V198" fill="none" stroke="var(--muted)" stroke-width="1" stroke-linejoin="round" stroke-linecap="round"/>
<text x="605" y="184.5" font-size="13" fill="var(--ink)" text-anchor="middle">heat series</text>
<line x1="30" y1="279" x2="215.8" y2="279" stroke="var(--accent)" stroke-width="2"/>
<line x1="215.8" y1="273" x2="215.8" y2="285" stroke="var(--accent)" stroke-width="2"/>
<text x="30" y="298.5" font-size="13" fill="var(--ink)" text-anchor="start">reach of a Gaussian from the edge: at most 16.9 units</text>
<text x="674" y="298.5" font-size="13" fill="var(--muted)" text-anchor="end">region: all deeper intervals, as 96 Legendre modes</text>
</svg>
<figcaption>Top: the 14 412 scales of mesh A in the order of their index j. Blue: block −1 with the 4 785 widest scales, for which the full half-edge is one region. Red: the blocks 0 to 128, with one line for each block. Bottom: the half-edge as block q sees it, on a logarithmic axis. The unit of length is the size of the interval of depth q. Red cell: the region with all deeper intervals. White cells: the ten intervals with dense tables; the number in a cell is the depth below q. Blue cells: far intervals with the heat series. Red bar: the reach of a Gaussian that is centred on the edge.</figcaption>
</figure>

**One set of tables.** In the unit $b_q$ the mesh looks the same from each block: the region, then the intervals $[\tfrac14,1]$, $[1,4]$, $[4,16]$ and so on. And block $q+1$ has the scales of block $q$ times 4, because the step is $h=\ln4/75$. So one set of tables serves all blocks and all depths: 27 190 tables for $k=192$, 12.5 GiB. Their construction took 4 711 s.

**Names.** The parts are known ideas. The fast Gauss transform evaluates sums of Gaussians with expansions that move from box to box. The fast multipole method has the pass upward and the pass downward. Its variants without analytic expansions use values at points, as the region does. Multilevel matrix multiplication and hierarchical matrices treat a kernel by its smoothness at each distance. The scheme here is none of them: it uses the special form of this mesh, intervals in the ratio 4 at an edge. [Greengard and Strain (1991)](https://math.nyu.edu/~greengar/fgt_1991.pdf), [Greengard and Rokhlin (1987)](https://doi.org/10.1016/0021-9991(87)90140-9), [Ying, Biros and Zorin (2004)](https://mrl.cs.nyu.edu/~dzorin/papers/ying2004kia.pdf), [Brandt and Lubrecht (1990)](https://doi.org/10.1016/0021-9991(90)90171-V), [Hackbusch (1999)](https://doi.org/10.1007/s006070050015) and [Martinsson (2019)](https://doi.org/10.1137/1.9781611976045)

**Tests.** On a mesh with 6 nodes for each interval and 6 intervals I compared the hierarchy with the direct sum over all scales, at the setting $D=105$ of the runs. The largest difference is $6.0\cdot10^{-119}$ for the constant field and $1.3\cdot10^{-118}$ for a random field. At full size, the transfer of the field 1 must give 1. The largest deviation at a node is $2.11\cdot10^{-115}$ on mesh A and $2.13\cdot10^{-115}$ on mesh B. This number is the error of the kernel sum, not of the hierarchy: the direct sum on the small mesh has $1.84\cdot10^{-115}$, and with the setting $D=115$ it has $1.7\cdot10^{-125}$.

## Exact arithmetic with 20-bit limbs

A field value has 420 fraction bits, about 126 decimal digits. A library for multiple precision, such as MPFR, makes one product at a time. A matrix product of such numbers is far slower than the matrix product of the numbers of the processor. The first post put the products on a graphics card with the Ozaki scheme II. This post uses the processor. [Fousse et al. (2007)](https://doi.org/10.1145/1236463.1236468)

**Limbs.** A number is a row of digits in the base $2^{20}$,

$$
x=\sum_{n}d_n\,2^{-20n},\qquad |d_n|\le2^{19}.
$$

A digit of a long number has the name limb in the GMP library, and I use this word. The limbs are balanced: each has a sign. Signed digits keep the carries short. [GMP manual](https://gmplib.org/manual/Nomenclature-and-Types.html), [Avizienis (1961)](https://doi.org/10.1109/TEC.1961.5219227) and [Brent and Zimmermann (2010), §1.1](https://arxiv.org/abs/1004.4710)

**Products.** Each limb is stored as a binary64 number. A matrix $A$ of long numbers is a stack of limb matrices $A_0,A_1,\ldots$ Limb $e$ of the product $C=AB$ is

$$
C_e=\sum_{p+q=e}A_p\,B_q .
$$

Put the matrices $A_p$ side by side and the matrices $B_q$ on top of each other in the opposite order. Then one product of two large matrices gives $C_e$. This product is DGEMM, the matrix product of the BLAS library. It is one of the best tuned routines of a processor. [Dongarra, Du Croz, Hammarling and Duff (1990)](https://doi.org/10.1145/77626.79170) and [Goto and van de Geijn (2008)](https://doi.org/10.1145/1356052.1356053)

The result is exact. A product of two limbs is at most $2^{38}$. A sum of $2^{13}$ such products is at most $2^{51}$. A binary64 number holds each integer up to $2^{53}$. So DGEMM makes no rounding error, in each order of its additions. The program splits a longer sum. After the product it moves the carries, $d\leftarrow d-2^{20}\,\mathrm{round}(d/2^{20})$. A wider limb gives fewer limbs for each number and shorter exact sums: with 24-bit limbs a sum can have only 64 products.

The same idea is in exact linear algebra over finite fields, where the reduction by the modulus waits until a sum is near $2^{53}$, and in error-free transformations of matrix products. [Dumas, Giorgi and Pernet (2008)](https://arxiv.org/abs/cs/0601133) and [Ozaki, Ogita, Oishi and Rump (2012)](https://doi.org/10.1007/s11075-011-9478-1)

<figure>
<svg viewBox="0 0 720 330" width="720" role="img" aria-label="Top: a number is a row of 20-bit limbs; limb 15 holds the last bit of the reference voltage and limb 21 the last bit of a stored field value. Bottom: one limb of a matrix product is one matrix product of stacked limb matrices, which is exact in binary64." style="max-width:100%;height:auto;font-family:inherit">
<text x="30" y="24" font-size="14.3" fill="var(--ink)" text-anchor="start">a number: x = Σ d<tspan dy="3.7" font-size="10.9">n</tspan><tspan dy="-3.7"> · 2</tspan><tspan dy="-5.7" font-size="10.9">−20n</tspan><tspan dy="5.7">, each limb d</tspan><tspan dy="3.7" font-size="10.9">n</tspan><tspan dy="-3.7"> an integer with |d</tspan><tspan dy="3.7" font-size="10.9">n</tspan><tspan dy="-3.7">| ≤ 2</tspan><tspan dy="-5.7" font-size="10.9">19</tspan></text>
<rect x="30" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="43" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">0</text>
<rect x="56" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="69" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">1</text>
<rect x="82" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="95" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">2</text>
<rect x="108" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="121" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">3</text>
<rect x="134" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="147" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">4</text>
<rect x="160" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="173" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">5</text>
<rect x="186" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="199" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">6</text>
<rect x="212" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="225" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">7</text>
<rect x="238" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="251" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">8</text>
<rect x="264" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="277" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">9</text>
<rect x="290" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="303" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">10</text>
<rect x="316" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="329" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">11</text>
<rect x="342" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="355" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">12</text>
<rect x="368" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="381" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">13</text>
<rect x="394" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="407" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">14</text>
<rect x="420" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="433" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">15</text>
<rect x="446" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="459" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">16</text>
<rect x="472" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="485" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">17</text>
<rect x="498" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="511" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">18</text>
<rect x="524" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="537" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">19</text>
<rect x="550" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="563" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">20</text>
<rect x="576" y="58" width="26" height="30" fill="var(--accent)" fill-opacity="0.12" stroke="var(--muted)" stroke-width="1"/>
<text x="589" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">21</text>
<rect x="602" y="58" width="26" height="30" fill="var(--code-function)" fill-opacity="0.1" stroke="var(--muted)" stroke-width="1"/>
<text x="615" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">22</text>
<rect x="628" y="58" width="26" height="30" fill="var(--code-function)" fill-opacity="0.1" stroke="var(--muted)" stroke-width="1"/>
<text x="641" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">23</text>
<rect x="654" y="58" width="26" height="30" fill="var(--code-function)" fill-opacity="0.1" stroke="var(--muted)" stroke-width="1"/>
<text x="667" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">24</text>
<rect x="680" y="58" width="26" height="30" fill="var(--code-function)" fill-opacity="0.1" stroke="var(--muted)" stroke-width="1"/>
<text x="693" y="77.4" font-size="11.4" fill="var(--muted)" text-anchor="middle">25</text>
<line x1="56" y1="88" x2="56" y2="100" stroke="var(--ink)" stroke-width="1.4"/>
<text x="56" y="114.3" font-size="13" fill="var(--ink)" text-anchor="middle">2<tspan dy="-5.2" font-size="9.9">0</tspan></text>
<text x="56" y="129.9" font-size="12.2" fill="var(--muted)" text-anchor="middle">unit</text>
<line x1="446" y1="88" x2="446" y2="100" stroke="var(--ink)" stroke-width="1.4"/>
<text x="446" y="114.3" font-size="13" fill="var(--ink)" text-anchor="middle">2<tspan dy="-5.2" font-size="9.9">−300</tspan></text>
<text x="446" y="129.9" font-size="12.2" fill="var(--muted)" text-anchor="middle">reference voltage</text>
<line x1="602" y1="88" x2="602" y2="100" stroke="var(--ink)" stroke-width="1.4"/>
<text x="602" y="114.3" font-size="13" fill="var(--ink)" text-anchor="middle">2<tspan dy="-5.2" font-size="9.9">−420</tspan></text>
<text x="602" y="129.9" font-size="12.2" fill="var(--muted)" text-anchor="middle">fields, products</text>
<line x1="706" y1="88" x2="706" y2="100" stroke="var(--ink)" stroke-width="1.4"/>
<text x="710" y="114.3" font-size="13" fill="var(--ink)" text-anchor="end">2<tspan dy="-5.2" font-size="9.9">−500</tspan></text>
<text x="710" y="129.9" font-size="12.2" fill="var(--muted)" text-anchor="end">tables</text>
<text x="30" y="176" font-size="14.3" fill="var(--ink)" text-anchor="start">one limb of a product: C<tspan dy="3.7" font-size="10.9">e</tspan><tspan dy="-3.7"> = Σ A</tspan><tspan dy="3.7" font-size="10.9">p</tspan><tspan dy="-3.7"> B</tspan><tspan dy="3.7" font-size="10.9">q</tspan><tspan dy="-3.7"> over p + q = e, as one call of DGEMM</tspan></text>
<rect x="30" y="216" width="46" height="46" fill="var(--accent)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<rect x="76" y="216" width="46" height="46" fill="var(--accent)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<rect x="122" y="216" width="46" height="46" fill="var(--accent)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<text x="53" y="243.4" font-size="13" fill="var(--ink)" text-anchor="middle" font-style="italic">A<tspan dy="3.4" font-size="9.9">1</tspan></text>
<text x="99" y="243.4" font-size="13" fill="var(--ink)" text-anchor="middle" font-style="italic">A<tspan dy="3.4" font-size="9.9">2</tspan></text>
<text x="145" y="243.4" font-size="13" fill="var(--ink)" text-anchor="middle" font-style="italic">A<tspan dy="3.4" font-size="9.9">3</tspan></text>
<text x="182" y="243.4" font-size="19.5" fill="var(--ink)" text-anchor="middle">·</text>
<rect x="196" y="193" width="46" height="30.7" fill="var(--code-function)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<rect x="196" y="223.7" width="46" height="30.7" fill="var(--code-function)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<rect x="196" y="254.4" width="46" height="30.7" fill="var(--code-function)" fill-opacity="0.14" stroke="var(--muted)" stroke-width="1"/>
<text x="219" y="212.8" font-size="13" fill="var(--ink)" text-anchor="middle" font-style="italic">B<tspan dy="3.4" font-size="9.9">3</tspan></text>
<text x="219" y="243.5" font-size="13" fill="var(--ink)" text-anchor="middle" font-style="italic">B<tspan dy="3.4" font-size="9.9">2</tspan></text>
<text x="219" y="274.2" font-size="13" fill="var(--ink)" text-anchor="middle" font-style="italic">B<tspan dy="3.4" font-size="9.9">1</tspan></text>
<text x="260" y="243.4" font-size="16.9" fill="var(--ink)" text-anchor="middle">=</text>
<rect x="278" y="216" width="46" height="46" fill="var(--ink)" fill-opacity="0.08" stroke="var(--muted)" stroke-width="1"/>
<text x="301" y="243.4" font-size="13" fill="var(--ink)" text-anchor="middle" font-style="italic">C<tspan dy="3.4" font-size="9.9">4</tspan></text>
<text x="354" y="206" font-size="13" fill="var(--ink)" text-anchor="start">each limb product is below 2<tspan dy="-5.2" font-size="9.9">38</tspan><tspan dy="5.2"> in size</tspan></text>
<text x="354" y="225.5" font-size="13" fill="var(--ink)" text-anchor="start">one sum has at most 2<tspan dy="-5.2" font-size="9.9">13</tspan><tspan dy="5.2"> of them: below 2</tspan><tspan dy="-5.2" font-size="9.9">51</tspan></text>
<text x="354" y="245" font-size="13" fill="var(--ink)" text-anchor="start">binary64 holds each integer below 2<tspan dy="-5.2" font-size="9.9">53</tspan><tspan dy="5.2">: no rounding</tspan></text>
<text x="354" y="264.5" font-size="13" fill="var(--muted)" text-anchor="start">then the carries: d ← d − 2<tspan dy="-5.2" font-size="9.9">20</tspan><tspan dy="5.2"> · round(d / 2</tspan><tspan dy="-5.2" font-size="9.9">20</tspan><tspan dy="5.2">)</tspan></text>
<text x="30" y="302" font-size="13" fill="var(--muted)" text-anchor="start">limbs as binary64 numbers in the products; three limbs in one 64-bit integer on disk</text>
</svg>
<figcaption>Top: a number as a row of 20-bit limbs. The marks give the last bit of the reference voltage (2<sup>−300</sup>), of the fields and products (2<sup>−420</sup>) and of the tables (2<sup>−500</sup>). Red: limbs of a field. Blue: more limbs of a table. Bottom: one limb of a matrix product as one product of stacked limb matrices, here limb 4 of a product of numbers with three limbs.</figcaption>
</figure>

**Sizes.** A field is stored to the limb 21, that is to $2^{-420}=3.7\cdot10^{-127}$. A product is cut there: the program does not make the limb products below limb 21. In the test of the arithmetic, with matrices of $30\times40$ and $40\times20$ numbers, the cut changes a product by at most $1.1\cdot10^{7}$ units of the last limb, that is $3.9\cdot10^{-120}$. The tests of a full transfer in the section before include this error. The tables go to $2^{-500}$.

**Centered fields.** The solver stores $e_j=v_j-V_{\rm ref}$ in place of $v_j$. The reference voltage $V_{\rm ref}$ is the reciprocal of the 72-place value of the earlier meshes, rounded to the grid $2^{-300}$. A transfer keeps a constant, so $e_j$ obeys the recurrence of $v_j$. The field $e_j$ is small: at most $5.5\cdot10^{-28}$ at the start and at most $1.2\cdot10^{-51}$ at step 58. Its leading limbs are zero, and the program does not multiply zeros. So a step is faster at the end of the run than at the start. Mesh B ran all its steps in one form of the solver: the steps 1 to 10 took 245 s in the mean, and the steps 54 to 58 took 173 s.

**Storage.** A field file has three limbs in each 64-bit integer. The fields are symmetric in the two coordinates of the face, so the file has only the patches on one side of the diagonal: 12.85 GB for mesh A. The tables are in memory as 32-bit floating-point numbers. A 20-bit integer is exact in this format.

## Chebyshev steps from a warm start

**The recurrence.** A plain transfer multiplies the part of the field that belongs to an eigenvalue $\lambda$ by $\lambda$. With eigenvalues up to 0.70, 58 transfers give only the factor $0.70^{58}=1.0\cdot10^{-9}$. A polynomial of degree 58 in $P$ can do much more, and the best polynomial for an interval is a Chebyshev polynomial. This is the Chebyshev semi-iterative method. [Flanders and Shortley (1950)](https://doi.org/10.1063/1.1699598), [Saad (2003), §12.3](https://www-users.cse.umn.edu/~saad/IterMethBook_2ndEd.pdf) and [Gutknecht and Röllin (2002)](https://www.sam.math.ethz.ch/~mhg/pub/Cheby-02ParComp.pdf)

Take $m=7/20$, the middle of $[0,\,0.70]$, and $t=(1-m)/m=13/7$. Let $B=(P-m)/(1-m)$, and let $T_0=1$, $T_1=t$, $T_{j+1}=2t\,T_j-T_{j-1}$ be the values of the Chebyshev polynomials at $t$. Then

$$
\small
\begin{aligned}
v_1&=Bv_0,\\[4pt]
v_{j+1}&=(1+\beta_j)\,Bv_j-\beta_j\,v_{j-1},\quad \beta_j=\frac{T_{j-1}}{T_{j+1}}.
\end{aligned}
$$

Each step has one transfer. After $j$ steps, the part of the eigenvalue $\lambda$ has the factor $T_j((\lambda-m)/m)/T_j(t)$. It is 1 for $\lambda=1$: the constant stays. On $[0,\,0.70]$ it is at most $1/T_j(t)$, which falls by the factor 0.2922 for each step.

<figure>
<svg viewBox="0 0 720 400" width="720" role="img" aria-label="The factor that 58 Chebyshev steps put on an eigenvalue. It is below 2e-31 for all eigenvalues from 0 to 0.70, it is 2e-18 at 0.75, and it is 1 at the eigenvalue 1. Plain repeated transfers give 1e-9 at 0.70." style="max-width:100%;height:auto;font-family:inherit">
<line x1="65" y1="316" x2="699.2" y2="316" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="271.1" x2="699.2" y2="271.1" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="226.2" x2="699.2" y2="226.2" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="181.3" x2="699.2" y2="181.3" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="136.4" x2="699.2" y2="136.4" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="91.5" x2="699.2" y2="91.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="46.6" x2="699.2" y2="46.6" stroke="var(--rule)" stroke-width="1"/>
<line x1="82.9" y1="28.6" x2="82.9" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="202.6" y1="28.6" x2="202.6" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="322.3" y1="28.6" x2="322.3" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="441.9" y1="28.6" x2="441.9" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="561.6" y1="28.6" x2="561.6" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="681.3" y1="28.6" x2="681.3" y2="351.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="351.9" x2="699.2" y2="351.9" stroke="var(--ink)" stroke-width="1.6"/>
<text x="57.2" y="320.4" font-size="13" fill="var(--muted)" text-anchor="end">1e-30</text>
<text x="57.2" y="275.5" font-size="13" fill="var(--muted)" text-anchor="end">1e-25</text>
<text x="57.2" y="230.6" font-size="13" fill="var(--muted)" text-anchor="end">1e-20</text>
<text x="57.2" y="185.7" font-size="13" fill="var(--muted)" text-anchor="end">1e-15</text>
<text x="57.2" y="140.8" font-size="13" fill="var(--muted)" text-anchor="end">1e-10</text>
<text x="57.2" y="95.9" font-size="13" fill="var(--muted)" text-anchor="end">1e-5</text>
<text x="57.2" y="51" font-size="13" fill="var(--muted)" text-anchor="end">1</text>
<text x="82.9" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">0</text>
<text x="202.6" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">0.2</text>
<text x="322.3" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">0.4</text>
<text x="441.9" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">0.6</text>
<text x="561.6" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">0.8</text>
<text x="681.3" y="368.2" font-size="13" fill="var(--muted)" text-anchor="middle">1</text>
<text x="382.1" y="392.9" font-size="15.6" fill="var(--ink)" text-anchor="middle">eigenvalue λ of the transfer</text>
<text x="10.4" y="16.3" font-size="13.7" fill="var(--muted)" text-anchor="start">factor on the eigenvalue after 58 steps</text>
<polyline points="238.5,351.3 241.5,347 244.5,342.7 247.5,338.6 250.5,334.5 253.5,330.5 256.5,326.6 259.4,322.7 262.4,318.9 265.4,315.2 268.4,311.5 271.4,307.9 274.4,304.3 277.4,300.8 280.4,297.4 283.4,294 286.4,290.6 289.4,287.3 292.4,284 295.3,280.8 298.3,277.7 301.3,274.6 304.3,271.5 307.3,268.4 310.3,265.4 313.3,262.5 316.3,259.6 319.3,256.7 322.3,253.8 325.3,251 328.3,248.3 331.2,245.5 334.2,242.8 337.2,240.1 340.2,237.5 343.2,234.9 346.2,232.3 349.2,229.7 352.2,227.2 355.2,224.7 358.2,222.2 361.2,219.8 364.2,217.4 367.1,215 370.1,212.6 373.1,210.2 376.1,207.9 379.1,205.6 382.1,203.4 385.1,201.1 388.1,198.9 391.1,196.7 394.1,194.5 397.1,192.3 400,190.2 403,188.1 406,185.9 409,183.9 412,181.8 415,179.8 418,177.7 421,175.7 424,173.7 427,171.7 430,169.8 433,167.8 435.9,165.9 438.9,164 441.9,162.1 444.9,160.2 447.9,158.4 450.9,156.5 453.9,154.7 456.9,152.9 459.9,151.1 462.9,149.3 465.9,147.5 468.9,145.8 471.8,144 474.8,142.3 477.8,140.6 480.8,138.8 483.8,137.2 486.8,135.5 489.8,133.8 492.8,132.1 495.8,130.5 498.8,128.9 501.8,127.2 504.8,125.6 507.7,124 510.7,122.4 513.7,120.9 516.7,119.3 519.7,117.8 522.7,116.2 525.7,114.7 528.7,113.2 531.7,111.6 534.7,110.1 537.7,108.6 540.7,107.2 543.6,105.7 546.6,104.2 549.6,102.8 552.6,101.3 555.6,99.9 558.6,98.5 561.6,97 564.6,95.6 567.6,94.2 570.6,92.8 573.6,91.5 576.5,90.1 579.5,88.7 582.5,87.4 585.5,86 588.5,84.7 591.5,83.3 594.5,82 597.5,80.7 600.5,79.4 603.5,78.1 606.5,76.8 609.5,75.5 612.4,74.2 615.4,72.9 618.4,71.7 621.4,70.4 624.4,69.1 627.4,67.9 630.4,66.7 633.4,65.4 636.4,64.2 639.4,63 642.4,61.8 645.4,60.6 648.3,59.4 651.3,58.2 654.3,57 657.3,55.8 660.3,54.6 663.3,53.5 666.3,52.3 669.3,51.1 672.3,50 675.3,48.8 678.3,47.7 681.3,46.6" fill="none" stroke="var(--muted)" stroke-width="1.4" stroke-dasharray="6 4" stroke-linejoin="round" stroke-linecap="round"/>
<rect x="82.9" y="322.2" width="418.8" height="29.7" fill="var(--accent)" fill-opacity="0.18"/>
<polyline points="82.9,322.2 501.8,322.2" fill="none" stroke="var(--accent)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>
<polyline points="501.8,322.2 503.3,297.8 504.8,286.7 506.2,278.1 507.7,270.9 509.2,264.6 510.7,258.9 512.2,253.6 513.7,248.7 515.2,244.2 516.7,239.9 518.2,235.8 519.7,231.9 521.2,228.1 522.7,224.5 524.2,221.1 525.7,217.7 527.2,214.5 528.7,211.3 530.2,208.3 531.7,205.3 533.2,202.5 534.7,199.6 536.2,196.9 537.7,194.2 539.2,191.6 540.6,189 542.1,186.5 543.6,184.1 545.1,181.7 546.6,179.3 548.1,177 549.6,174.7 551.1,172.4 552.6,170.2 554.1,168.1 555.6,165.9 557.1,163.8 558.6,161.7 560.1,159.7 561.6,157.7 563.1,155.7 564.6,153.7 566.1,151.8 567.6,149.9 569.1,148 570.6,146.2 572.1,144.3 573.6,142.5 575.1,140.7 576.5,138.9 578,137.2 579.5,135.5 581,133.8 582.5,132.1 584,130.4 585.5,128.7 587,127.1 588.5,125.5 590,123.9 591.5,122.3 593,120.7 594.5,119.1 596,117.6 597.5,116 599,114.5 600.5,113 602,111.5 603.5,110.1 605,108.6 606.5,107.1 608,105.7 609.5,104.3 611,102.9 612.4,101.5 613.9,100.1 615.4,98.7 616.9,97.3 618.4,96 619.9,94.6 621.4,93.3 622.9,91.9 624.4,90.6 625.9,89.3 627.4,88 628.9,86.7 630.4,85.5 631.9,84.2 633.4,82.9 634.9,81.7 636.4,80.4 637.9,79.2 639.4,78 640.9,76.7 642.4,75.5 643.9,74.3 645.4,73.1 646.8,71.9 648.3,70.8 649.8,69.6 651.3,68.4 652.8,67.3 654.3,66.1 655.8,65 657.3,63.8 658.8,62.7 660.3,61.6 661.8,60.5 663.3,59.4 664.8,58.3 666.3,57.2 667.8,56.1 669.3,55 670.8,53.9 672.3,52.9 673.8,51.8 675.3,50.7 676.8,49.7 678.3,48.6 679.8,47.6 681.3,46.6" fill="none" stroke="var(--accent)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>
<polyline points="65,231.9 66.5,235.8 68,239.9 69.5,244.2 71,248.7 72.5,253.6 74,258.9 75.5,264.6 77,270.9 78.5,278.1 80,286.7 81.5,297.8 82.9,322.2" fill="none" stroke="var(--accent)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>
<polygon points="531.7,199.9 537.1,205.3 531.7,210.8 526.2,205.3" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>λ = 3/4: 2.1e-18</title></polygon>
<circle cx="681.3" cy="46.6" r="4.2" fill="var(--ink)" stroke="var(--paper)" stroke-width="2"><title>λ = 1: factor 1 (the constant field)</title></circle>
<text x="400" y="314.4" font-size="13" fill="var(--ink)" text-anchor="middle">at most 2.1e-31</text>
<text x="400" y="298.1" font-size="13" fill="var(--ink)" text-anchor="middle">on [0, 0.70]:</text>
<text x="542.1" y="217.7" font-size="13" fill="var(--ink)" text-anchor="start">3/4: 2.1e-18</text>
<text x="685.2" y="36.2" font-size="13" fill="var(--ink)" text-anchor="end">λ = 1: kept</text>
<line x1="78" y1="44.2" x2="104" y2="44.2" stroke="var(--accent)" stroke-width="2" stroke-linecap="round"/>
<text x="110.5" y="48.6" font-size="13" fill="var(--ink)" text-anchor="start">Chebyshev recurrence, 58 steps</text>
<line x1="78" y1="63.7" x2="104" y2="63.7" stroke="var(--muted)" stroke-width="1.4" stroke-dasharray="6 4" stroke-linecap="round"/>
<text x="110.5" y="68.1" font-size="13" fill="var(--ink)" text-anchor="start">58 plain transfers: λ<tspan dy="-5.2" font-size="9.9">58</tspan></text>
</svg>
<figcaption>The factor that 58 steps put on the part of the field with the eigenvalue λ. Red: the Chebyshev recurrence with m = 7/20 and t = 13/7. Inside [0, 0.70] the factor has 58 zeros; the band shows its largest size, 2.1·10<sup>−31</sup>. Dashed: 58 plain transfers. The diamond is the eigenvalue 3/4, the black dot the eigenvalue 1 of the constant field.</figcaption>
</figure>

**The warm start.** The steps can start from any field with the mean $V$ over the equilibrium charge. Take a field $H_0$ and set $v_0=g+PH_0-H_0$. A transfer does not change a mean over the equilibrium charge, so $PH_0-H_0$ has the mean 0, for each $H_0$. Thus $v_0$ has the limit of $g$. If $H_0$ is near a solution of $H-PH=g-V$, then $v_0$ is near the constant $V$ from the start.

Here $H_0$ comes from the earlier mesh with 128 nodes for each interval and 92 intervals. I call it the parent field. The program reads it from a file of 2.6 GB, checks its SHA-256 digest, takes its polynomial on each patch at the new nodes, and makes one transfer. The start field $e_0$ has the largest value $5.5\cdot10^{-28}$ on both meshes. A cold start, $v_0=g$, has 0.24. [NIST (2015), FIPS 180-4](https://doi.org/10.6028/NIST.FIPS.180-4)

I did not make a cold start at full size. I made cold starts on the meshes $(52,36)$ and $(55,38)$ with 80 steps. Their difference agrees with the earlier meshes to 0.09 %.

**Measured rates.** From step 9 to step 16, the largest value of $e_j$ falls by the factor 0.4956 for each step. The recurrence has the same factor, 0.4956, for the eigenvalue $3/4$. Argument: at a vertex, the two other faces fill $3/4$ of the inward half-sphere, so a field that is not zero only at a vertex keeps $3/4$ of its largest value in each plain transfer. After step 16 the factor is not steady. Over the 58 steps the largest value falls from $5.5\cdot10^{-28}$ to $1.2\cdot10^{-51}$ on mesh A: a mean factor of 0.39 for each step. The reading of the next section falls faster: by 0.287 for each step on mesh A and by 0.286 on mesh B. These are near the 0.292 of the interval.

## Two readings of one field

**One limit.** Take weights $w_i$ on the nodes with the sum 1. The reading $\sum_iw_iv_i$ of a constant field is the constant. So all readings have one limit. They differ in how soon they are near it.

**The area reading** has the area of each node as its weight, $w_{ab}=4\,\omega_a\omega_b$ with the Gauss weights $\omega$. This is the mean surface potential of Ramm.

**The charge reading** has weights near the equilibrium charge. The operator of the mesh has a left eigenvector $\sigma_h$ for the eigenvalue 1: the equilibrium charge of the mesh. The reading with $\sigma_h$ is the same at each step. For weights $p$, the error of the reading is $\sum_i(p_i-\sigma_{h,i})\,e_{j,i}$, a product of two small factors. To weight a residual with the solution of the adjoint problem is a known way to get one number accurately. [Pierce and Giles (2000)](https://ora.ox.ac.uk/objects/uuid:2a0dda3c-7c48-4715-93f8-338c11a5ae19) and [Becker and Rannacher (2001)](https://doi.org/10.1017/S0962492901000010)

The weights $p$ come from a fit of the equilibrium charge on 56 320 nodes. The fit has the edge power $d^{-1/3}$ and the vertex power $r^{\alpha-1}$ in closed form, and a smooth factor. On the last interval the program integrates the power $d^{-1/3}$ in closed form. [Appendix C](#c-the-weights-of-the-charge-reading) has the formula. The weights are exact numbers on the limb grid, and the reading is an exact rational number,

$$
V_j=V_{\rm ref}+\frac{\sum_ip_i\,e_{j,i}}{\sum_ip_i},\qquad \kappa_j=\frac{1}{V_j}.
$$

<figure>
<svg viewBox="0 0 720 420" width="720" role="img" aria-label="The charge-weighted readings of both meshes fall from 1e-72 at the start to 1e-104 at step 57, by a factor 0.29 for each step. The reading of mesh B ends at the difference between the meshes, 4.2e-102. The area-weighted reading falls more slowly, from 1e-65 to 3e-84." style="max-width:100%;height:auto;font-family:inherit">
<line x1="65" y1="350.4" x2="699.2" y2="350.4" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="314.7" x2="699.2" y2="314.7" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="278.9" x2="699.2" y2="278.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="243.2" x2="699.2" y2="243.2" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="207.4" x2="699.2" y2="207.4" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="171.6" x2="699.2" y2="171.6" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="135.9" x2="699.2" y2="135.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="100.1" x2="699.2" y2="100.1" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="64.4" x2="699.2" y2="64.4" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="28.6" x2="699.2" y2="28.6" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="28.6" x2="65" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="159.7" y1="28.6" x2="159.7" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="254.3" y1="28.6" x2="254.3" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="349" y1="28.6" x2="349" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="443.6" y1="28.6" x2="443.6" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="538.3" y1="28.6" x2="538.3" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="614" y1="28.6" x2="614" y2="371.9" stroke="var(--rule)" stroke-width="1"/>
<line x1="65" y1="371.9" x2="699.2" y2="371.9" stroke="var(--ink)" stroke-width="1.6"/>
<text x="57.2" y="354.9" font-size="13" fill="var(--muted)" text-anchor="end">1e-105</text>
<text x="57.2" y="319.1" font-size="13" fill="var(--muted)" text-anchor="end">1e-100</text>
<text x="57.2" y="283.3" font-size="13" fill="var(--muted)" text-anchor="end">1e-95</text>
<text x="57.2" y="247.6" font-size="13" fill="var(--muted)" text-anchor="end">1e-90</text>
<text x="57.2" y="211.8" font-size="13" fill="var(--muted)" text-anchor="end">1e-85</text>
<text x="57.2" y="176.1" font-size="13" fill="var(--muted)" text-anchor="end">1e-80</text>
<text x="57.2" y="140.3" font-size="13" fill="var(--muted)" text-anchor="end">1e-75</text>
<text x="57.2" y="104.5" font-size="13" fill="var(--muted)" text-anchor="end">1e-70</text>
<text x="57.2" y="68.8" font-size="13" fill="var(--muted)" text-anchor="end">1e-65</text>
<text x="57.2" y="33" font-size="13" fill="var(--muted)" text-anchor="end">1e-60</text>
<text x="65" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">0</text>
<text x="159.7" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">10</text>
<text x="254.3" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">20</text>
<text x="349" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">30</text>
<text x="443.6" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">40</text>
<text x="538.3" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">50</text>
<text x="614" y="388.2" font-size="13" fill="var(--muted)" text-anchor="middle">58</text>
<text x="382.1" y="412.9" font-size="15.6" fill="var(--ink)" text-anchor="middle">Chebyshev step j</text>
<text x="10.4" y="16.3" font-size="13.7" fill="var(--muted)" text-anchor="start">difference to the last reading of mesh A</text>
<line x1="65" y1="316.8" x2="699.2" y2="316.8" stroke="var(--ink)" stroke-width="1.3" stroke-dasharray="2 4"/>
<polyline points="65,63.3 74.5,65.1 83.9,71.5 93.4,67.7 102.9,71 112.3,72.8 121.8,73.1 131.3,85.6 140.7,76.9 150.2,80.3 159.7,82.1 169.1,82.8 178.6,90.9 188.1,86.7 197.5,92.1 207,91.5 216.5,94.1 225.9,97.3 235.4,97.7 244.8,105.4 254.3,102.1 263.8,109.5 273.2,107 282.7,111.4 292.2,112.4 301.6,115.1 311.1,118.4 320.6,119.6 330,125.1 339.5,124.5 349,133.4 358.4,129.8 367.9,140.8 377.4,135.3 386.8,142.4 396.3,141.1 405.8,146.5 415.2,147.2 424.7,151.5 434.2,153.8 443.6,157.3 453.1,161.2 462.6,164.9 472,169.2 481.5,171.8 491,173.3 500.4,173.1 509.9,175.1 519.4,177.7 528.8,177.9 538.3,186.1 547.7,181.8 557.2,187.1 566.7,186.5 576.1,189 585.6,192.4 595.1,192.6 604.5,202.3 614,197" fill="none" stroke="var(--muted)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>
<polyline points="65,116.4 74.5,123.6 83.9,122 93.4,131.6 102.9,132.8 112.3,138.2 121.8,141.3 131.3,143.8 140.7,150.4 150.2,156.6 159.7,156.5 169.1,161.3 178.6,168.6 188.1,168.9 197.5,173.1 207,177.9 216.5,180.7 225.9,185.7 235.4,188.8 244.8,192.5 254.3,199.2 263.8,200 273.2,204.4 282.7,216.4 292.2,211.4 301.6,216.4 311.1,223.9 320.6,222.9 330,228.8 339.5,233.1 349,234.6 358.4,241.8 367.9,243.6 377.4,246.4 386.8,256.3 396.3,254.5 405.8,258.4 415.2,269.1 424.7,265.7 434.2,270.7 443.6,276.8 453.1,277.1 462.6,283.3 472,286.8 481.5,288.7 491,296.8 500.4,297.5 509.9,300.5 519.4,316 528.8,308.5 538.3,312.4 547.7,321.5 557.2,320.5 566.7,333.1 576.1,324 585.6,324.2 595.1,324.5 604.5,324.5 614,324.5" fill="none" stroke="var(--code-function)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>
<polyline points="140.7,150.8 150.2,156.6 159.7,156.7 169.1,161.6 178.6,169 188.1,169.1 197.5,173.4 207,178.2 216.5,181 225.9,185.9 235.4,189 244.8,192.8 254.3,199.4 263.8,200.2 273.2,204.6 282.7,216.3 292.2,211.6 301.6,216.7 311.1,224.2 320.6,223.2 330,229.1 339.5,233.4 349,234.8 358.4,242.1 367.9,243.8 377.4,246.6 386.8,256.7 396.3,254.7 405.8,258.6 415.2,269.1 424.7,265.9 434.2,270.9 443.6,277 453.1,277.4 462.6,283.5 472,287 481.5,288.9 491,297 500.4,297.7 509.9,300.7 519.4,316 528.8,308.7 538.3,312.7 547.7,320.7 557.2,320 566.7,325 576.1,330 585.6,331.4 595.1,337.1 604.5,342.2" fill="none" stroke="var(--accent)" stroke-width="2" stroke-dasharray="7 3" stroke-linejoin="round" stroke-linecap="round"/>
<rect x="61.9" y="60.3" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>area reading, step 0: 1.4e-65</title></rect>
<rect x="156.6" y="79" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>area reading, step 10: 3.3e-68</title></rect>
<rect x="251.3" y="99" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>area reading, step 20: 5.3e-71</title></rect>
<rect x="345.9" y="130.3" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>area reading, step 30: 2.2e-75</title></rect>
<rect x="440.6" y="154.3" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>area reading, step 40: 1.0e-78</title></rect>
<rect x="535.2" y="183.1" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>area reading, step 50: 9.4e-83</title></rect>
<rect x="610.9" y="193.9" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"><title>area reading, step 58: 2.9e-84</title></rect>
<circle cx="65" cy="116.4" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh B, step 0: 5.2e-73</title></circle>
<circle cx="159.7" cy="156.5" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh B, step 10: 1.3e-78</title></circle>
<circle cx="254.3" cy="199.2" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh B, step 20: 1.4e-84</title></circle>
<circle cx="349" cy="234.6" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh B, step 30: 1.6e-89</title></circle>
<circle cx="443.6" cy="276.8" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh B, step 40: 2.0e-95</title></circle>
<circle cx="538.3" cy="312.4" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh B, step 50: 2.1e-100</title></circle>
<circle cx="614" cy="324.5" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh B, step 58: 4.2e-102</title></circle>
<polygon points="140.7,146.1 145.4,150.8 140.7,155.4 136,150.8" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh A, step 8: 8.3e-78</title></polygon>
<polygon points="254.3,194.7 259,199.4 254.3,204 249.6,199.4" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh A, step 20: 1.3e-84</title></polygon>
<polygon points="349,230.2 353.7,234.8 349,239.5 344.3,234.8" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh A, step 30: 1.5e-89</title></polygon>
<polygon points="443.6,272.3 448.3,277 443.6,281.7 438.9,277" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh A, step 40: 1.8e-95</title></polygon>
<polygon points="538.3,308 543,312.7 538.3,317.4 533.6,312.7" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh A, step 50: 1.9e-100</title></polygon>
<polygon points="604.5,337.5 609.2,342.2 604.5,346.8 599.9,342.2" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"><title>charge reading, mesh A, step 57: 1.4e-104</title></polygon>
<text x="74.5" y="310.3" font-size="13" fill="var(--ink)" text-anchor="start">half a unit of place 100</text>
<text x="623.1" y="201.4" font-size="13" fill="var(--ink)" text-anchor="start">2.9e-84</text>
<text x="623.1" y="325.8" font-size="13" fill="var(--ink)" text-anchor="start">4.2e-102</text>
<text x="616.2" y="351.3" font-size="13" fill="var(--ink)" text-anchor="start">1.4e-104</text>
<line x1="438.5" y1="42.9" x2="464.5" y2="42.9" stroke="var(--muted)" stroke-width="2" stroke-linecap="round"/>
<rect x="448.4" y="39.8" width="6.1" height="6.1" fill="var(--muted)" stroke="var(--paper)" stroke-width="2"></rect>
<text x="471" y="47.3" font-size="13" fill="var(--ink)" text-anchor="start">area reading, both meshes</text>
<line x1="438.5" y1="62.4" x2="464.5" y2="62.4" stroke="var(--code-function)" stroke-width="2" stroke-linecap="round"/>
<circle cx="451.5" cy="62.4" r="3.6" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"></circle>
<text x="471" y="66.8" font-size="13" fill="var(--ink)" text-anchor="start">charge reading, mesh B</text>
<line x1="438.5" y1="81.9" x2="464.5" y2="81.9" stroke="var(--accent)" stroke-width="2" stroke-dasharray="7 3" stroke-linecap="round"/>
<polygon points="451.5,77.2 456.2,81.9 451.5,86.6 446.8,81.9" fill="var(--accent)" stroke="var(--paper)" stroke-width="2"></polygon>
<text x="471" y="86.3" font-size="13" fill="var(--ink)" text-anchor="start">charge reading, mesh A</text>
</svg>
<figcaption>The difference of each reading from the last charge reading of mesh A (step 58), for the steps 0 to 58. Red dashed line with diamonds: charge reading of mesh A (192 nodes, 120 intervals), recorded from step 8; its last point is step 57, where the difference is 1.4·10<sup>−104</sup>. Blue line with circles: charge reading of mesh B (189 nodes, 119 intervals); it ends at the difference between the two meshes, 4.2·10<sup>−102</sup>. Grey line with squares: area reading; the two meshes agree to the width of the line. Dotted: half a unit of place 100.</figcaption>
</figure>

At step 0 of mesh B the charge reading has the error $5.2\cdot10^{-73}$ and the area reading $1.4\cdot10^{-65}$. The area reading falls by 0.44 for each step. At step 58 it has the error $2.9\cdot10^{-84}$: 83 correct places. The charge reading has 100.

### Two readings as a test

The two readings have other weights and other parts of the program. They must go to one limit, so their difference is a test of both.

- The area reading minus the charge reading falls with the steps: $2.3\cdot10^{-78}$ at step 40, $1.6\cdot10^{-82}$ at step 52 and $-6.6\cdot10^{-84}$ at step 58, in the voltage.
- In its large patches, the saved field of step 58 has the value of the area reading to $5\cdot10^{-84}$.
- I computed the charge readings of steps 57 and 58 of both meshes a second time, from the saved fields. They are equal to the records in all digits.

**The reference voltage.** Both readings add $V_{\rm ref}$ to a mean of the centered field, so $V_{\rm ref}$ must be the same exact number in each program. One integer, the numerator of $V_{\rm ref}$ on the grid $2^{-300}$, defines it for the solver and for both readings. The charge reading makes its exact fraction from this integer. It does not convert a floating-point number: $V_{\rm ref}$ has 301 significant bits, more than the 256 bits of the floating-point numbers of that program.

The area reading is a permanent test in the program that makes the numbers of this post.
## How the parts work together

No part of the method is new by itself. The result comes from the way the analysis and the program fit.

| Fact of the analysis | Use in the program | Measured effect |
|:---|:---|:---|
| $P1=1$, and means over $\sigma$ stay | iterate a field, read a mean | no linear system |
| spectrum in $[0,\,0.70]$ | Chebyshev recurrence | 0.29 for each step, not 0.70 |
| $r^{-3}$ is an integral of Gaussians | 75 scales for each factor 4 | error $1.1\cdot10^{-113}$ |
| a Gaussian factors in the coordinates | tables in one dimension | no quadrature of the kernel |
| mesh ratio 4 and step $\ln4/75$ | one set of tables | 27 190 tables for all depths |
| small intervals see a smooth Gaussian | region with 96 numbers | no table for deep intervals |
| a full Gaussian is a heat series | derivative matrices | no table for far intervals |
| density $d^{-1/3}$, potential $r^{\alpha}$ | graded mesh, charge weights | error $3^{-k}$; reading 20 places ahead |
| limb products stay below $2^{53}$ | DGEMM on limb matrices | exact products at BLAS speed |
| the field goes to a constant | centered field | a step in 173 s, not 245 s |
| means over $\sigma_h$ do not see $PH_0-H_0$ | warm start | start at $10^{-28}$, not 0.24 |
| two error terms with two laws | two parities, two depths | model gives the difference to 0.13 % |

Three facts work in more than one place. The ratio 4 is the mesh ratio, the ratio of the blocks, and the reason for one set of tables. The constant field is the fixed point of the transfer, the test of the kernel sum at full size, and the reason why the centered field gets cheap. And the equilibrium charge is the cause of the mesh, the weight of the reading, and the measure that makes the warm start exact.

## The four-value rule

The last places have no better value to compare with. A rule on the readings of two meshes makes the decision.

**The rule.** At step $j$ take four charge readings: $\kappa_A(j-1)$ and $\kappa_A(j)$ of mesh A, and $\kappa_B(j-1)$ and $\kappa_B(j)$ of mesh B. Round each to 100 decimal places, to the nearest value, with a tie to the even digit. Step $j$ qualifies when the four strings are equal. The result is the string of the first qualifying step, on the condition that each later step qualifies with the same string. The arithmetic of the rule is exact. The record has each voltage as a binary number of 2048 bits. The program takes the exact reciprocal and rounds this rational number.

The rule tests two things. Two readings of one mesh agree: the iteration is at rest. Two meshes agree: the error of the mesh is below the rounding.

**The decision.** Step 52 is the first that qualifies. The steps 53 to 58 give the same string. The four readings of step 58 are also equal in their first 100 digits before rounding.

| Reading | Places 91 to 100 | Places 101 to 112 |
|:---|:---|:---|
| mesh A, step 57 | 52104 98997 | 220 970 966 542 |
| mesh A, step 58 | 52104 98997 | 220 826 728 003 |
| mesh B, step 57 | 52104 98997 | 178 944 670 543 |
| mesh B, step 58 | 52104 98997 | 178 789 835 731 |

**Three distances.**

- The two meshes differ by $4.204\cdot10^{-102}$ at step 58. From step 54 on, this difference stays between $4.20\cdot10^{-102}$ and $4.26\cdot10^{-102}$.
- The last step changed the reading by $-1.44\cdot10^{-104}$ on mesh A and by $-1.55\cdot10^{-104}$ on mesh B.
- The reading of mesh A is $2.79\cdot10^{-101}$ below the nearest rounding limit. This is 6.6 times the difference between the meshes and 1 935 times the last change.

**Fewer places.** The same rule for fewer places gives a result earlier.

| Places | 80 | 85 | 90 | 95 | 98 | 99 | 100 |
|:---|---:|---:|---:|---:|---:|---:|---:|
| First qualifying step | 15 | 24 | 35 | 43 | 49 | 51 | 52 |

Twenty more places cost 37 more steps: 1.85 steps for each place. The factor 0.287 for each step gives the same number.

**The common parent field.** Both meshes start from one parent field, so their readings move together. The difference between the meshes thus says little about the error of the iteration. The changes from step to step say it. Estimate: if each later change is 0.287 times the change before it, all later changes of mesh A add up to $5.8\cdot10^{-105}$.

**The estimated error.** The 100-place value is the reading of mesh A, rounded. Its estimated error has four parts.

| Part | Size |
|:---|---:|
| rounding of the reading of mesh A to 100 places | $2.21\cdot10^{-101}$ |
| mesh: the full difference between mesh A and mesh B | $4.2\cdot10^{-102}$ |
| iteration: all later changes of mesh A | $5.8\cdot10^{-105}$ |
| terms that are equal in both meshes: the largest test | $2.1\cdot10^{-115}$ |
| sum | $2.63\cdot10^{-101}$ |

I give the estimated error as $3\cdot10^{-101}$:

$$
|\kappa-\kappa_{100}|\lesssim3\cdot10^{-101}.
$$

Here $\kappa_{100}$ is the 100-place value. The rounding is known exactly: the reading of mesh A is $2.21\cdot10^{-101}$ above $\kappa_{100}$. The mesh part takes the full difference between the two meshes as the error of the finer mesh. The error model gives less for mesh A, $3.2\cdot10^{-103}$. Without the rounding, the reading of mesh A has the estimated error $4\cdot10^{-102}$; its places 101 and 102 are 22. The estimate is below half a unit of place 100, which is $5\cdot10^{-101}$. It is an estimate of the same kind as the stated errors of the earlier values: it comes from the agreement of two meshes and from tests, and it is not a proved bound.

**What the rule does not test.** The rule compares two meshes. It does not see an error that is equal in both. The next section lists the terms that are equal in both meshes.

## What supports which digits

The places do not all have the same support. The table gives the best support for each range of places. The difference is the earlier value minus the 100-place value.

| Places | Support | Difference |
|:---|:---|---:|
| 1 to 14 | Helsing and Perfekt (2013) | $2.0\cdot10^{-15}$ |
| 1 to 56 | mutual energy of two charges | $-3.8\cdot10^{-57}$ |
| 1 to 60 | first post, three meshes | $-4.6\cdot10^{-61}$ |
| 1 to 72 | meshes with $k=131$ and $132$ | $1.1\cdot10^{-73}$ |
| 73 to 77 | extrapolation of three meshes | $2.2\cdot10^{-78}$ |
| 78 and 79 | earlier meshes and the model | $2.7\cdot10^{-80}$ |
| 80 to 100 | mesh A and mesh B | |

**Another method.** Helsing and Perfekt solved an integral equation for the charge with a program of their own. All 14 places of their value agree with this post.

**Another formula.** Reflect the potential outside the cube in each face. The reflection continues it into the cube, up to the 12 triangles that join the edges to the centre. So a charge on these triangles has the same potential outside the cube as the equilibrium charge on the surface. Take a trial charge $\mu$ on the surface and a trial charge $\tau$ on the triangles, each of total 1. Their mutual energy is

$$
I(\mu,\tau)=\int\!\!\int\frac{d\mu(x)\,d\tau(y)}{|x-y|} .
$$

The two equilibrium charges have the potential $V$ at each point of the surface, and the surface charge has it at each point of the cube. Thus $I(\mu,\tau)-V$ is the mutual energy of the two errors: the errors multiply. This gives no bound, because the sign and the size of the product are not known in advance. A calculation with 56 320 nodes on the surface gave a value that is $3.8\cdot10^{-57}$ below the 100-place value. It has a mesh and a program of its own, in Python and CUDA. Its surface charge is the fit that gives the weights of the charge reading.

**The same method in another program.** The first post has Ramm’s iteration on a graphics card, with the Ozaki scheme II on 8-bit integers, tables of its own and the area reading. Its three finest meshes gave 60 places. A later form of that program, with a charge reading of its own, ran the 15 earlier meshes from $(52,36)$ to $(132,94)$. The four-value rule on the meshes with $k=131$ and $k=132$ gave 72 places. All 72 places agree with this post.

**Extrapolation.** Subtract the second term of the error model from three meshes of one parity. Three equations then give the limit and two coefficients of the first term. The odd meshes with $k=119$, 129 and 131 gave a value that is $2.2\cdot10^{-78}$ above the 100-place value. The even meshes with $k=128$, 130 and 132 gave a value that is $3.9\cdot10^{-79}$ above it. Both values depend on the model.

**The line of the model.** The earlier meshes are from another program with a reading of its own. For its even meshes from $k=122$ to $k=130$, the coefficient $a$ of the error model lies on a line in $k$. With the 100-place value as the limit, the mesh with $k=132$ is on this line to $2.7\cdot10^{-80}$ in $\kappa$. This supports the places 78 and 79, again with the model.

**Places 80 to 100** have only the two meshes of this post. They have one method, one kernel sum and one parent field, in two programs with different arithmetic. The terms that are equal in both meshes need tests of their own.

| Term that is equal in both meshes | Test | Result |
|:---|:---|---:|
| kernel sum | 1200-bit arithmetic | $1.1\cdot10^{-113}$ |
| transfer of the field 1 | all nodes, mesh A | $2.11\cdot10^{-115}$ |
| transfer of the field 1 | all nodes, mesh B | $2.13\cdot10^{-115}$ |
| setting $D=105$ against $D=115$ | mesh $(6,6)$ | $2.8\cdot10^{-115}$ |
| hierarchy against direct sum | mesh $(6,6)$ | $1.3\cdot10^{-118}$ |
| last bit of a field value | by design | $3.7\cdot10^{-127}$ |
| reference voltage | area reading, step 58 | $2.9\cdot10^{-84}$ |

Two terms need a comment.

- **The reference voltage** is one integer, and the solver and the reading take it from one definition. The test is a second reading with other weights and another part of the program. The area reading and the charge reading differ by $2.9\cdot10^{-84}$ at step 58, and this difference falls with the steps. So this test reaches place 83. It does not reach place 100.
- **The parent field** and **the weights of the charge reading** do not change the limit of a mesh. The start field is $g+PH_0-H_0$, and the mean of $PH_0-H_0$ over the equilibrium charge of the mesh is zero for each $H_0$. Each set of weights with the sum 1 reads the constant correctly. These are properties of the method. They are not tests of the program.

<figure>
<svg viewBox="0 0 720 314.6" width="720" role="img" aria-label="Sizes of the error terms on one logarithmic axis: half a unit of place 100; the distance to the rounding limit 2.8e-101; the mesh difference 4.2e-102; the model error of mesh A 3.2e-103; the last change 1.4e-104; and the kernel and arithmetic terms from 1e-113 to 4e-127." style="max-width:100%;height:auto;font-family:inherit">
<line x1="264.9" y1="29.9" x2="264.9" y2="266.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="379.2" y1="29.9" x2="379.2" y2="266.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="493.5" y1="29.9" x2="493.5" y2="266.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="607.8" y1="29.9" x2="607.8" y2="266.5" stroke="var(--rule)" stroke-width="1"/>
<line x1="253.5" y1="266.5" x2="699.2" y2="266.5" stroke="var(--ink)" stroke-width="1.6"/>
<text x="264.9" y="282.8" font-size="13" fill="var(--muted)" text-anchor="middle">1e-130</text>
<text x="379.2" y="282.8" font-size="13" fill="var(--muted)" text-anchor="middle">1e-120</text>
<text x="493.5" y="282.8" font-size="13" fill="var(--muted)" text-anchor="middle">1e-110</text>
<text x="607.8" y="282.8" font-size="13" fill="var(--muted)" text-anchor="middle">1e-100</text>
<text x="476.4" y="307.5" font-size="15.6" fill="var(--ink)" text-anchor="middle">size of the term</text>
<line x1="604.3" y1="29.9" x2="604.3" y2="266.5" stroke="var(--ink)" stroke-width="1.3" stroke-dasharray="2 4"/>
<text x="604.3" y="20.8" font-size="13" fill="var(--ink)" text-anchor="middle">half a unit of place 100</text>
<line x1="253.5" y1="46.8" x2="699.2" y2="46.8" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="51.2" font-size="13" fill="var(--ink)" text-anchor="end">distance to the next rounding limit</text>
<circle cx="601.4" cy="46.8" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>distance to the next rounding limit: 2.8e-101</title></circle>
<text x="589.7" y="41.6" font-size="13" fill="var(--muted)" text-anchor="end">2.8e-101</text>
<line x1="253.5" y1="75.4" x2="699.2" y2="75.4" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="79.8" font-size="13" fill="var(--ink)" text-anchor="end">difference between the two meshes</text>
<circle cx="592" cy="75.4" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>difference between the two meshes: 4.2e-102</title></circle>
<text x="580.3" y="70.2" font-size="13" fill="var(--muted)" text-anchor="end">4.2e-102</text>
<line x1="253.5" y1="104" x2="699.2" y2="104" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="108.4" font-size="13" fill="var(--ink)" text-anchor="end">error of mesh A, by the error model</text>
<polygon points="579.3,98.5 584.7,104 579.3,109.5 573.8,104" fill="var(--paper)" stroke="var(--code-function)" stroke-width="1.8"><title>error of mesh A, by the error model: 3.2e-103</title></polygon>
<text x="567.6" y="98.8" font-size="13" fill="var(--muted)" text-anchor="end">3.2e-103</text>
<line x1="253.5" y1="132.6" x2="699.2" y2="132.6" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="137" font-size="13" fill="var(--ink)" text-anchor="end">last change of a reading in one step</text>
<circle cx="563.9" cy="132.6" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>last change of a reading in one step: 1.4e-104</title></circle>
<text x="552.2" y="127.4" font-size="13" fill="var(--muted)" text-anchor="end">1.4e-104</text>
<line x1="253.5" y1="161.2" x2="699.2" y2="161.2" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="165.6" font-size="13" fill="var(--ink)" text-anchor="end">sum of Gaussians, relative error</text>
<circle cx="459.6" cy="161.2" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>sum of Gaussians, relative error: 1.1e-113</title></circle>
<text x="471.3" y="156" font-size="13" fill="var(--muted)" text-anchor="start">1.1e-113</text>
<line x1="253.5" y1="189.8" x2="699.2" y2="189.8" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="194.2" font-size="13" fill="var(--ink)" text-anchor="end">transfer of a constant field, mesh B</text>
<circle cx="440.1" cy="189.8" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>transfer of a constant field, mesh B: 2.1e-115</title></circle>
<text x="451.8" y="184.6" font-size="13" fill="var(--muted)" text-anchor="start">2.1e-115</text>
<line x1="253.5" y1="218.4" x2="699.2" y2="218.4" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="222.8" font-size="13" fill="var(--ink)" text-anchor="end">hierarchy against direct sum</text>
<circle cx="403.4" cy="218.4" r="4.2" fill="var(--code-function)" stroke="var(--paper)" stroke-width="2"><title>hierarchy against direct sum: 1.3e-118</title></circle>
<text x="415.1" y="213.2" font-size="13" fill="var(--muted)" text-anchor="start">1.3e-118</text>
<line x1="253.5" y1="247" x2="699.2" y2="247" stroke="var(--rule)" stroke-width="1"/>
<text x="243.1" y="251.4" font-size="13" fill="var(--ink)" text-anchor="end">last bit of a stored field value</text>
<circle cx="305.7" cy="247" r="4.2" fill="var(--paper)" stroke="var(--code-function)" stroke-width="1.8"><title>last bit of a stored field value: 3.7e-127</title></circle>
<text x="317.4" y="241.8" font-size="13" fill="var(--muted)" text-anchor="start">3.7e-127</text>
</svg>
<figcaption>Sizes on one logarithmic axis. Dotted line: half a unit of place 100. Filled circles: measured values of this post. Open diamond: the error of mesh A by the error model, which is a model. Open circle: the last bit of a field value, a value of the design. The last four rows are terms that are equal in both meshes. They are below 10<sup>−112</sup>, more than 12 orders below the dotted line.</figcaption>
</figure>

**What the model adds.** The error model gives $-3.2\cdot10^{-103}$ for the error of mesh A and $-4.5\cdot10^{-102}$ for mesh B. With these two numbers, both meshes give the same continuation of the 100 places: the digits 224. I do not claim these digits.

**Limits.** No error bound is proved. The error model is a model: it was tested on the earlier meshes and on one difference of the new meshes. Places 80 to 100 rest on one method. The second program tests the arithmetic and the tables of the first one, and not the method. I did not run a mesh with another ratio, the setting $D=115$ at full size, or a cold start at full size. A second program with another method would be the best test.

## The field

The reading is one number. The field shows where the iteration still works.

<figure>
<svg viewBox="0 0 720 392" width="720" role="img" aria-label="Left: the potential of a uniform charge on one face minus the final voltage; it is 0.11 above at the face centre and 0.24 below at the vertices. Right: the field of step 58 on one quarter of a face with all patches at equal size; its distance to the mean is 1e-83 in the large patches and rises to 3e-53 in the patch at the vertex of the cube." style="max-width:100%;height:auto;font-family:inherit">
<image href="start_face.png" x="40" y="22" width="280" height="280"/>
<image href="field58.png" x="400" y="22" width="280" height="280" style="image-rendering:pixelated"/>
<image href="start_face_scale.png" x="40" y="312" width="280" height="9" preserveAspectRatio="none"/>
<image href="field58_scale.png" x="400" y="312" width="280" height="9" preserveAspectRatio="none"/>
<rect x="40" y="22" width="280" height="280" fill="none" stroke="var(--muted)" stroke-width="1"/>
<rect x="400" y="22" width="280" height="280" fill="none" stroke="var(--muted)" stroke-width="1"/>
<text x="71.1" y="335.3" font-size="13" fill="var(--muted)" text-anchor="middle">−0.2</text>
<text x="148.9" y="335.3" font-size="13" fill="var(--muted)" text-anchor="middle">−0.1</text>
<text x="226.7" y="335.3" font-size="13" fill="var(--muted)" text-anchor="middle">0</text>
<text x="304.4" y="335.3" font-size="13" fill="var(--muted)" text-anchor="middle">0.1</text>
<text x="435" y="335.3" font-size="13" fill="var(--muted)" text-anchor="middle">1e-80</text>
<text x="522.5" y="335.3" font-size="13" fill="var(--muted)" text-anchor="middle">1e-70</text>
<text x="610" y="335.3" font-size="13" fill="var(--muted)" text-anchor="middle">1e-60</text>
<text x="678.8" y="15.5" font-size="12" fill="var(--muted)" text-anchor="middle">0</text>
<text x="686.5" y="305.3" font-size="12" fill="var(--muted)" text-anchor="start">0</text>
<text x="585.5" y="15.5" font-size="12" fill="var(--muted)" text-anchor="middle">40</text>
<text x="686.5" y="211.9" font-size="12" fill="var(--muted)" text-anchor="start">40</text>
<text x="492.2" y="15.5" font-size="12" fill="var(--muted)" text-anchor="middle">80</text>
<text x="686.5" y="118.6" font-size="12" fill="var(--muted)" text-anchor="start">80</text>
<text x="401.2" y="15.5" font-size="12" fill="var(--muted)" text-anchor="middle">119</text>
<text x="686.5" y="27.6" font-size="12" fill="var(--muted)" text-anchor="start">119</text>
<text x="180" y="358.7" font-size="15" fill="var(--ink)" text-anchor="middle">start potential g minus the final voltage V</text>
<text x="180" y="375.6" font-size="13" fill="var(--muted)" text-anchor="middle">the full face, true geometry</text>
<text x="540" y="358.7" font-size="15" fill="var(--ink)" text-anchor="middle">field of step 58: distance to its mean</text>
<text x="540" y="375.6" font-size="13" fill="var(--muted)" text-anchor="middle">one quarter, all patches at equal size; numbers: depth</text>
</svg>
<figcaption>Left: the start potential g minus the final voltage V on one full face, at true scale. Red: above V. Blue: below V. The values go from +0.114 at the centre to −0.236 at a vertex. Right: the field of step 58 on one quarter of a face of mesh A. Each small square is one patch, and all patches are drawn at equal size; the numbers give the depth, and the vertex of the cube is at the top left. The colour is the distance of the mean of the patch from the charge-weighted mean of the field, on a logarithmic scale from 10<sup>−84</sup> (light) to 10<sup>−52</sup> (dark). Thin light lines: the distance changes its sign.</figcaption>
</figure>

**The start.** The potential $g$ of the uniform charge is too high at the centre of a face, by 0.114, and too low at a vertex, by 0.236. At the middle of an edge it is too low by 0.045. The uniform charge has too little charge at the edges.

**After 58 steps.** In the patch at the centre of the face, the mean of the field is $1.1\cdot10^{-83}$ from the charge reading. Toward the vertex the distance grows. It is $3.4\cdot10^{-53}$ in the patch at the vertex. So the field is not constant to 100 places. The reading is.

The reason is in the weights. The patch at the centre has 41 % of the charge of the quarter face. The patch at the vertex has $6.0\cdot10^{-105}$ of it. The error of the charge reading is a sum of products: the distance of the field from its limit times the error of the weight. Both factors are small at the centre. Near the vertex the weight is small.

The area reading has the same field and other weights. Its weights are not near the charge, and it has 83 places at step 58.

## Time and memory

The machine is an Intel Core i9-13900K with 8 performance cores, 16 efficiency cores and 64 GB of memory, with Windows 11 and Julia 1.13.4. The matrix products run in OpenBLAS, the BLAS library that Julia has. [Intel, Core i9-13900K](https://www.intel.com/content/www/us/en/products/sku/230496/intel-core-i913900k-processor-36m-cache-up-to-5-80-ghz/specifications.html), [Bezanson, Edelman, Karpinski and Shah (2017)](https://arxiv.org/abs/1411.1607) and [OpenBLAS](https://github.com/OpenMathLib/OpenBLAS)

| Stage | Mesh A | Mesh B |
|:---|---:|---:|
| tables, one time for each $k$ | 4 711 s | 8 973 s |
| parent field to the new nodes | 746 s | 52 s |
| first transfer | 578 s | 351 s |
| start potential $g$ | 5 193 s | 5 431 s |
| weights of the charge reading | 651 s | 937 s |
| steps 1 to 58 | 20 047 s | 11 958 s |
| one step, steps 54 to 58 | 178 to 195 s | 169 to 176 s |

From the start of the first table job to the reading of step 57 of mesh B, the run took 13 hours and 49 minutes. At that time the rule held for the steps 52 to 57. Step 58 of both meshes and the last tests ended 29 minutes later. Some stages of the two meshes ran at the same time. The largest use of memory was 57.5 GiB.

The steps of mesh A took 5.6 hours and those of mesh B 3.3 hours. The cause is not the mesh. I tuned the solver while mesh A ran, and mesh B ran all its steps in the final form. Three measures made the difference.

| State of the solver, mesh A | One step |
|:---|---:|
| first form | 335 to 390 s |
| measure 1 | 280 s, later 420 to 480 s |
| measures 1 and 2 | 294 to 304 s |
| measures 1 to 3 | 178 to 181 s |

1. **Fields in mapped files.** A field stays in its file, and the program maps the file into memory. A patch that is not needed soon leaves the working set, a transfer works on 12 blocks at a time, and the result goes directly into the field file. The private memory is then 28 to 34 GB. In the first form it was 52 to 56 GB, and Windows moved 20 GB to the page file and back in each step. [Microsoft, VirtualUnlock](https://learn.microsoft.com/en-us/windows/win32/api/memoryapi/nf-memoryapi-virtualunlock) and [PrefetchVirtualMemory](https://learn.microsoft.com/en-us/windows/win32/api/memoryapi/nf-memoryapi-prefetchvirtualmemory)
2. **A pool of buffers.** A new large array comes from the system as new pages, and the system gave 1.2 to 1.5 million pages for each second, for all threads together. When no free pages were left, a step took 420 to 480 s. A pool keeps the buffers of the limb arrays and gives them out again.
3. **All cores.** A process without a window got the 16 efficiency cores only, and the 8 performance cores did no work. One call, `SetProcessInformation` with the power throttling of the process switched off, made the system use all cores. A step fell from about 300 s to about 180 s. This is a measurement on this machine. Microsoft documents that the system chooses the quality of service of a process that does not set it, and Intel documents that Windows can place background threads on the efficiency cores. [Microsoft, SetProcessInformation](https://learn.microsoft.com/en-us/windows/win32/api/processthreadsapi/nf-processthreadsapi-setprocessinformation), [Microsoft, Quality of Service](https://learn.microsoft.com/en-us/windows/win32/procthread/quality-of-service) and [Intel (2021), §4.5](https://cdrdv2-public.intel.com/685869/optimizing%20_software_for_performance_hybrid_architecture.pdf)

Measure 3 came 9 hours and 45 minutes after the start. All work before that time ran on the efficiency cores: the tables and the start potential of both meshes, the tests, and mesh A to step 53. Mesh B ran its steps on all cores.

Each measure changes memory or scheduling, not arithmetic. Three tests on full fields confirm it. Step 23 of mesh A, computed again with measure 1, gave the same field file, bit for bit. Step 42 of mesh A, computed again with the pool, gave the same two readings in all digits. Step 58 of mesh B, with the pool and without it, gave two field files with the same SHA-256 digest.

**The state on disk.** A mesh has three field files: $e_j$, $e_{j-1}$ and the file for the next field. A small state file names their roles and changes only after a finished step. So the run can stop at any time and start again without a change in one bit. One mesh needs 61 GB of disk: 13.4 GB of tables, 38.5 GB of fields, 6.4 GB of weights and the parent field of 2.6 GB.

## A second run on a graphics card

A second program makes all stages on one graphics card: the tables, the weights of the charge reading, the lift of the parent field, the start potential, the transfers and the readings. The method, the two meshes, the kernel sum and the parent field are the same. The arithmetic, the tables and the order of the work are new. So the second program is a test of the first one, and it is faster.

**Exact products.** A number is an integer on a binary grid, in 32-bit limbs. For a matrix product, each integer is cut in words of 160 bits. Each word is reduced modulo 48 integers of at most 256 that have no common factor in pairs. This is the Ozaki scheme II. The product of the 48 integers is $2^{337}$. The card multiplies the residue matrices as 8-bit integers with 32-bit sums, one product for each modulus, and one such product has all pairs of words of its two factors. The Chinese remainder theorem then gives each sum as an exact integer. Several matrix products add in residue form before one reconstruction. [Ozaki, Uchino and Imamura (2025)](https://arxiv.org/abs/2504.08009)

**Precision from the size of the field.** After the start, the centered field is below $2^{-90}$. The steps keep the field on the grid $2^{-396}$ and the tables on the grid $2^{-316}$, each in two words. The error of one product is the error of the tables times the size of the field: about $2^{-390}$ at step 1, and smaller in each later step. Only the first transfer has a field of size 1. It uses three words and tables on the grid $2^{-448}$.

**Functions.** One thread of the card computes one value with multi-limb integers. The moments of the tables use the Gauss rule of the first program in fixed point with 512 fraction bits. The start potential uses numbers with a 480-bit mantissa, and the weights use 320 bits.

**Order of the work.** The operator is the same hierarchy of blocks. The units near the edge are done first for all blocks, because one table serves all blocks. Then the blocks follow in order, and each strip of the result is combined with the two earlier fields as soon as it is complete. The card has 16 GB. The two fields of 10.6 GB each stay in the memory of the host and pass through the card in strips.

**Tests against the first program.**

| Test | Largest difference |
|:---|:---|
| tables of mesh (8, 14), all 3 918 | $1.4\cdot10^{-135}$ (the grid) |
| one transfer, three small meshes | $1.1$ to $2.1\cdot10^{-118}$ |
| largest $\lvert P1-1\rvert$ on mesh A, second program | $2.1058\cdot10^{-115}$ |
| largest $\lvert P1-1\rvert$ on mesh A, first program | $2.1067\cdot10^{-115}$ |
| start potential, 500 094 values | 0 on the grid $2^{-416}$ |
| weights, 11 059 200 values | 0, equal in all bits |
| area reading, each step | $2.8\cdot10^{-117}$ |
| charge reading, each step | $2.9\cdot10^{-117}$ |

The three small meshes are (8, 14), (6, 12) and (5, 9). The start potential was compared on mesh B and the weights on mesh A. The readings were compared with the records of the first program at each step that has a record: steps 0 to 58 of both meshes for the area reading, and steps 8 to 58 of mesh A and 0 to 58 of mesh B for the charge reading.

**Result.** The readings of the second program give the same decision: the first qualifying step is 52, and each later step to step 58 qualifies with the same string. The 100 places are the same. The difference of the two meshes at step 58 is $4.2037\cdot10^{-102}$, as in the first program.

**Time.** The card is an NVIDIA GeForce RTX 4080 with 16 GB. The two meshes ran one after the other and took 2 hours and 19 minutes together. The first program needed 13 hours and 49 minutes.

| Stage | Mesh A | Mesh B |
|:---|---:|---:|
| rules and small tables (processor) | 15.2 s | 15.1 s |
| tables of the kernel | 70.9 s | 68.7 s |
| tables in sets for the products | 22.6 s | 24.0 s |
| weights of the charge reading | 20.3 s | 18.5 s |
| parent field, read and lifted | 38.7 s | 36.6 s |
| first transfer and start potential | 118.8 s | 118.2 s |
| steps 1 to 58 | 3970.5 s | 3824.0 s |
| one step | 68.3 s | 65.8 s |
| all | 71.0 min | 68.4 min |

**What the second program does not test.** Both programs use the same method, meshes, kernel sum, parent field and weights. An error that is common to these is not seen. The estimated error does not change.

## How to reproduce the result

The package [cube100-programs.zip](cube100-programs.zip) has the programs, the records of the run and the logs in one folder. Each command below runs in that folder. The programs are plain Julia 1.13 with its standard library. They ran on Windows 11. I did not run them on another system.

**1. The decision from the records.** This takes seconds. It reads the two records of the charge readings and prints the table of the rule.

```
julia fourvalue.jl readout_charge_192_120.txt readout_charge_189_119.txt 100
```

**2. The numbers of this post from the records.** The first program makes the comparisons with earlier values, the rates and the error model. The second makes the small numbers of the text.

```
julia -t 8 numbers.jl
julia -t 8 derived.jl
```

**3. All stages on a small mesh.** A mesh with 8 nodes for each interval and 6 intervals, the setting $D=30$ and a cold start takes one minute. After 12 steps the charge reading starts with $0.660\,678\,131\,7$. Its first 7 places are correct.

```
CUBE_COLD=1 julia -t 4 run_mesh.jl 8 6 30 24 8 6 12 quick
julia -t 4 charge_readout.jl 8 6 quick quick
```

**4. Tests of the parts.** The limb arithmetic, the tables, the hierarchy against the direct sum, the setting $D$, and a cold start on the mesh $(52,36)$ that gives 33 places.

```
julia test_fx.jl
julia -t 8 test_tables.jl
julia -t 28 test_hier.jl 6 6 105
julia -t 28 test_dsens.jl 6 6 105 115
julia -t 28 test_solve.jl 52 36 38 80 48
```

On the efficiency cores, the third line took 18 minutes and the last 47 minutes. The fourth line took 7 minutes.

**5. One mesh at full size.** The lines are for mesh A. Mesh B has `189` and `119` in place of the first `192` and `120` of each line. The arguments of the solver are $k$, $L$, $D$, the 96 numbers of a region, the mesh that sets the cut radius, the number of steps and the work folder.

```
julia -t 28 build_tables.jl 192 105 96 14 192 120
julia -t 28 charge_readout.jl 192 120 build none
CUBE_POOL_GB=20 julia -t 28 --heap-size-hint=20G run_mesh.jl 192 120 105 96 192 120 58 m192
julia -t 28 charge_readout.jl 192 120 m192 m192 58
```

The first line makes the tables and the second the weights. The third is the solver. Start the fourth line when the solver has written its step 0. It runs beside the solver, reads each new field and writes one line for each step. The rule needs the readings of the last two steps, so the fourth line must run before the solver ends. The solver can stop and start again with the same line.

**6. The second program.** It needs a graphics card with 16 GB, 64 GB of memory and the package CUDA.jl. One line makes all stages of one mesh and writes both readings of each step. The last line compares the readings with the records of the first program.

```
julia -t 16 --heap-size-hint=30G grun.jl 192 120 58 g192
julia -t 16 --heap-size-hint=30G grun.jl 189 119 58 g189
julia gsummary.jl g192 g189
```

The tests of its parts are `test_gmat.jl` (exact products), `test_gapply.jl` (one transfer against the first program), `test_gjmat.jl`, `test_gstart.jl` and `test_gweights.jl`.

**The parent field.** The warm start needs the file of the parent field, `trial128.sym`, 2.6 GB, in the folder of the programs. It is not in the package. Without it, set `CUBE_COLD=1`. The cold start goes to the same limit with more steps. I did not run it at full size. Estimate: at the factor 0.287 for each step, a fall of the error from $10^{-2}$ to $10^{-104}$ needs 189 steps. The first steps are also slower than the last, because the field is not small.

**Inputs that are results.** The run uses two earlier results. The reference voltage is the reciprocal of the 72-place value, rounded to the grid $2^{-300}$. It sets the zero of the centered field and does not change the limit. The fit of the charge gives the weights of the reading. It sets the speed of the reading and does not change the limit. Both are in the package.

**What to change for more places.** The four numbers of a design are $k$, $L$, $D$ and the number of limbs. The model gives the first two: $3^{-k}(k+\tfrac12)^{-4.29}$ for the nodes and $\eta^{4/3}$ for the depth. Appendix B gives the scales for each $D$. The number of limbs is in `fx.jl`. The cost of a transfer grows with the square of the number of nodes on a half-edge and with the number of limbs.

## To do

The text, the figures, the numbers, the paper and the package are made. The package was tested from an unpacked copy. The record at Zenodo is published. One part is open.

1. **Two values of the history.** The values of Bontzios, Dimopoulos and Hatzopoulos (2011) and of Yu, Zhai, Zhuang and Chen (2013) for the cube are not read: I found no open copy of the two papers.

## Appendices

### A. The start potential

The potential of a unit charge density on a rectangle with the sides $a$ and $b$, at the height $h$ above one of its corners, is

$$
\small
\begin{aligned}
F(h,a,b)&=a\,\operatorname{arsinh}\frac{b}{\sqrt{h^2+a^2}}\\[4pt]
&\quad+b\,\operatorname{arsinh}\frac{a}{\sqrt{h^2+b^2}}\\[4pt]
&\quad-h\arctan\frac{ab}{h\sqrt{h^2+a^2+b^2}} .
\end{aligned}
$$

Take a point with the coordinates $(s,t)$ on a face. Its foot divides each of the six faces into rectangles with one corner at the foot. Then

$$
\small
\begin{aligned}
6\,g(s,t)&=\sum_{a\in\{s,\,1-s\}}\;\sum_{b\in\{t,\,1-t\}}U(a,b),\\[4pt]
U(a,b)&=F(0,a,b)+F(1,a,b)\\[2pt]
&\quad+F(a,b,1)+F(b,a,1).
\end{aligned}
$$

In $U$, the first term is the face of the point, the second the opposite face, and the last two are the four adjacent faces. The sum has 32 inverse hyperbolic sines and 12 arc tangents. The program groups them by their factors $s$, $1-s$, $t$, $1-t$ and 1. With the identity

$$
\small
\begin{gathered}
\arctan\frac{ab}{R}+\arctan\frac{b}{aR}+\arctan\frac{a}{bR}=\frac{\pi}{2},\\[4pt]
R=\sqrt{1+a^2+b^2},
\end{gathered}
$$

it needs 5 logarithms and 4 arc tangents for each node. The grouped form and the direct form agree to $8\cdot10^{-135}$ at 448 bits. The program computes $g-V_{\rm ref}$ at each node with 448 bits and rounds it to the limbs.

### B. The rule for the scales

One number $D$ sets the kernel sum: the sum is made for a relative error near $10^{-(D+7)}$. Write $d=(D+8)\ln10$, and let $x_{\min}$ be the smallest node of the mesh. The program takes

$$
\small
\begin{aligned}
Q&=\left\lceil\frac{2\ln4}{\pi^2}\,\ln\bigl(20\,(D+7)\,10^{D+7}\bigr)\right\rceil,\\[4pt]
h&=\frac{\ln4}{Q},\\[4pt]
j_0&=\left\lfloor-\frac{d+3}{3h}\right\rfloor,\\[4pt]
j_1&=\left\lceil\frac1h\,\ln\frac{\sqrt{d+10}}{x_{\min}}\right\rceil,\\[4pt]
A&=\sqrt{d+10+\ln\bigl((j_1-j_0+1)\,kL\bigr)} .
\end{aligned}
$$

Argument for each line. The error of the trapezoidal rule falls as $e^{-\pi^2/(2h)}$, and the rule for $Q$ makes this factor at most $10^{-(D+7)}/(20\,(D+7))$. All scales below $j_0$ together add less than $\tfrac{4}{3\sqrt\pi}\,t_{j_0}^3$ to the sum for $r^{-3}$, and the rule makes $t_{j_0}^3\le e^{-d-3}$. A scale above $j_1$ gives a Gaussian below $e^{-d-10}$ at each distance $r\ge x_{\min}$, and two nodes on two adjacent faces are at least that far apart. The cut radius has $e^{-A^2}=e^{-d-10}/((j_1-j_0+1)\,kL)$. So the part of a Gaussian that the program drops is below the target, for the sum over all scales and all nodes of a half-edge.

For $D=105$ the rule gives $Q=75$, $h=0.018\,484$ and $j_0=-4747$. Mesh A has $j_1=9664$ and $A=17.0239$. Mesh B has $j_1=9587$. Both runs use the cut radius of mesh A, so the tables of the two meshes have one cut. The measured error of the sum, $1.085\cdot10^{-113}$, is below the target $10^{-112}$.

### C. The weights of the charge reading

A node of the quarter face has two distances to the two edges. Let $x_b$ be the larger and $x_s$ the smaller, with the Gauss weights $\omega_b$ and $\omega_s$. The weight of the node is

$$
\small
\begin{gathered}
p=96\,(2x_b)^{\alpha-1}\left(\frac{x_b}{x_s}\right)^{1/3}F_{\rm fit}(r,z)\;\omega_b\,\omega_s,\\[4pt]
r=2x_b,\quad z=\left(\frac{x_s}{x_b}\right)^{2/3}.
\end{gathered}
$$

The first power is the vertex power of the charge and the second its edge power. The smooth factor $F_{\rm fit}$ is the fit of the charge: a polynomial in $r$ on each of its intervals and a Chebyshev series in $z$. The program has $\alpha$ with 39 digits. The first 14 are $0.454\,173\,734\,301\,36$.

On the last interval the Gauss weight $\omega_s$ is not used. The program takes the weight that integrates $d^{-1/3}$ times a polynomial of degree $k-1$ exactly. This is product integration again.

The sum of all weights is $1-2.5\cdot10^{-29}$ on mesh A and $1+3.4\cdot10^{-29}$ on mesh B. The program divides by this sum, so the reading of a constant field is exact. Each patch stores its weights with 9 limbs below its own largest value.

### D. Programs and records

The package has these files in one folder.

| File | Content |
|:---|:---|
| `geom.jl` | nodes, mesh, scales, start potential |
| `fx.jl` | limb arithmetic, exact products, buffer pool |
| `tables.jl` | integrals of a Gaussian times a polynomial |
| `hier_*.jl` | blocks, region, heat series, one transfer |
| `run_mesh.jl` | the solver for one mesh |
| `charge.jl` | weights of the charge reading |
| `charge_readout.jl` | the charge reading |
| `fourvalue.jl` | the four-value rule |
| `test_*.jl` | tests of the parts |
| `numbers.jl`, `derived.jl` | the numbers of this post |
| `figdata.jl`, `figures.mjs` | the figures of this post |
| `readout_*.txt` | records of the readings |
| `run_*.log` | logs of the two solver runs |
| `logs/` | logs of the tables and the tests |

The file `README.md` of the package has each command and the list of all files.
### Sources

The post gives each source at the place where it uses it. This list has the full records. A note says where I read only an abstract or a review.

**The value.**

- Maxwell’s Note 22 in H. Cavendish, [*The Electrical Researches of the Honourable Henry Cavendish*](https://archive.org/details/electricalresear00caveuoft), ed. J. C. Maxwell, Cambridge (1879), pp. 426–427.
- G. Pólya, [*Estimating electrostatic capacity*](https://doi.org/10.1080/00029890.1947.11991813), Amer. Math. Monthly 54 (1947), 201–206.
- D. K. Reitan and T. J. Higgins, [*Calculation of the electrical capacitance of a cube*](https://doi.org/10.1063/1.1699929), J. Appl. Phys. 22 (1951), 223–226.
- L. Daboni, *Applicazione al caso del cubo di un metodo per il calcolo per eccesso e per difetto della capacità elettrostatica di un conduttore*, Atti Accad. Naz. Lincei Rend. (8) 14 (1953), 461–466.
- W. F. Cahill and P. Davis, [*On a computation of the capacity of a cube*](https://doi.org/10.1090/S0025-5718-53-99350-8), Math. Tables Aids Comput. 7 (1953), 272–273.
- J. McMahon, *Lower bounds for the electrostatic capacity of a cube*, Proc. Roy. Irish Acad. Sect. A 55 (1953), 133–167. Abstract only.
- L. E. Payne and H. F. Weinberger, [*New bounds in harmonic and biharmonic problems*](https://doi.org/10.1002/sapm1954331291), J. Math. Phys. 33 (1954), 291–307.
- W. E. Parr, [*Upper and lower bounds for the capacitance of the regular solids*](https://doi.org/10.1137/0109030), J. Soc. Indust. Appl. Math. 9 (1961), 334–386. Abstract only.
- J. Van Bladel and K. Mei, [*On the capacitance of a cube*](https://doi.org/10.1007/BF02921813), Appl. Sci. Res. B 9 (1961), 267–270.
- G. D. Cochran, *A new experimental test of Coulomb’s law of force between charges*, thesis, University of Michigan (1967). Abstract only.
- E. Goto, Y. Shi and N. Yoshida, [*Extrapolated surface charge method for capacity calculation of polygons and polyhedra*](https://doi.org/10.1016/0021-9991(92)90313-N), J. Comput. Phys. 100 (1992), 105–115. Value from Mascagni and Simonov (2004).
- F. H. Read, [*Improved extrapolation technique in the boundary element method to find the capacitances of the unit square and cube*](https://doi.org/10.1006/jcph.1996.5519), J. Comput. Phys. 133 (1997), 1–5. Value from Mascagni and Simonov (2004).
- J. A. Given, J. B. Hubbard and J. F. Douglas, [*A first-passage algorithm for the hydrodynamic friction and diffusion-limited reaction rate of macromolecules*](https://zenodo.org/record/1232952), J. Chem. Phys. 106 (1997), 3761–3771.
- M. L. Mansfield, J. F. Douglas and E. J. Garboczi, [*Intrinsic viscosity and the electrical polarizability of arbitrarily shaped objects*](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=851814), Phys. Rev. E 64 (2001), 061401.
- C.-O. Hwang and M. Mascagni, [*Electrical capacitance of the unit cube*](https://doi.org/10.1063/1.1664031), J. Appl. Phys. 95 (2004), 3798–3802. Abstract only.
- M. Mascagni and N. A. Simonov, [*The random walk on the boundary method for calculating capacitance*](https://www.cs.fsu.edu/~mascagni/papers/RIJP2003_6.pdf), J. Comput. Phys. 195 (2004), 465–473.
- H. J. Wintle, [*The capacitance of the cube and square plate by random walk methods*](https://doi.org/10.1016/j.elstat.2004.04.005), J. Electrostatics 62 (2004), 51–62. Abstract only.
- P. Lazić, H. Štefančić and H. Abraham, [*The Robin Hood method – a new view on differential equations*](https://doi.org/10.1016/j.enganabound.2007.06.004), Eng. Anal. Bound. Elem. 32 (2008), 76–89.
- S. Mukhopadhyay and N. Majumdar, [*A study of three-dimensional edge and corner problems using the neBEM solver*](https://arxiv.org/abs/0805.1462), Eng. Anal. Bound. Elem. 33 (2009), 105–119.
- C.-O. Hwang, M. Mascagni and T. Won, [*Monte Carlo methods for computing the capacitance of the unit cube*](https://doi.org/10.1016/j.matcom.2008.03.003), Math. Comput. Simul. 80 (2010), 1089–1095. Value from Helsing and Perfekt (2013).
- Y. I. Bontzios, M. G. Dimopoulos and A. A. Hatzopoulos, [*An evolutionary method for efficient computation of mutual capacitance for VLSI circuits based on the method of images*](https://doi.org/10.1016/j.simpat.2010.10.002), Simul. Model. Pract. Theory 19 (2011), 638–648. Record only.
- W. Yu, K. Zhai, H. Zhuang and J. Chen, [*Accelerated floating random walk algorithm for the electrostatic computation with 3-D rectilinear-shaped conductors*](https://doi.org/10.1016/j.simpat.2013.01.003), Simul. Model. Pract. Theory 34 (2013), 20–36. Record only.
- J. Helsing and K.-M. Perfekt, [*On the polarizability and capacitance of the cube*](https://arxiv.org/abs/1203.5997), Appl. Comput. Harmon. Anal. 34 (2013), 445–468.
- S. Finch, [*Electrical capacitance*](https://oeis.org/A249205/a249205.pdf) (2014).
- T. Betcke, A. Haberl and D. Praetorius, [*Adaptive boundary element methods for the computation of the electrostatic capacity on complex polyhedra*](https://arxiv.org/abs/1901.08393), J. Comput. Phys. 397 (2019), 108837.
- H. Abraham, Fable 5.2 and GPT-6.2 Astra, [*The capacitance of a cube*](../cube/) (2026), [doi:10.5281/zenodo.24722092](https://doi.org/10.5281/zenodo.24722092).
- NIST, [*CODATA value: vacuum electric permittivity*](https://physics.nist.gov/cgi-bin/cuu/Value?ep0) (2022).

**Potential theory.**

- C. Neumann, [*Untersuchungen über das logarithmische und Newton’sche Potential*](https://archive.org/details/untersuchungen00neumiala), Teubner, Leipzig (1877).
- G. Robin, [*Sur la distribution de l’électricité à la surface des conducteurs fermés et des conducteurs ouverts*](https://www.numdam.org/item/ASENS_1886_3_3__S3_0/), Ann. Sci. École Norm. Sup. (3) 3 (1886), supplement, 3–58.
- G. Robin, *Distribution de l’électricité sur une surface fermée convexe*, C. R. Acad. Sci. Paris 104 (1887), 1834–1836. Review only.
- A. G. Ramm, [*Solving an integral equation of potential theory by an iteration method*](https://www.mathnet.ru/eng/dan34603), Dokl. Akad. Nauk SSSR 186 (1969), 62–65. In Russian.
- A. G. Ramm, [*Approximate equations for the polarizability tensor and the capacitance of bodies of arbitrary shape, and some of their applications*](https://www.math.ksu.edu/~ramm/papers/57j.pdf), Dokl. Akad. Nauk SSSR 195 (1970), 1303–1306. Read in the translation, Sov. Phys. Dokl. 15 (1971), 1108–1111.
- A. G. Ramm, [*Wave Scattering by Small Bodies of Arbitrary Shapes*](https://www.math.ksu.edu/~ramm/papers/476.pdf), World Scientific (2005).
- A. Rathsfeld, [*The invertibility of the double layer potential operator in the space of continuous functions defined on a polyhedron: the panel method*](https://doi.org/10.1080/00036819208840093), Applicable Analysis 45 (1992), 135–177. Review only.
- J. Elschner, [*The double layer potential operator over polyhedral domains I: solvability in weighted Sobolev spaces*](https://doi.org/10.1080/00036819208840092), Applicable Analysis 45 (1992), 117–134. Record only.
- M. de León-Contreras and K.-M. Perfekt, [*The quasi-static plasmonic problem for polyhedra*](https://arxiv.org/abs/2103.13071), Math. Ann. 387 (2023), 1533–1577.
- W. Doeblin, [*Éléments d’une théorie générale des chaînes simples constantes de Markoff*](https://doi.org/10.24033/asens.883), Ann. Sci. École Norm. Sup. (3) 57 (1940), 61–111.
- S. P. Meyn and R. L. Tweedie, [*Markov Chains and Stochastic Stability*](https://probability.ca/MT/BOOK.pdf), Springer (1993).
- J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley (1999), §2.11. Read in the second edition.
- J. Meixner, [*The behavior of electromagnetic fields at edges*](https://doi.org/10.1109/TAP.1972.1140243), IEEE Trans. Antennas Propag. 20 (1972), 442–446. Abstract only.
- Z. P. Bažant, [*Three-dimensional harmonic functions near termination or intersection of gradient singularity lines: a general numerical method*](http://www.civil.northwestern.edu/people/bazant/PDFs/Papers/064.pdf), Int. J. Eng. Sci. 12 (1974), 221–243.
- G. Fichera, [*Asymptotic behaviour of the electric field and density of the electric charge in the neighbourhood of singular points of a conducting surface*](https://www.mathnet.ru/eng/rm4119), Russian Math. Surveys 30:3 (1975), 107–127.
- W. Hua, J. Lai, B. Xie and L. Zhang, [*Singularity analysis of Laplace boundary integral equations on three-dimensional domains with corners*](https://arxiv.org/abs/2610.35664) (2026).

**Mesh and quadrature.**

- C. F. Gauss, [*Methodus nova integralium valores per approximationem inveniendi*](https://archive.org/details/bub_gb_guYGAAAAYAAJ) (1816), in Werke III, pp. 163–196.
- N. Hale and A. Townsend, [*Fast and accurate computation of Gauss–Legendre and Gauss–Jacobi quadrature nodes and weights*](https://doi.org/10.1137/120889873), SIAM J. Sci. Comput. 35 (2013), A652–A674.
- E. J. Nyström, [*Über die praktische Auflösung von Integralgleichungen mit Anwendungen auf Randwertaufgaben*](https://doi.org/10.1007/BF02547521), Acta Math. 54 (1930), 185–204.
- A. Young, [*The application of approximate product-integration to the numerical solution of integral equations*](https://doi.org/10.1098/rspa.1954.0180), Proc. R. Soc. Lond. A 224 (1954), 561–573.
- K. E. Atkinson, [*The Numerical Solution of Integral Equations of the Second Kind*](https://doi.org/10.1017/CBO9780511626340), Cambridge University Press (1997).
- J.-P. Berrut and L. N. Trefethen, [*Barycentric Lagrange interpolation*](https://people.maths.ox.ac.uk/trefethen/barycentric.pdf), SIAM Rev. 46 (2004), 501–517.
- L. N. Trefethen, [*Approximation Theory and Approximation Practice*](https://doi.org/10.1137/1.9781611975949), SIAM (2013).
- M. Maischak and E. P. Stephan, [*The hp-version of the boundary element method in R<sup>3</sup>: the basic approximation results*](https://doi.org/10.1002/(SICI)1099-1476(19970325)20:5%3C461::AID-MMA819%3E3.0.CO;2-X), Math. Methods Appl. Sci. 20 (1997), 461–476.
- J. Helsing and R. Ojala, [*Corner singularities for elliptic problems: integral equations, graded meshes, quadrature, and compressed inverse preconditioning*](https://lup.lub.lu.se/search/files/2843793/3878574.pdf), J. Comput. Phys. 227 (2008), 8820–8840.

**Kernel sum and fast transfer.**

- E. T. Goodwin, [*The evaluation of integrals of the form ∫ f(x) exp(−x<sup>2</sup>) dx*](https://doi.org/10.1017/S0305004100024786), Proc. Cambridge Philos. Soc. 45 (1949), 241–245.
- G. Beylkin and L. Monzón, [*Approximation by exponential sums revisited*](https://amath.colorado.edu/faculty/beylkin/papers/BEY-MON-2010.pdf), Appl. Comput. Harmon. Anal. 28 (2010), 131–149.
- L. N. Trefethen and J. A. C. Weideman, [*The exponentially convergent trapezoidal rule*](https://doi.org/10.1137/130932132), SIAM Rev. 56 (2014), 385–458.
- [*NIST Digital Library of Mathematical Functions*](https://dlmf.nist.gov/5.9.E1), release 1.2.8 (2026), equation 5.9.1.
- I. I. Hirschman and D. V. Widder, [*The Convolution Transform*](https://doi.org/10.1515/9781400877072), Princeton University Press (1955).
- P. C. Rosenbloom and D. V. Widder, [*Expansions in terms of heat polynomials and associated functions*](https://www.ams.org/journals/tran/1959-092-02/S0002-9947-1959-0107118-2/), Trans. Amer. Math. Soc. 92 (1959), 220–266.
- L. Greengard and V. Rokhlin, [*A fast algorithm for particle simulations*](https://doi.org/10.1016/0021-9991(87)90140-9), J. Comput. Phys. 73 (1987), 325–348.
- A. Brandt and A. A. Lubrecht, [*Multilevel matrix multiplication and fast solution of integral equations*](https://doi.org/10.1016/0021-9991(90)90171-V), J. Comput. Phys. 90 (1990), 348–370.
- L. Greengard and J. Strain, [*The fast Gauss transform*](https://math.nyu.edu/~greengar/fgt_1991.pdf), SIAM J. Sci. Stat. Comput. 12 (1991), 79–94.
- W. Hackbusch, [*A sparse matrix arithmetic based on H-matrices. Part I: introduction to H-matrices*](https://doi.org/10.1007/s006070050015), Computing 62 (1999), 89–108.
- L. Ying, G. Biros and D. Zorin, [*A kernel-independent adaptive fast multipole algorithm in two and three dimensions*](https://mrl.cs.nyu.edu/~dzorin/papers/ying2004kia.pdf), J. Comput. Phys. 196 (2004), 591–626.
- P.-G. Martinsson, [*Fast Direct Solvers for Elliptic PDEs*](https://doi.org/10.1137/1.9781611976045), SIAM (2019).

**Iteration and reading.**

- D. A. Flanders and G. Shortley, [*Numerical determination of fundamental modes*](https://doi.org/10.1063/1.1699598), J. Appl. Phys. 21 (1950), 1326–1332.
- M. H. Gutknecht and S. Röllin, [*The Chebyshev iteration revisited*](https://www.sam.math.ethz.ch/~mhg/pub/Cheby-02ParComp.pdf), Parallel Comput. 28 (2002), 263–283.
- Y. Saad, [*Iterative Methods for Sparse Linear Systems*](https://www-users.cse.umn.edu/~saad/IterMethBook_2ndEd.pdf), 2nd ed., SIAM (2003).
- N. A. Pierce and M. B. Giles, [*Adjoint recovery of superconvergent functionals from PDE approximations*](https://ora.ox.ac.uk/objects/uuid:2a0dda3c-7c48-4715-93f8-338c11a5ae19), SIAM Rev. 42 (2000), 247–264.
- R. Becker and R. Rannacher, [*An optimal control approach to a posteriori error estimation in finite element methods*](https://doi.org/10.1017/S0962492901000010), Acta Numerica 10 (2001), 1–102.

**Arithmetic and system.**

- A. Avizienis, [*Signed-digit number representations for fast parallel arithmetic*](https://doi.org/10.1109/TEC.1961.5219227), IRE Trans. Electronic Computers EC-10 (1961), 389–400.
- J. J. Dongarra, J. Du Croz, S. Hammarling and I. S. Duff, [*A set of level 3 basic linear algebra subprograms*](https://doi.org/10.1145/77626.79170), ACM Trans. Math. Software 16 (1990), 1–17.
- L. Fousse, G. Hanrot, V. Lefèvre, P. Pélissier and P. Zimmermann, [*MPFR: a multiple-precision binary floating-point library with correct rounding*](https://doi.org/10.1145/1236463.1236468), ACM Trans. Math. Software 33 (2007), article 13.
- K. Goto and R. A. van de Geijn, [*Anatomy of high-performance matrix multiplication*](https://doi.org/10.1145/1356052.1356053), ACM Trans. Math. Software 34 (2008), article 12.
- J.-G. Dumas, P. Giorgi and C. Pernet, [*Dense linear algebra over word-size prime fields: the FFLAS and FFPACK packages*](https://arxiv.org/abs/cs/0601133), ACM Trans. Math. Software 35 (2008), article 19.
- R. P. Brent and P. Zimmermann, [*Modern Computer Arithmetic*](https://arxiv.org/abs/1004.4710), Cambridge University Press (2010).
- K. Ozaki, Y. Uchino and T. Imamura, [*Ozaki scheme II: a GEMM-oriented emulation of floating-point matrix multiplication using an integer modular technique*](https://arxiv.org/abs/2504.08009), Int. J. High Perform. Comput. Appl. (2026). Read in the preprint.
- K. Ozaki, T. Ogita, S. Oishi and S. M. Rump, [*Error-free transformations of matrix multiplication by using fast routines of matrix multiplication and its applications*](https://doi.org/10.1007/s11075-011-9478-1), Numer. Algorithms 59 (2012), 95–118.
- T. Granlund and the GMP development team, [*GNU MP manual*](https://gmplib.org/manual/Nomenclature-and-Types.html), edition 6.3.0 (2023).
- NIST, [*Secure Hash Standard*](https://doi.org/10.6028/NIST.FIPS.180-4), FIPS 180-4 (2015).
- J. Bezanson, A. Edelman, S. Karpinski and V. B. Shah, [*Julia: a fresh approach to numerical computing*](https://arxiv.org/abs/1411.1607), SIAM Rev. 59 (2017), 65–98.
- Intel, [*Optimizing software for Intel performance hybrid architecture*](https://cdrdv2-public.intel.com/685869/optimizing%20_software_for_performance_hybrid_architecture.pdf), white paper 348851-001US (2021).
- Microsoft, [*SetProcessInformation*](https://learn.microsoft.com/en-us/windows/win32/api/processthreadsapi/nf-processthreadsapi-setprocessinformation) and [*Quality of Service*](https://learn.microsoft.com/en-us/windows/win32/procthread/quality-of-service), Windows documentation.
