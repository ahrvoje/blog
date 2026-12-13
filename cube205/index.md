---
title: A rational series for the capacitance of a cube to 200 decimal places
date: 2026-12-13
author: Hrvoje Abraham, GPT-6.3 Astra
doi: 10.5281/zenodo.25152277
---

We obtain the capacitance of an isolated conducting cube in vacuum to **200 certified decimal places**. We normalize it by the capacitance of a sphere whose radius equals the edge length of the cube.

<div style="display:grid;white-space:nowrap;grid-template-columns:repeat(auto-fit,21ch);justify-content:center;column-gap:1ch;max-width:min(100%,46ch);padding-left:2ch;margin-block:1.45em;font:min(1.1rem,5.95vw)/1.55 ui-monospace,Consolas,monospace;font-variant-numeric:lining-nums tabular-nums">
<span style="text-indent:-2ch">0.6606781540 9956799915</span>
<span>6290145458 3998595531</span>
<span>8176613259 2953444905</span>
<span>4615963927 4789203198</span>
<span>8510467626 5210498997</span>
<span>2239143725 4307577309</span>
<span>9261100996 6306094571</span>
<span>5953861946 9981914573</span>
<span>6829200909 6687015128</span>
<span>6952744194 0991619323</span>
</div>

For a cube of edge length $L$ and capacitance $C$, the number above is $\kappa=C/(4\pi\varepsilon_0 L)$. The [first calculation](../cube/) gave an estimate to 60 places and the [second](../cube100/) to 100. Here we derive a series of rational terms for $\pi\kappa/3$. We certify the result by bounding the residual of the exterior Laplace equation.

On an NVIDIA RTX 4080 the calculation took **7.5 seconds** for 100 places and **567 seconds** for 200, including verification.

[Technical paper (PDF)](cube-rational-array.pdf) · [200 digits](kappa200.txt) · [Programs and run records](cube-rational-array.zip)

## The series and its partial sums

The first three terms give an indication of the size of the integers involved.

<div style="text-align:center;line-height:3.25;margin-block:1.1em">

$\displaystyle\frac{\pi\kappa}{3}=2-\frac{1440}{1427}-\frac{355484448}{1402225853}-\frac{381690545969952}{19132587709648427}-\cdots .$

</div>

Each term $\Delta_j$ is the decrease in the minimum electrostatic energy when we add one basis function to the trial potential. In the units used below, the initial energy is 2. Thus

$$
\kappa=\frac{3}{\pi}\left(2-\sum_{j=1}^{\infty}\Delta_j\right).
$$

The **partial sum** $\Delta_{1:j}$ includes terms 1 through $j$. Each **level** retains all the basis functions of the preceding level and adds a new group. The first two levels end at terms 503 and 4 322.

<div style="text-align:center;line-height:3.25;margin-block:1.1em">

$\displaystyle\Delta_{1:4322}=\underbrace{\Delta_1+\Delta_2+\cdots+\Delta_{503}}_{\text{level 1}\;(\Delta_{1:503})}+\underbrace{\Delta_{504}+\cdots+\Delta_{4322}}_{\text{3 819 new terms at level 2}}.$

</div>

We obtain $\Delta_{1:4322}$ in a single calculation by minimizing the energy over all 4 322 coefficients. This avoids evaluating the individual fractions. After term $j$ the minimum energy is $2-\Delta_{1:j}$. Multiplication by $3/\pi$ gives an upper bound on $\kappa$.

| Term $j$ | Upper bound on $\kappa$ |
|---:|:---|
| 1 | $0.946230229286\ldots$ |
| 2 | $0.704141808349\ldots$ |
| 503 | $0.660680340333\ldots$ |
| 4 322 | $0.660678154116\ldots$ |

We derive the first two bounds [by hand](#the-first-two-terms-by-hand). The level 1 bound uses the exact solution for all 503 coefficients. At level 2 the computed potential gives an upper bound close to the final result, but the [error estimate](#certified-bounds-and-computation) certifies only two places.

## The exterior potential

Fix the potential at 1 on the metal and at 0 at infinity. By the **Dirichlet principle**, the physical potential minimizes the integral of the squared electric field. Every admissible trial potential gives an upper bound on the capacitance. Minimizing over a finite set of coefficients gives the tightest bound in that space. This is the [Ritz method](#ritz).

Since $\kappa$ is independent of scale, we take the cube to be $[-1,1]^3$. We reflect each exterior point into the positive octant and call its largest coordinate $x$. This reduces the problem to one sector,

$$
x\ge 1,\qquad 0\le y,z\le x.
$$

Three choices of the largest coordinate and eight choices of signs give 24 congruent sectors covering the entire exterior.

Write $E=\int |\nabla u|^2\,dV$ for the integral in one sector and $E_*$ for its minimum. At unit potential, the stored energy $C/2$ equals $(\varepsilon_0/2)\,24E_*$. With edge length 2 we obtain

$$
\kappa=\frac{24E_*}{4\pi\cdot2}=\frac{3}{\pi}E_*.
$$

Our initial trial potential is 1 up to $x=2$ and $2/x$ beyond it. Only the outer region contributes to the energy. There the field has magnitude $2/x^2$ and the cross section has area $x^2$. The integral gives the initial constant in the series,

$$
M_0=\int_2^\infty \frac{4}{x^2}\,dx=2.
$$

## The geometry of the basis functions

The electric field has [singularities at the edges and vertices](#fichera) of a conducting cube. To resolve these singularities, we divide the inner region $1\le x\le2$ into parts adapted to the local geometry.

We measure position relative to the vertex $(1,1,1)$ using $h=x-1$, $b=1-y$ and $d=1-z$. The metal surface in this sector is $h=0$ with $0\le b,d\le1$.

<figure style="width:min(100%,42rem);margin-inline:auto" aria-label="Two perpendicular cuts through the same part of the space outside the cube">
<svg viewBox="0 0 360 334" width="374" role="img" aria-label="At x equal to four thirds, the cut lies beyond the metal. The dashed line crosses B, C and C star." style="max-width:100%;height:auto;font-family:inherit;font-variant-numeric:lining-nums">
<g text-anchor="middle" fill="var(--ink)">
<text x="180" y="21" font-size="19" font-weight="600">Parallel to the face · h = 1/3</text>
<text x="180" y="47" font-size="16" fill="var(--muted)">At x = 4/3 the plane misses the metal.</text>
<g stroke="var(--ink)" stroke-width="1.25" stroke-linejoin="round">
<path d="M93 211H189V307H93Z" fill="var(--ink)" fill-opacity=".16"/>
<path d="M93 115H189V211H93Z M189 211H285V307H189Z" fill="var(--accent)" fill-opacity=".14"/>
<path d="M189 115H285V211H189Z M189 211L285 115" fill="var(--muted)" fill-opacity=".07"/>
</g>
<g font-size="20" font-weight="600">
<text x="141" y="266">A</text><text x="141" y="194">B</text><text x="237" y="266">B*</text>
<text x="213" y="146">C</text><text x="261" y="194">C*</text>
</g>
<path d="M93 307v5 M141 307v5 M189 307v5 M237 307v5 M285 307v5 M93 307h-5 M93 259h-5 M93 211h-5 M93 163h-5 M93 115h-5" stroke="var(--muted)"/>
<g fill="var(--muted)" font-size="15">
<text x="93" y="329">−1/3</text><text x="141" y="329">0</text><text x="189" y="329">1/3</text><text x="237" y="329">2/3</text><text x="285" y="329">1</text>
<g text-anchor="end">
<text x="83" y="312">−1/3</text><text x="83" y="264">0</text><text x="83" y="216">1/3</text><text x="83" y="168" fill="var(--accent)" font-weight="650">2/3</text><text x="83" y="120">1</text>
</g>
</g>
<g font-style="italic" font-size="19"><text x="78" y="100">d</text><text x="303" y="312">b</text></g>
<path d="M93 163H285" stroke="var(--accent)" stroke-width="2.5" stroke-dasharray="7 5"/>
<g fill="var(--accent)" stroke="var(--paper)" stroke-width="1.5">
<circle cx="93" cy="163" r="4.3"/><circle cx="189" cy="163" r="4.3"/><circle cx="237" cy="163" r="4.3"/><circle cx="285" cy="163" r="4.3"/>
</g>
</g>
</svg>
<svg viewBox="0 0 360 334" width="374" role="img" aria-label="At z equal to one third, the cut meets the metal at h equal to zero. The same dashed line crosses B, C and C star. The blank triangle belongs to another sector." style="max-width:100%;height:auto;font-family:inherit;font-variant-numeric:lining-nums">
<g text-anchor="middle" fill="var(--ink)">
<text x="180" y="21" font-size="19" font-weight="600">Through the face · d = 2/3</text>
<text x="180" y="47" font-size="16" fill="var(--muted)">At z = 1/3 the plane cuts the metal.</text>
<path d="M45 67V211H189" fill="none" stroke="var(--muted)"/>
<g stroke="var(--ink)" stroke-width="1.25" stroke-linejoin="round">
<path d="M45 67H333L285 115H93Z" fill="var(--ink)" fill-opacity=".16"/>
<path d="M93 115H285L189 211Z M285 115H333V67Z" fill="var(--accent)" fill-opacity=".14"/>
<path d="M189 211L285 115H333V211Z M285 115V211" fill="var(--muted)" fill-opacity=".07"/>
</g>
<g font-size="20" font-weight="600">
<text x="189" y="98">A</text><text x="189" y="146">B</text><text x="318" y="108" font-size="16">B*</text>
<text x="255" y="194">C</text><text x="309" y="146">C*</text>
</g>
<path d="M45 211v5 M93 211v5 M141 211v5 M189 211v5 M237 211v5 M285 211v5 M333 211v5 M45 211h-5 M45 163h-5 M45 115h-5 M45 67h-5" stroke="var(--muted)"/>
<g fill="var(--muted)" font-size="15">
<text x="45" y="233">−1</text><text x="93" y="233">−2/3</text><text x="141" y="233">−1/3</text><text x="189" y="233">0</text><text x="237" y="233">1/3</text><text x="285" y="233">2/3</text><text x="333" y="233">1</text>
<g text-anchor="end">
<text x="35" y="216">0</text><text x="35" y="168" fill="var(--accent)" font-weight="650">1/3</text><text x="35" y="120">2/3</text><text x="35" y="72">1</text>
</g>
<text x="87" y="154">Next</text><text x="87" y="172">sector</text><text x="87" y="193" font-style="italic">b &lt; −h</text>
</g>
<g font-style="italic" font-size="19"><text x="30" y="52">h</text><text x="350" y="216">b</text></g>
<path d="M141 163H333 M25 269H73" stroke="var(--accent)" stroke-width="2.5" stroke-dasharray="7 5"/>
<g fill="var(--accent)" stroke="var(--paper)" stroke-width="1.5">
<circle cx="141" cy="163" r="4.3"/><circle cx="237" cy="163" r="4.3"/><circle cx="285" cy="163" r="4.3"/><circle cx="333" cy="163" r="4.3"/><circle cx="49" cy="269" r="4.3"/>
</g>
<path d="M189 211H333 M25 305H73" stroke="var(--ink)" stroke-width="5"/>
<g text-anchor="start" font-size="16">
<text x="86" y="275" fill="var(--accent)">Shared line from b = −1/3 to 1</text>
<text x="86" y="311">Metal at h = 0 from b = 0 to 1</text>
</g>
</g>
</svg>
<figcaption><strong>Fig. 1.</strong> Two perpendicular cuts through one sector, at the same scale. The shading separates regions A, B and C. A star exchanges <i>y</i> and <i>z</i>. Follow the dashed line in either cut. It crosses B, C and C* in that order. Each dot marks the same point in both views.</figcaption>
</figure>

In the second section the sloping boundary is $y=x$. The blank triangle has $y>x$ and belongs to the adjacent sector. Region F extends from $x=2$ to infinity.

Region A covers the points where $h$ is the largest of $h,b,d$. Where $d$ is largest, we use B for $b\le h$ and C for $b\ge h$. Interchanging $b$ and $d$ gives the two starred regions.

A **basis function** is a fixed variation of the potential. Its coefficient sets the amplitude. In each region we form products of three functions, one per coordinate. The exterior angle at a straight edge is $3\pi/2$, so the leading power in the potential drop is $\pi/(3\pi/2)=2/3$. We include this fractional power explicitly.

The potential must remain continuous across each interface and fixed on the metal. Symmetry further reduces the number of free coefficients. At level 1 in A there are eight radial functions and six functions for each angular coordinate. Interchanging the angular coordinates leaves the potential unchanged. This gives $6+5+4+3+2+1=21$ distinct pairs and $8\times21=168$ free coefficients in A. The [full count](cube-rational-array.pdf#page=7) gives the two stopping points.

| Region | Level 1 | Level 2 |
|:---|---:|---:|
| A | 168 | 1 248 |
| B, B* | 192 | 1 728 |
| C, C* | 80 | 800 |
| F | 63 | 546 |
| **Total** | **503** | **4 322** |

Reordering the new basis functions within a level can change individual terms. The partial sum at the end of the level depends only on the space they span together with the preceding functions.

## The first two terms by hand

Let $M_j$ denote the minimum sector energy with $j$ free coefficients. When we add the first $j$ energy decreases, all intermediate minima cancel.

$$
\begin{aligned}
\Delta_j&=M_{j-1}-M_j,\\
\Delta_{1:j}&=2-M_j.
\end{aligned}
$$

Every term is nonnegative because setting the new coefficient to zero recovers the previous trial potential.

### One coefficient

Let $\alpha$ be the potential drop from the metal to $x=2$. In A we take $u=1-\alpha\sqrt h$. In F we take $u=(1-\alpha)2/x$. Both expressions give $1-\alpha$ at their common boundary $h=1$.

At height $h$, the square labelled A in Fig. 1 has side $2h$. The only nonzero derivative is $\partial_h u=-\alpha/(2\sqrt h)$. Integrating its square over the slices gives

$$
E_A=\int_0^1\frac{\alpha^2}{4h}(2h)^2\,dh
=\frac{\alpha^2}{2}.
$$

The entries for B and C include their reflected copies.

| Region | Energy |
|:---|---:|
| A | $\alpha^2/2$ |
| B and B* | $41\alpha^2/60$ |
| C and C* | $281\alpha^2/360$ |
| F | $2(1-\alpha)^2$ |

<details style="margin-block:1.5em">
<summary style="cursor:pointer;color:var(--accent);margin-bottom:0.6em">Explicit forms of the two basis functions</summary>

Use $\beta=0$ for the first term. In A, B and C the potential is $1-\alpha f-\beta g$. In F multiply that expression by $2/x$.

Write $w(t)=\sqrt d\,(t/d)^{2/3}$ and $P=(b+d)/h-2$. The table gives both functions in the interior of each region.

|   | $f$ | $g$ |
|:---|:---|:---|
| A | $\sqrt h$ | $\sqrt h\,P$ |
| B | $w(h)$ | $w(h)(b/h-1)$ |
| C | $w(b)h/b$ | $0$ |
| F | $1$ | $-2(y+z)/x$ |

At the join of B and C, $h=b$. Both formulas give $f=w(h)$ and $g=0$. On the metal in C, $h=0$, so the potential remains 1.

For the first basis function, the [integrals on page 10](cube-rational-array.pdf#page=10) reduce the two edge contributions to

$$
\small
\begin{aligned}
\frac{E_B}{\alpha^2}
 &=2\left(\frac1{120}+\frac34\cdot\frac49\right)
 =\frac{41}{60},\\[4pt]
\frac{E_C}{\alpha^2}
 &=\frac1{360}+\frac34\left(\frac1{27}+1\right)
 =\frac{281}{360}.
\end{aligned}
$$

</details>

Adding the four entries gives

$$
E(\alpha)=2-4\alpha+\frac{1427}{360}\alpha^2.
$$

The quadratic coefficient is positive. We find the minimum by setting $E'(\alpha_*)=-4+2(1427/360)\alpha_*=0$. Dividing by two gives

$$
\frac{1427}{360}\alpha_*=2,
\quad \alpha_*=\frac{720}{1427}.
$$

Multiplying the first equality by $\alpha_*$ gives $(1427/360)\alpha_*^2=2\alpha_*$. Substituting into the energy gives

$$
\begin{aligned}
M_1&=2-4\alpha_*+2\alpha_*\\
   &=2-2\alpha_*=\frac{1414}{1427},\\[4pt]
\Delta_{1:1}=\Delta_1&=2-M_1=2\alpha_*\\
   &=\frac{1440}{1427}.
\end{aligned}
$$

The factor 2 in $\Delta_1=2\alpha_*$ comes from half the magnitude of the linear coefficient $-4$. This factor depends on the basis function.

### The formula for one term

We collect the quadratic coefficients in the symmetric Gram matrix $G_j$. Its diagonal contains the coefficients of the squares. Each off-diagonal entry is **half** the coefficient of the corresponding mixed term. The column $b^{(j)}$ contains half of each linear coefficient.

We set $g_j=\det G_j$ and $g_0=1$, the empty determinant. To obtain $h_j$, we replace the last column of $G_j$ by $b^{(j)}$ and take the determinant. The [determinant identity](cube-rational-array.pdf#page=9) gives

$$
\boxed{\displaystyle \Delta_j=\frac{h_j^2}{g_{j-1}g_j}}.
$$

For term 1, $g_1$ is the coefficient of $\alpha^2$, so $g_1=1427/360$. Replacing that single entry by half the linear coefficient gives $h_1=-4/2=-2$. The minimizing coefficient is $\alpha_*=-h_1/g_1$. With $g_0=1$ we recover the first term,

$$
\begin{aligned}
\Delta_1&=\frac{(-2)^2}{1\cdot(1427/360)}\\[3pt]
&=\frac{1440}{1427}.
\end{aligned}
$$

### Two coefficients

We now add $\beta(y+z)$ to the potential across the square at $x=2$ and extend this variation continuously into the adjacent regions. The [energy with both coefficients](cube-rational-array.pdf#page=13) is

$$
\begin{aligned}
E(\alpha,\beta)&=E(\alpha)+16\beta\\
 &-2\cdot\frac{581}{60}\alpha\beta+\frac{2786}{45}\beta^2.
\end{aligned}
$$

The linear terms are $-4\alpha+16\beta$, so the entries of $b^{(2)}$ are $-4/2=-2$ and $16/2=8$. Half the mixed coefficient is $-581/60$. For $h_2$ we replace only the second column. In each determinant we subtract the product on the secondary diagonal from the product on the main diagonal.

$$
\begin{aligned}
g_2&=\begin{vmatrix}
\frac{1427}{360}&-\frac{581}{60}\\[4pt]
-\frac{581}{60}&\frac{2786}{45}
\end{vmatrix}=\frac{982639}{6480},\\[8pt]
h_2&=\begin{vmatrix}
\frac{1427}{360}&-2\\[4pt]
-\frac{581}{60}&8
\end{vmatrix}=\frac{1111}{90}.
\end{aligned}
$$

Substituting these values and $g_1=1427/360$ gives

$$
\begin{aligned}
\Delta_2&=\frac{h_2^2}{g_1g_2}\\[3pt]
&=\frac{(1111/90)^2}{\tfrac{1427}{360}\cdot\tfrac{982639}{6480}}\\[6pt]
&=\frac{355484448}{1402225853}.
\end{aligned}
$$

The second partial sum is $\Delta_{1:2}=\Delta_1+\Delta_2$. The energy left is $M_2=2-\Delta_{1:2}=724574/982639$. Multiplying by $3/\pi$ gives the bound $0.704141808349\ldots$ in the first table.

We minimize over **both** coefficients. At the new minimum $\alpha$ changes from $720/1427$ to $42912/140377$, and $\beta=-h_2/g_2=-79992/982639$. The square of $h_2$ in the numerator ensures that $\Delta_2$ is positive even though $\beta$ is negative.

## Convergence near a vertex

The local expansion of a harmonic potential near a [conical boundary point](#coneexp) contains powers $r^\nu$ with exponents determined by the geometry. We can approximate these powers without computing the exponents individually.

Consider the best mean square approximation of a single $r^\nu$ on $0\le r\le1$ by a linear combination of

$$
r^{1/2},\quad r^{3/2},\quad r^{7/2},\quad r^{15/2}.
$$

Orthogonalizing the radial powers gives [Müntz–Legendre polynomials](#borwein). The four powers above give an exact fit at their own exponents. The relative error remains small throughout the interval in Fig. 2.

<figure style="width:min(100%,38rem);margin-inline:auto">
<svg viewBox="0 0 532 244" width="680" role="img" aria-label="For a single power of the distance from the corner the relative error factor stays below 0.010206 across the interval shown and is zero at 1, 2, 4 and 8." style="max-width:100%;height:auto;font-family:inherit;font-variant-numeric:lining-nums tabular-nums">
<g font-size="18" fill="var(--ink)">
<text x="68" y="24" font-weight="600">Relative error factor</text>
<text x="512.72" y="24" text-anchor="end" fill="var(--accent)">Bound 0.010205144…</text>
<path d="M68 198H512.72 M68 130.73H512.72 M68 63.45H512.72" stroke="var(--rule)" stroke-width="1.25" fill="none"/>
<path d="M68 60.69H512.72" stroke="var(--accent)" stroke-width="1.8" stroke-dasharray="6 4"/>
<g fill="var(--muted)" text-anchor="end">
<text x="58" y="203">0</text><text x="58" y="135.73">0.005</text><text x="58" y="68.45">0.010</text>
</g>
<polyline points="68,60.69 68.44,64.2 68.89,67.69 69.33,71.15 69.78,74.59 70.22,78.01 70.67,81.39 71.11,84.76 71.56,88.1 72,91.41 72.45,94.7 72.89,97.96 73.34,101.2 73.78,104.42 74.23,107.61 74.67,110.77 75.12,113.92 75.56,117.03 76,120.12 76.45,123.19 76.89,126.24 77.34,129.25 77.78,132.25 78.23,135.22 78.67,138.17 79.12,141.09 79.56,143.98 80.01,146.86 80.45,149.71 80.9,152.53 81.34,155.33 81.79,158.11 82.23,160.86 82.68,163.59 83.12,166.3 83.57,168.98 84.01,171.63 84.45,174.27 84.9,176.88 85.34,179.46 85.79,182.03 86.23,184.56 86.68,187.08 87.12,189.57 87.57,192.04 88.01,194.48 88.46,196.91 88.66,198 88.9,196.7 89.35,194.32 89.79,191.97 90.24,189.64 90.68,187.34 91.13,185.05 91.57,182.8 92.01,180.56 92.46,178.35 92.9,176.16 93.35,173.99 93.79,171.85 94.24,169.72 94.68,167.62 95.13,165.55 95.57,163.49 96.02,161.46 96.46,159.46 96.91,157.47 97.35,155.51 97.8,153.56 98.24,151.64 98.69,149.75 99.13,147.87 99.58,146.02 100.02,144.19 100.46,142.38 100.91,140.59 101.35,138.83 101.8,137.08 102.24,135.36 102.69,133.66 103.13,131.99 103.58,130.33 104.02,128.69 104.47,127.08 104.91,125.49 105.36,123.92 105.8,122.37 106.25,120.84 106.69,119.33 107.14,117.84 107.58,116.38 108.02,114.93 108.47,113.51 108.91,112.11 109.36,110.73 109.8,109.36 110.25,108.02 110.69,106.7 111.14,105.4 111.58,104.12 112.03,102.87 112.47,101.63 112.92,100.41 113.36,99.21 113.81,98.03 114.25,96.87 114.7,95.73 115.14,94.61 115.59,93.52 116.03,92.44 116.47,91.38 116.92,90.34 117.36,89.31 117.81,88.31 118.25,87.33 118.7,86.37 119.14,85.42 119.59,84.5 120.03,83.59 120.48,82.71 120.92,81.84 121.37,80.99 121.81,80.16 122.26,79.35 122.7,78.56 123.15,77.78 123.59,77.02 124.03,76.29 124.48,75.57 124.92,74.86 125.37,74.18 125.81,73.52 126.26,72.87 126.7,72.24 127.15,71.63 127.59,71.03 128.04,70.45 128.48,69.9 128.93,69.35 129.37,68.83 129.82,68.32 130.26,67.83 130.71,67.36 131.15,66.9 131.59,66.46 132.04,66.04 132.48,65.64 132.93,65.25 133.37,64.88 133.82,64.52 134.26,64.18 134.71,63.86 135.15,63.55 135.6,63.26 136.04,62.99 136.49,62.73 136.93,62.48 137.38,62.26 137.82,62.05 138.27,61.85 138.71,61.67 139.16,61.51 139.6,61.36 140.04,61.22 140.49,61.11 140.93,61 141.38,60.91 141.82,60.84 142.27,60.78 142.71,60.74 143.16,60.71 143.6,60.69 144.05,60.69 144.49,60.71 144.94,60.73 145.38,60.78 145.83,60.83 146.27,60.9 146.72,60.99 147.16,61.08 147.6,61.2 148.05,61.32 148.49,61.46 148.94,61.61 149.38,61.78 149.83,61.96 150.27,62.15 150.72,62.35 151.16,62.57 151.61,62.8 152.05,63.05 152.5,63.3 152.94,63.57 153.39,63.85 153.83,64.15 154.28,64.45 154.72,64.77 155.17,65.1 155.61,65.44 156.05,65.8 156.5,66.17 156.94,66.54 157.39,66.93 157.83,67.33 158.28,67.75 158.72,68.17 159.17,68.6 159.61,69.05 160.06,69.51 160.5,69.97 160.95,70.45 161.39,70.94 161.84,71.44 162.28,71.95 162.73,72.47 163.17,73.01 163.61,73.55 164.06,74.1 164.5,74.66 164.95,75.23 165.39,75.81 165.84,76.41 166.28,77.01 166.73,77.62 167.17,78.24 167.62,78.87 168.06,79.5 168.51,80.15 168.95,80.81 169.4,81.47 169.84,82.15 170.29,82.83 170.73,83.52 171.18,84.22 171.62,84.93 172.06,85.65 172.51,86.38 172.95,87.11 173.4,87.85 173.84,88.6 174.29,89.36 174.73,90.12 175.18,90.9 175.62,91.68 176.07,92.46 176.51,93.26 176.96,94.06 177.4,94.87 177.85,95.69 178.29,96.51 178.74,97.34 179.18,98.18 179.62,99.02 180.07,99.87 180.51,100.73 180.96,101.59 181.4,102.46 181.85,103.34 182.29,104.22 182.74,105.11 183.18,106 183.63,106.9 184.07,107.8 184.52,108.71 184.96,109.63 185.41,110.55 185.85,111.48 186.3,112.41 186.74,113.34 187.18,114.29 187.63,115.23 188.07,116.18 188.52,117.14 188.96,118.1 189.41,119.06 189.85,120.03 190.3,121.01 190.74,121.98 191.19,122.96 191.63,123.95 192.08,124.94 192.52,125.93 192.97,126.93 193.41,127.93 193.86,128.93 194.3,129.94 194.75,130.95 195.19,131.97 195.63,132.98 196.08,134 196.52,135.03 196.97,136.05 197.41,137.08 197.86,138.11 198.3,139.14 198.75,140.18 199.19,141.22 199.64,142.26 200.08,143.3 200.53,144.35 200.97,145.39 201.42,146.44 201.86,147.49 202.31,148.54 202.75,149.6 203.19,150.65 203.64,151.71 204.08,152.76 204.53,153.82 204.97,154.88 205.42,155.94 205.86,157.01 206.31,158.07 206.75,159.13 207.2,160.2 207.64,161.26 208.09,162.33 208.53,163.39 208.98,164.46 209.42,165.52 209.87,166.59 210.31,167.66 210.76,168.72 211.2,169.79 211.64,170.85 212.09,171.92 212.53,172.98 212.98,174.05 213.42,175.11 213.87,176.17 214.31,177.24 214.76,178.3 215.2,179.36 215.65,180.42 216.09,181.48 216.54,182.53 216.98,183.59 217.43,184.64 217.87,185.7 218.32,186.75 218.76,187.8 219.2,188.84 219.65,189.89 220.09,190.94 220.54,191.98 220.98,193.02 221.43,194.06 221.87,195.09 222.32,196.13 222.76,197.16 223.13,198 223.21,197.81 223.65,196.79 224.1,195.76 224.54,194.74 224.99,193.72 225.43,192.71 225.88,191.7 226.32,190.69 226.77,189.68 227.21,188.68 227.65,187.68 228.1,186.68 228.54,185.69 228.99,184.7 229.43,183.71 229.88,182.73 230.32,181.75 230.77,180.77 231.21,179.8 231.66,178.83 232.1,177.87 232.55,176.91 232.99,175.95 233.44,175 233.88,174.06 234.33,173.11 234.77,172.17 235.21,171.24 235.66,170.31 236.1,169.39 236.55,168.47 236.99,167.55 237.44,166.64 237.88,165.74 238.33,164.83 238.77,163.94 239.22,163.05 239.66,162.16 240.11,161.28 240.55,160.41 241,159.54 241.44,158.67 241.89,157.82 242.33,156.96 242.77,156.12 243.22,155.27 243.66,154.44 244.11,153.61 244.55,152.78 245,151.96 245.44,151.15 245.89,150.34 246.33,149.54 246.78,148.75 247.22,147.96 247.67,147.18 248.11,146.4 248.56,145.63 249,144.87 249.45,144.11 249.89,143.36 250.34,142.62 250.78,141.88 251.22,141.15 251.67,140.43 252.11,139.71 252.56,139 253,138.3 253.45,137.6 253.89,136.91 254.34,136.23 254.78,135.55 255.23,134.89 255.67,134.23 256.12,133.57 256.56,132.93 257.01,132.29 257.45,131.65 257.9,131.03 258.34,130.41 258.78,129.8 259.23,129.2 259.67,128.61 260.12,128.02 260.56,127.44 261.01,126.87 261.45,126.31 261.9,125.75 262.34,125.2 262.79,124.66 263.23,124.13 263.68,123.6 264.12,123.09 264.57,122.58 265.01,122.08 265.46,121.59 265.9,121.1 266.35,120.63 266.79,120.16 267.23,119.7 267.68,119.25 268.12,118.8 268.57,118.37 269.01,117.94 269.46,117.52 269.9,117.11 270.35,116.71 270.79,116.32 271.24,115.93 271.68,115.55 272.13,115.19 272.57,114.83 273.02,114.48 273.46,114.13 273.91,113.8 274.35,113.47 274.79,113.16 275.24,112.85 275.68,112.55 276.13,112.26 276.57,111.98 277.02,111.71 277.46,111.44 277.91,111.19 278.35,110.94 278.8,110.7 279.24,110.47 279.69,110.25 280.13,110.04 280.58,109.84 281.02,109.65 281.47,109.46 281.91,109.29 282.36,109.12 282.8,108.96 283.24,108.81 283.69,108.67 284.13,108.54 284.58,108.42 285.02,108.31 285.47,108.2 285.91,108.11 286.36,108.02 286.8,107.95 287.25,107.88 287.69,107.82 288.14,107.77 288.58,107.73 289.03,107.7 289.47,107.67 289.92,107.66 290.36,107.66 290.8,107.66 291.25,107.67 291.69,107.7 292.14,107.73 292.58,107.77 293.03,107.82 293.47,107.88 293.92,107.95 294.36,108.02 294.81,108.11 295.25,108.2 295.7,108.31 296.14,108.42 296.59,108.54 297.03,108.67 297.48,108.81 297.92,108.96 298.36,109.12 298.81,109.29 299.25,109.46 299.7,109.65 300.14,109.84 300.59,110.04 301.03,110.25 301.48,110.47 301.92,110.7 302.37,110.94 302.81,111.19 303.26,111.44 303.7,111.71 304.15,111.98 304.59,112.26 305.04,112.55 305.48,112.85 305.93,113.16 306.37,113.47 306.81,113.8 307.26,114.13 307.7,114.48 308.15,114.83 308.59,115.19 309.04,115.55 309.48,115.93 309.93,116.32 310.37,116.71 310.82,117.11 311.26,117.52 311.71,117.94 312.15,118.37 312.6,118.8 313.04,119.25 313.49,119.7 313.93,120.16 314.37,120.63 314.82,121.1 315.26,121.59 315.71,122.08 316.15,122.58 316.6,123.09 317.04,123.6 317.49,124.13 317.93,124.66 318.38,125.2 318.82,125.75 319.27,126.31 319.71,126.87 320.16,127.44 320.6,128.02 321.05,128.61 321.49,129.2 321.94,129.8 322.38,130.41 322.82,131.03 323.27,131.65 323.71,132.29 324.16,132.93 324.6,133.57 325.05,134.23 325.49,134.89 325.94,135.55 326.38,136.23 326.83,136.91 327.27,137.6 327.72,138.3 328.16,139 328.61,139.71 329.05,140.43 329.5,141.15 329.94,141.88 330.38,142.62 330.83,143.36 331.27,144.11 331.72,144.87 332.16,145.63 332.61,146.4 333.05,147.18 333.5,147.96 333.94,148.75 334.39,149.54 334.83,150.34 335.28,151.15 335.72,151.96 336.17,152.78 336.61,153.61 337.06,154.44 337.5,155.27 337.95,156.12 338.39,156.96 338.83,157.82 339.28,158.67 339.72,159.54 340.17,160.41 340.61,161.28 341.06,162.16 341.5,163.05 341.95,163.94 342.39,164.83 342.84,165.74 343.28,166.64 343.73,167.55 344.17,168.47 344.62,169.39 345.06,170.31 345.51,171.24 345.95,172.17 346.39,173.11 346.84,174.06 347.28,175 347.73,175.95 348.17,176.91 348.62,177.87 349.06,178.83 349.51,179.8 349.95,180.77 350.4,181.75 350.84,182.73 351.29,183.71 351.73,184.7 352.18,185.69 352.62,186.68 353.07,187.68 353.51,188.68 353.95,189.68 354.4,190.69 354.84,191.7 355.29,192.71 355.73,193.72 356.18,194.74 356.62,195.76 357.07,196.79 357.51,197.81 357.59,198 357.96,197.16 358.4,196.13 358.85,195.09 359.29,194.06 359.74,193.02 360.18,191.98 360.63,190.94 361.07,189.89 361.52,188.84 361.96,187.8 362.4,186.75 362.85,185.7 363.29,184.64 363.74,183.59 364.18,182.53 364.63,181.48 365.07,180.42 365.52,179.36 365.96,178.3 366.41,177.24 366.85,176.17 367.3,175.11 367.74,174.05 368.19,172.98 368.63,171.92 369.08,170.85 369.52,169.79 369.96,168.72 370.41,167.66 370.85,166.59 371.3,165.52 371.74,164.46 372.19,163.39 372.63,162.33 373.08,161.26 373.52,160.2 373.97,159.13 374.41,158.07 374.86,157.01 375.3,155.94 375.75,154.88 376.19,153.82 376.64,152.76 377.08,151.71 377.53,150.65 377.97,149.6 378.41,148.54 378.86,147.49 379.3,146.44 379.75,145.39 380.19,144.35 380.64,143.3 381.08,142.26 381.53,141.22 381.97,140.18 382.42,139.14 382.86,138.11 383.31,137.08 383.75,136.05 384.2,135.03 384.64,134 385.09,132.98 385.53,131.97 385.97,130.95 386.42,129.94 386.86,128.93 387.31,127.93 387.75,126.93 388.2,125.93 388.64,124.94 389.09,123.95 389.53,122.96 389.98,121.98 390.42,121.01 390.87,120.03 391.31,119.06 391.76,118.1 392.2,117.14 392.65,116.18 393.09,115.23 393.54,114.29 393.98,113.34 394.42,112.41 394.87,111.48 395.31,110.55 395.76,109.63 396.2,108.71 396.65,107.8 397.09,106.9 397.54,106 397.98,105.11 398.43,104.22 398.87,103.34 399.32,102.46 399.76,101.59 400.21,100.73 400.65,99.87 401.1,99.02 401.54,98.18 401.98,97.34 402.43,96.51 402.87,95.69 403.32,94.87 403.76,94.06 404.21,93.26 404.65,92.46 405.1,91.68 405.54,90.9 405.99,90.12 406.43,89.36 406.88,88.6 407.32,87.85 407.77,87.11 408.21,86.38 408.66,85.65 409.1,84.93 409.54,84.22 409.99,83.52 410.43,82.83 410.88,82.15 411.32,81.47 411.77,80.81 412.21,80.15 412.66,79.5 413.1,78.87 413.55,78.24 413.99,77.62 414.44,77.01 414.88,76.41 415.33,75.81 415.77,75.23 416.22,74.66 416.66,74.1 417.11,73.55 417.55,73.01 417.99,72.47 418.44,71.95 418.88,71.44 419.33,70.94 419.77,70.45 420.22,69.97 420.66,69.51 421.11,69.05 421.55,68.6 422,68.17 422.44,67.75 422.89,67.33 423.33,66.93 423.78,66.54 424.22,66.17 424.67,65.8 425.11,65.44 425.55,65.1 426,64.77 426.44,64.45 426.89,64.15 427.33,63.85 427.78,63.57 428.22,63.3 428.67,63.05 429.11,62.8 429.56,62.57 430,62.35 430.45,62.15 430.89,61.96 431.34,61.78 431.78,61.61 432.23,61.46 432.67,61.32 433.12,61.2 433.56,61.08 434,60.99 434.45,60.9 434.89,60.83 435.34,60.78 435.78,60.73 436.23,60.71 436.67,60.69 437.12,60.69 437.56,60.71 438.01,60.74 438.45,60.78 438.9,60.84 439.34,60.91 439.79,61 440.23,61.11 440.68,61.22 441.12,61.36 441.56,61.51 442.01,61.67 442.45,61.85 442.9,62.05 443.34,62.26 443.79,62.48 444.23,62.73 444.68,62.99 445.12,63.26 445.57,63.55 446.01,63.86 446.46,64.18 446.9,64.52 447.35,64.88 447.79,65.25 448.24,65.64 448.68,66.04 449.13,66.46 449.57,66.9 450.01,67.36 450.46,67.83 450.9,68.32 451.35,68.83 451.79,69.35 452.24,69.9 452.68,70.45 453.13,71.03 453.57,71.63 454.02,72.24 454.46,72.87 454.91,73.52 455.35,74.18 455.8,74.86 456.24,75.57 456.69,76.29 457.13,77.02 457.57,77.78 458.02,78.56 458.46,79.35 458.91,80.16 459.35,80.99 459.8,81.84 460.24,82.71 460.69,83.59 461.13,84.5 461.58,85.42 462.02,86.37 462.47,87.33 462.91,88.31 463.36,89.31 463.8,90.34 464.25,91.38 464.69,92.44 465.13,93.52 465.58,94.61 466.02,95.73 466.47,96.87 466.91,98.03 467.36,99.21 467.8,100.41 468.25,101.63 468.69,102.87 469.14,104.12 469.58,105.4 470.03,106.7 470.47,108.02 470.92,109.36 471.36,110.73 471.81,112.11 472.25,113.51 472.7,114.93 473.14,116.38 473.58,117.84 474.03,119.33 474.47,120.84 474.92,122.37 475.36,123.92 475.81,125.49 476.25,127.08 476.7,128.69 477.14,130.33 477.59,131.99 478.03,133.66 478.48,135.36 478.92,137.08 479.37,138.83 479.81,140.59 480.26,142.38 480.7,144.19 481.14,146.02 481.59,147.87 482.03,149.75 482.48,151.64 482.92,153.56 483.37,155.51 483.81,157.47 484.26,159.46 484.7,161.46 485.15,163.49 485.59,165.55 486.04,167.62 486.48,169.72 486.93,171.85 487.37,173.99 487.82,176.16 488.26,178.35 488.71,180.56 489.15,182.8 489.59,185.05 490.04,187.34 490.48,189.64 490.93,191.97 491.37,194.32 491.82,196.7 492.06,198 492.26,196.91 492.71,194.48 493.15,192.04 493.6,189.57 494.04,187.08 494.49,184.56 494.93,182.03 495.38,179.46 495.82,176.88 496.27,174.27 496.71,171.63 497.15,168.98 497.6,166.3 498.04,163.59 498.49,160.86 498.93,158.11 499.38,155.33 499.82,152.53 500.27,149.71 500.71,146.86 501.16,143.98 501.6,141.09 502.05,138.17 502.49,135.22 502.94,132.25 503.38,129.25 503.83,126.24 504.27,123.19 504.72,120.12 505.16,117.03 505.6,113.92 506.05,110.77 506.49,107.61 506.94,104.42 507.38,101.2 507.83,97.96 508.27,94.7 508.72,91.41 509.16,88.1 509.61,84.76 510.05,81.39 510.5,78.01 510.94,74.59 511.39,71.15 511.83,67.69 512.28,64.2 512.72,60.69" fill="none" stroke="var(--ink)" stroke-linejoin="round" stroke-width="2.2"/>
<g text-anchor="middle" font-weight="600">
<circle cx="88.66" cy="198" r="4.3" stroke="var(--paper)" stroke-width="1.3"/><text x="88.66" y="220">1</text>
<circle cx="223.13" cy="198" r="4.3" stroke="var(--paper)" stroke-width="1.3"/><text x="223.13" y="220">2</text>
<circle cx="357.59" cy="198" r="4.3" stroke="var(--paper)" stroke-width="1.3"/><text x="357.59" y="220">4</text>
<circle cx="492.06" cy="198" r="4.3" stroke="var(--paper)" stroke-width="1.3"/><text x="492.06" y="220">8</text>
</g>
<text x="291" y="240" text-anchor="middle" fill="var(--muted)">Exponent + ½</text>
</g>
</svg>
<figcaption><strong>Fig. 2.</strong> Fitting one corner power. The curve shows the relative root mean square error for the four powers above. The dashed line marks its upper bound on the interval shown. The horizontal scale is logarithmic. Each dot is an exact fit.</figcaption>
</figure>

For $\nu=3/4$ the relative root mean square error is $33/3367$, just under one per cent. Repeating each exponent adds a factor of $\log r$ to the corresponding basis function. The next four functions therefore reduce the error by another factor of $33/3367$ in this example.

These logarithmic terms preserve rationality. Differentiating $\int_0^1 r^\nu\,dr=1/(\nu+1)$ with respect to $\nu$ gives

$$
\int_0^1 r^\nu\log r\,dr=-\frac{1}{(\nu+1)^2}.
$$

For rational $\nu>-1$ the result is rational, as are all higher derivatives. The energy integrals reduce to such moments. Consequently every determinant in the series is rational.

Fig. 2 concerns one radial power. For the full three-dimensional problem, the [convergence proof](cube-rational-array.pdf#page=18) establishes geometric decay of the error with the level. A separate estimate bounds the error at any given level.

## Certified bounds and computation

A trial potential gives an upper bound through its energy. To obtain a lower bound, we measure the residual of Laplace’s equation, including the contributions from the interfaces. A [weighted residual estimate](cube-rational-array.pdf#page=22) bounds the maximum further decrease in energy over all admissible potentials, including those outside the finite basis.

At level 2, for example, the resulting interval certifies two decimal places,

$$
0.65803884\le\kappa\le0.66067816.
$$

<figure style="width:min(100%,38rem);margin-inline:auto">
<svg viewBox="0 0 532 307" width="680" role="img" aria-label="Certified decimal places at measured levels from 2 to 48. Level 24 gives 100 places. Level 48 gives 205 places." style="max-width:100%;height:auto;font-family:inherit;font-variant-numeric:lining-nums tabular-nums">
<g font-size="18" fill="var(--ink)">
<text x="52" y="21" font-weight="600">Certified decimal places</text>
<g fill="var(--muted)" text-anchor="end">
<path d="M52 263H508" stroke="var(--rule)" stroke-width="1.25"/><text x="42" y="268">0</text>
<path d="M52 211H508" stroke="var(--rule)" stroke-width="1.25"/><text x="42" y="216">50</text>
<path d="M52 159H508" stroke="var(--rule)" stroke-width="1.25"/><text x="42" y="164">100</text>
<path d="M52 107H508" stroke="var(--rule)" stroke-width="1.25"/><text x="42" y="112">150</text>
<path d="M52 55H508" stroke="var(--rule)" stroke-width="1.25"/><text x="42" y="60">200</text>
</g>
<g fill="var(--muted)" text-anchor="middle">
<path d="M52 263v4" stroke="var(--muted)"/><text x="52" y="282">0</text>
<path d="M109 263v4" stroke="var(--muted)"/><text x="109" y="282">6</text>
<path d="M166 263v4" stroke="var(--muted)"/><text x="166" y="282">12</text>
<path d="M223 263v4" stroke="var(--muted)"/><text x="223" y="282">18</text>
<path d="M280 263v4" stroke="var(--muted)"/><text x="280" y="282" fill="var(--accent)" font-weight="600">24</text>
<path d="M337 263v4" stroke="var(--muted)"/><text x="337" y="282">30</text>
<path d="M394 263v4" stroke="var(--muted)"/><text x="394" y="282">36</text>
<path d="M451 263v4" stroke="var(--muted)"/><text x="451" y="282">42</text>
<path d="M508 263v4" stroke="var(--muted)"/><text x="508" y="282" fill="var(--accent)" font-weight="600">48</text>
<text x="280" y="302">Level</text>
</g>
<path d="M52 159H280V263 M508 263V49.8" fill="none" stroke="var(--accent)" stroke-dasharray="5 4" stroke-width="1.5"/>
<polyline points="71,260.92 80.5,256.76 109,244.28 137.5,230.76 166,215.16 194.5,200.6 223,188.12 251.5,173.56 270.5,164.2 280,159 289.5,154.84 308.5,146.52 337,131.96 356,122.6 394,110.12 413,104.92 432,100.76 508,49.8" fill="none" stroke="var(--ink)" stroke-width="2.3" stroke-linejoin="round"/>
<g stroke="var(--paper)" stroke-width="1.4">
<circle cx="71" cy="260.92" r="3.7"/>
<circle cx="80.5" cy="256.76" r="3.7"/>
<circle cx="109" cy="244.28" r="3.7"/>
<circle cx="137.5" cy="230.76" r="3.7"/>
<circle cx="166" cy="215.16" r="3.7"/>
<circle cx="194.5" cy="200.6" r="3.7"/>
<circle cx="223" cy="188.12" r="3.7"/>
<circle cx="251.5" cy="173.56" r="3.7"/>
<circle cx="270.5" cy="164.2" r="3.7"/>
<circle cx="280" cy="159" r="5.6" fill="var(--accent)"/>
<circle cx="289.5" cy="154.84" r="3.7"/>
<circle cx="308.5" cy="146.52" r="3.7"/>
<circle cx="337" cy="131.96" r="3.7"/>
<circle cx="356" cy="122.6" r="3.7"/>
<circle cx="394" cy="110.12" r="3.7"/>
<circle cx="413" cy="104.92" r="3.7"/>
<circle cx="432" cy="100.76" r="3.7"/>
<circle cx="508" cy="49.8" r="5.6" fill="var(--accent)"/>
</g>
<g fill="var(--accent)" text-anchor="end" font-weight="600">
<text x="270" y="149">100 places</text>
<text x="500" y="40.8">205 places</text>
</g>
</g>
</svg>
<figcaption><strong>Fig. 3.</strong> Each dot gives the largest number of decimal places certified in that run. The line joins measured levels. The dashed guides mark levels 24 and 48. Level 1 gave no certified decimal places.</figcaption>
</figure>

The [numerical basis](cube-rational-array.pdf#page=16) combines radial Müntz–Legendre polynomials with [Jacobi and Legendre polynomials](#jacobi) in the edge and angular coordinates. Differences of successive radial modes give short differentiation formulas. The resulting banded matrices let us work with 70 488 432 independent coefficients at level 48.

At level 48 we store the potential with 416 fractional bits and refine it with mixed-precision conjugate gradient iterations. Between corrections, CUDA kernels evaluate the residual products exactly modulo 27-bit primes. This adapts the Chinese remainder technique of [Ozaki Scheme II](#ozaki) to banded matrices. Integer arithmetic also gives the final bounds.

The table lists selected runs on an NVIDIA RTX 4080 with an Intel Core i9-13900K. The measured times include setup and verification. Level 48 also includes field export. [Table 9 of the paper](cube-rational-array.pdf#page=29) gives the full process times for all recorded levels.

| Level | Places | Seconds |
|---:|---:|---:|
| 1 | none | 0.593 |
| 2 | 2 | 0.576 |
| 15 | 60 | 1.709 |
| **24** | **100** | **7.466** |
| 40 | 156 | 57.402 |
| **48** | **205** | **567.266** |

At level 48 the interval has width about $2.05\times10^{-206}$. An independent CPU check of the saved potential took 42.523 seconds and confirmed [205 certified decimal places](kappa205.txt).

## References

1. <span id="fichera">G. Fichera.</span> [Asymptotic behaviour of the electric field and density of the electric charge in the neighbourhood of singular points of a conducting surface](https://doi.org/10.1070/RM1975v030n03ABEH001413). *Russian Mathematical Surveys* **30** (3), 107–127 (1975). Historical accounts on p. 108.
2. <span id="reitan">D. K. Reitan and T. J. Higgins.</span> [Calculation of the electrical capacitance of a cube](https://doi.org/10.1063/1.1699929). *Journal of Applied Physics* **22**, 223–226 (1951).
3. <span id="parr">W. E. Parr.</span> [Upper and lower bounds for the capacitance of the regular solids](https://doi.org/10.1137/0109030). *Journal of the Society for Industrial and Applied Mathematics* **9**, 334–386 (1961).
4. <span id="wintle">H. J. Wintle.</span> [The capacitance of the cube and square plate by random walk methods](https://doi.org/10.1016/j.elstat.2004.04.005). *Journal of Electrostatics* **62**, 51–62 (2004).
5. <span id="helsing">J. Helsing and K.-M. Perfekt.</span> [On the polarizability and capacitance of the cube](https://doi.org/10.1016/j.acha.2012.07.006). *Applied and Computational Harmonic Analysis* **34**, 445–468 (2013). [Preprint, Table 1](https://arxiv.org/pdf/1203.5997#page=29).
6. <span id="ramm">A. G. Ramm.</span> [*Wave Scattering by Small Bodies of Arbitrary Shapes*](https://doi.org/10.1142/5765). World Scientific (2005). [Chapters 2–3, Theorem 3.1](https://www.math.ksu.edu/~ramm/papers/476.pdf#page=44).
7. <span id="betcke">T. Betcke, A. Haberl and D. Praetorius.</span> [Adaptive boundary element methods for the computation of the electrostatic capacity on complex polyhedra](https://doi.org/10.1016/j.jcp.2019.07.036). *Journal of Computational Physics* **397**, 108837 (2019). [Preprint, Proposition 4 and Corollary 8](https://arxiv.org/abs/1901.08393).
8. <span id="shell">H. Abraham, Fable 5.2 and GPT-6.2 Astra.</span> [The capacitance of a cube](https://ahrvoje.github.io/blog/cube/). 22 November 2026, Part I and Appendix A. [doi:10.5281/zenodo.24722092](https://doi.org/10.5281/zenodo.24722092).
9. <span id="ritz">W. Ritz.</span> [Über eine neue Methode zur Lösung gewisser Variationsprobleme der mathematischen Physik](https://doi.org/10.1515/crll.1909.135.1). *Journal für die reine und angewandte Mathematik* **135**, 1–61 (1909).
10. <span id="borwein">P. Borwein, T. Erdélyi and J. Zhang.</span> [Müntz systems and orthogonal Müntz-Legendre polynomials](https://doi.org/10.1090/S0002-9947-1994-1227091-4). *Transactions of the American Mathematical Society* **342**, 523–542 (1994).
11. <span id="coneexp">D. Kriventsov and Z. Li.</span> [Asymptotic expansions for harmonic functions at conical boundary points](https://arxiv.org/abs/2307.10517). arXiv:2307.10517 (2023), equation (1.2).
12. <span id="jacobi">NIST Digital Library of Mathematical Functions.</span> [Differential equations for classical orthogonal polynomials](https://dlmf.nist.gov/18.8), Section 18.8.
13. <span id="cheb">L. N. Trefethen.</span> [Chebfun and approximation theory](https://www.chebfun.org/docs/guide/guide04.html). *Chebfun Guide*, Chapter 4 (2009, revised 2019).
14. <span id="ozaki">K. Ozaki, Y. Uchino and T. Imamura.</span> [Ozaki Scheme II: A GEMM-oriented emulation of floating-point matrix multiplication using an integer modular technique](https://arxiv.org/abs/2504.08009). arXiv:2504.08009 (2025).
