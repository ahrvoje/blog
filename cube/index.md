---
title: The capacitance of a cube
date: 2026-11-22
author: Hrvoje Abraham, Fable 5.2, GPT-6.2 Astra
doi: 10.5281/zenodo.24722092
---

The capacitance of a metal cube of side $s$ is $4\pi\varepsilon_0 s$ times a fixed number $\kappa$. In the units used here, $\kappa$ is the charge needed to hold a unit cube at unit potential. My estimate is

$$
\small
\begin{gathered}
C_{\rm cube} = 4\pi\varepsilon_0 s\,\kappa,\\
\begin{aligned}
\kappa \approx 0.&660\,678\,154\,099\,567\,999\,156\,290\,145\,458\\
&399\,859\,553\,181\,766\,132\,592\,953\,444\,905 .
\end{aligned}
\end{gathered}
$$

Three meshes give this estimate when rounded to 60 decimal places. They use 105, 108 and 114 nodes per interval on 68, 70 and 74 layers, respectively.

The first three parts estimate the capacitance from the energy of a trial charge. Part III gives the same 26-place rounding. Part IV uses a 16 GB GeForce RTX 4080 to evaluate Ramm’s integral. [Technical paper (PDF)](cube_capacitance.pdf)

The energy principle. Put any trial charge into the cube. Twice its total charge minus its Coulomb energy is a lower bound on $\kappa$, and the gap to $\kappa$ is the energy of the charge error. This is Gauss’s minimum-energy principle. Each of the first three parts looks for the trial charge with the largest bound.

[Part I](#part-i-an-algebraic-series-for-the-capacitance) is an algebraic infinite series. The trial charge is on nested spherical shells. Each new shell adds one positive term, and the sum of all terms is $\kappa$. Each term is an algebraic number: it comes from rational numbers by arithmetic and square roots, with no integral. The series is too slow for decimals. After 299 593 terms the error is $0.0057$.

[Part II](#part-ii-twenty-decimals-from-charge-on-the-faces) is a numerical hunt for decimals. The trial charge is on rectangular patches on the faces, with a polynomial density on each patch. The patches become thin near the edges, where the density grows without bound. A dense Cholesky solver gives 18 decimals. A matrix-free conjugate gradient solver gives 20.

[Part III](#part-iii-twenty-six-decimals-on-a-graphics-card) moves the solver to a graphics card. The same solver does its matrix products with 8-bit integers, exactly, by the Ozaki scheme II. Six finer meshes measure their own error and give 26 decimals. The solver takes 4 minutes for a mesh of 100 000 unknowns.

[Part IV](#part-iv-ramm-s-iteration-on-the-cube) starts with one unit of charge spread evenly over the surface. Ramm’s iteration approaches the distribution that makes the potential constant. The reciprocal of that potential is the capacitance. The finest run used 71 166 096 potential values. Its solver took 1 hour, 14 minutes and 26 seconds.

## A lower bound on the capacitance of the cube

How much charge does it take to hold a unit cube at potential 1? In units where a point charge $q$ produces potential $q/r$ at distance $r$, the answer is the normalized capacitance $\kappa$. Let $\mu$ denote the equilibrium charge distribution. It tells us where the charge lies on the surface. Its total is $\kappa$, and its density grows without bound at the edges and corners.

Parts I–III use **Gauss’s minimum-energy principle for charge**, a form of Thomson’s principle. For a fixed amount of charge on an isolated conductor, the equilibrium distribution has the least Coulomb energy. Here the potential is fixed at 1 and the total charge is unknown. The same principle then gives a lower bound on $\kappa$ for each trial charge distribution. [Gauss (1840), §§30–32](https://textgridrep.org/browse/4bj80.0) and [Pólya and Szegő (1951), §2.8](https://books.google.com/books?id=HWc8gFW2XXgC&pg=PA55)

Choose a trial charge distribution $\nu$ in the cube or on its surface. Write $q(\nu)$ for its total charge. For the energy $E(\nu)$, use the Coulomb integral below. It counts each pair of charges in both orders, so it is twice the usual electrostatic energy.

$$
E(\nu)=\iint\frac{d\nu(x)\,d\nu(y)}{|x-y|}.
$$

For any such trial distribution with finite energy, twice its total charge minus its energy gives a **lower bound on the normalized cube capacitance**. Write $B(\nu)$ for this bound.

$$
B(\nu)=2q(\nu)-E(\nu)\le\kappa.
$$

<span id="capacitance-error">How far below the true capacitance is the bound?</span> Subtract the trial distribution $\nu$ from the equilibrium distribution $\mu$. The **Coulomb energy norm** of this charge error is the square root of its energy. The capacitance gap is exactly the square of that norm,

$$
\begin{aligned}
\kappa-B(\nu)&=E(\mu-\nu)\\
             &=\lVert\mu-\nu\rVert_E^2.
\end{aligned}
$$

To see why, expand $E(\mu-\nu)$. The equilibrium distribution produces potential 1 throughout the cube, so its interaction energy with the trial distribution is $q(\nu)$, and its own energy is $\kappa$. The expansion gives $\kappa-2q(\nu)+E(\nu)$. Halving the energy norm of the charge error therefore cuts the capacitance gap by a factor of four. Betcke, Haberl and Praetorius prove the corresponding identity for Galerkin surface charges in their normalization. [Proposition 4, Eq. (17) (2019)](https://arxiv.org/pdf/1901.08393#page=9)

To bring the bound closer to $\kappa$, choose $N$ fixed charge distributions and vary how much of each goes into the trial distribution. Write $\sigma_j$ for the shape of distribution $j$ and $c_j$ for its weight. The trial distribution is their weighted sum,

$$
\nu=\sum_{j=0}^{N-1} c_j\,\sigma_j.
$$

For example, if $\sigma_j$ spreads one unit of charge uniformly over a shell, then $c_j$ is the total charge assigned to that shell. Which weights give the largest $B(\nu)$? Let $G_{ij}$ be the interaction energy of shapes $\sigma_i$ and $\sigma_j$, and let $b_i$ be the total charge of $\sigma_i$. The weights form the vector $c$ that solves $Gc=b$. At this solution the lower bound equals the total trial charge $b^{\mathsf T}c$.

[Part I](#part-i-an-algebraic-series-for-the-capacitance) uses this bound twice. Nested shells give an increasing sequence of lower bounds. Using only the outer shells gives a cheaper sequence of bounds to extrapolate. The extrapolated estimate can exceed $\kappa$. [Part II](#part-ii-twenty-decimals-from-charge-on-the-faces) places charge on surface patches and uses a finite Gaussian sum to approximate the Coulomb interaction. Dense Cholesky factorization maximizes the resulting discrete form of $B$. Conjugate gradient approaches the same maximum step by step. Part III keeps the trial charge and the solver of Part II and does the matrix products with exact integer arithmetic on a graphics card, for finer meshes. I vary the mesh and the Gaussian sum to estimate the remaining error in $\kappa$.

## Part I. An algebraic series for the capacitance

### One new shell, one new term

A uniformly charged spherical shell has a useful property. Outside it, the potential is exactly that of a point charge at its centre. Inside, the potential is constant. Newton's shell theorem therefore gives the interaction of any two shells in closed form, even when they overlap.

Start with the inscribed shell of radius $1/2$. If it carries charge $c$, its surface potential is $2c$ and its energy is $2c^2$. The lower bound $2c-2c^2$ is largest at $c=1/2$. This one shell already gives $\kappa\ge 1/2$.

Now divide the cube into $n^3$ cells and put a shell of radius $1/(2n)$ at each cell centre. Keep the shells from all grids $n=1,2,4,8,\ldots$. Each fixed shell shape has unit charge, so every entry of $b$ is 1. Solving $Gc=b$ assigns charge $c_j$ to shell $j$ so that the average potential on every shell is 1.

<figure>
<svg viewBox="0 0 720 358" width="720" role="img" aria-label="Left: nested spherical shells of the grids 1, 2 and 4 in a cube. Right: the shells of the outer layer of the grid 8, each with a point charge at its centre." style="max-width:100%;height:auto;font-family:inherit">
<g fill="none" stroke-width="1.4">
<rect x="30.0" y="20.0" width="280.0" height="280.0" stroke="var(--ink)" stroke-width="2"/>
<circle cx="65.0" cy="55.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="65.0" cy="125.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="65.0" cy="195.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="65.0" cy="265.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="135.0" cy="55.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="135.0" cy="125.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="135.0" cy="195.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="135.0" cy="265.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="205.0" cy="55.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="205.0" cy="125.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="205.0" cy="195.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="205.0" cy="265.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="275.0" cy="55.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="275.0" cy="125.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="275.0" cy="195.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="275.0" cy="265.0" r="35.0" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.0"/>
<circle cx="100.0" cy="90.0" r="70.0" stroke="var(--accent)" fill="var(--accent)" fill-opacity="0.0"/>
<circle cx="100.0" cy="230.0" r="70.0" stroke="var(--accent)" fill="var(--accent)" fill-opacity="0.0"/>
<circle cx="240.0" cy="90.0" r="70.0" stroke="var(--accent)" fill="var(--accent)" fill-opacity="0.0"/>
<circle cx="240.0" cy="230.0" r="70.0" stroke="var(--accent)" fill="var(--accent)" fill-opacity="0.0"/>
<circle cx="170.0" cy="160.0" r="140.0" stroke="var(--ink)" fill="var(--ink)" fill-opacity="0.0"/>
<rect x="410.0" y="20.0" width="280.0" height="280.0" stroke="var(--ink)" stroke-width="2"/>
<circle cx="427.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="427.5" cy="72.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="72.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="427.5" cy="107.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="107.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="427.5" cy="142.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="142.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="427.5" cy="177.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="177.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="427.5" cy="212.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="212.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="427.5" cy="247.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="247.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="427.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="427.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="462.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="462.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="462.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="462.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="497.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="497.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="497.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="497.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="532.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="532.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="532.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="532.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="567.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="567.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="567.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="567.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="602.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="602.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="602.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="602.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="637.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="637.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="637.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="637.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="37.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="37.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="72.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="72.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="107.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="107.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="142.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="142.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="177.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="177.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="212.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="212.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="247.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="247.5" r="2.2" fill="var(--accent)" stroke="none"/>
<circle cx="672.5" cy="282.5" r="17.5" stroke="var(--code-function)" fill="var(--code-function)" fill-opacity="0.10"/>
<circle cx="672.5" cy="282.5" r="2.2" fill="var(--accent)" stroke="none"/>
<line x1="427.5" y1="107.5" x2="532.5" y2="282.5" stroke="var(--muted)" stroke-dasharray="5 4"/>
</g>
<g fill="var(--ink)" font-size="17" text-anchor="middle">
<text x="510.0" y="195.0" fill="var(--muted)" font-style="italic">1/d</text>
<text x="170.0" y="328.0">all shells of the grids 1, 2, 4, …</text>
<text x="170.0" y="349.0" fill="var(--muted)" font-size="15">each new shell adds one term to the series</text>
<text x="550.0" y="328.0">outer layer of one grid, here n = 8</text>
<text x="550.0" y="349.0" fill="var(--muted)" font-size="15">outside, a shell acts as a point charge</text>
</g>
</svg>
<figcaption>Trial charges in a cross-section of the cube. Left: the nested family that gives the series. Right: the cheaper family that keeps only the shells next to the surface.</figcaption>
</figure>

Order the shells by grid, and in a grid by position. The matrix $G$ of the first $N$ shells is the top left corner of the matrix of the first $N+1$ shells. Its Cholesky factor $G = LL^{\mathsf T}$ has the same property, and with $z = L^{-1}\mathbf 1$

$$
\small
\begin{aligned}
\kappa_N &= \lVert L^{-1}\mathbf 1\rVert^2 = \sum_{j=0}^{N-1} z_j^2,\\
\kappa &= \sum_{j=0}^{\infty} z_j^2 .
\end{aligned}
$$

To get the next partial sum, keep the old Cholesky factor, compute one new row from the shell energies, and solve that row for $z_j$. Start at zero and add $z_j^2$ each time. The inscribed sphere contributes $1/2$. The next shell contributes about $0.002604$. All centres and radii are rational, and the shell energies and Cholesky rows use only arithmetic and square roots. This is what makes the terms algebraic. [Recursion and first two terms](#a-the-shell-recursion)

Why do the partial sums approach the cube capacitance $\kappa$? Let $\nu_N$ be the charge distribution obtained by fitting the weights of the first $N$ shells. Its bound $B(\nu_N)$ is the partial sum $\kappa_N$. For these shells, the [capacitance error formula](#capacitance-error) reads

$$
\begin{aligned}
\kappa-\kappa_N&=E(\mu-\nu_N)\\
               &=\lVert\mu-\nu_N\rVert_E^2.
\end{aligned}
$$

The right side is the Coulomb energy of the difference between the true surface charge and the fitted shell charge. To see why it tends to zero, first move the equilibrium charge slightly inward and smooth it. A small enough displacement and smoothing radius make the energy norm of this change arbitrarily small. Next put each cell’s share of the smoothed charge on its inscribed shell. A fine enough grid makes this second change arbitrarily small in the same norm. The fitted shell weights minimize the energy of the total charge error, so they do at least as well as the weights just constructed. The gap $\kappa-\kappa_N$ therefore tends to zero.

The table gives the partial sum after the last shell on each grid.

| Grid | Terms | Partial sum | Error |
|---:|---:|:---|:---|
| 1 | 1 | 0.500000000 | 0.16 |
| 2 | 9 | 0.526938289 | 0.13 |
| 4 | 73 | 0.586840900 | 0.074 |
| 8 | 585 | 0.620510985 | 0.040 |
| 16 | 4 681 | 0.639356611 | 0.021 |
| 32 | 37 449 | 0.649547183 | 0.011 |
| 64 | 299 593 | 0.654930553 | 0.0057 |

From grid 32 to grid 64 the term count grows from 37 449 to 299 593, and the error only falls from 0.011 to 0.0057. At that rate, 20 decimals would take about $10^{59}$ terms. Can the shell calculations already in hand tell us more about the limit?

### Accelerating the shell calculation

Most shells lie inside the cube, but the equilibrium charge is on its surface. For an estimate of the limit, keep only the outer layer of each grid, as on the right of the shell figure. Call its value $Q_n$. Each new grid starts afresh. The raw $Q_n$ are variational lower bounds, whereas the partial sums above keep all earlier shells.

$$
\begin{gathered}
Q_n = \frac1n\,\mathbf 1^{\mathsf T}M^{-1}\mathbf 1,\\
M_{kk}=2,\qquad M_{k\ell}=\frac{1}{|k-\ell|}\quad(k\ne\ell),
\end{gathered}
$$

where $k$ and $\ell$ are integer cell positions. The cube has 48 symmetries, so the system has one unknown for each orbit of cells: 8 256 unknowns for the 390 152 shells of $n = 256$.

| $n$ | Shells | $Q_n$ | Error |
|---:|---:|:---|:---|
| 16 | 1 352 | 0.638074892611 | 0.023 |
| 32 | 5 768 | 0.648744830566 | 0.012 |
| 64 | 23 816 | 0.654459967974 | 0.0062 |
| 128 | 96 776 | 0.657468745801 | 0.0032 |
| 256 | 390 152 | 0.659033442870 | 0.0016 |
| 512 | 1 566 728 | 0.659839854768 | 0.00084 |

The error is close to $0.43/n$ on the finer grids. Doubling $n$ cuts that leading error in half. Thus $2Q_{2n}-Q_n$ cancels it. Richardson extrapolation repeats that operation for other powers of $1/n$. Here is the whole calculation for a finest grid of 256.

1. Start with the five entries $Q_{16},Q_{32},Q_{64},Q_{128},Q_{256}$, in that order.
2. Take each adjacent pair, coarse value $a$ and fine value $b$. Replace it with $(2^p b-a)/(2^p-1)$. If the leading error is proportional to $n^{-p}$, it cancels.
3. Use the new list for the next pass. Take $p=1,4/3,5/3,2$ in turn. Five inputs leave four, then three, then two, then one estimate.

| Pass | Power | Estimate |
|---:|:---:|---:|
| Input | — | 0.65903344 |
| 1 | 1 | 0.66059814 |
| 2 | 4/3 | 0.66067750 |
| 3 | 5/3 | 0.66067796 |
| 4 | 2 | 0.66067827 |

Read down the last column. The raw grid of 256 gives $0.65903344$. Four passes give $0.66067827$, about $1.2\cdot10^{-7}$ above the result in Part II. Starting one grid later, with 32 through 512, gives $0.66067819$, about $3\cdot10^{-8}$ high. An extrapolated value can overshoot. The first two powers are clear in the data. The later powers are harder to distinguish, and further passes gave about eight digits.

Near an edge the charge density grows like $d^{-1/3}$, where $d$ is the distance to the edge. The corners add another singular power. A shell narrow enough to follow the density at distance $d$ also spans only about $d$ along the edge. This is the reason to change the shape of the trial charge.

## Part II. Twenty decimals from charge on the faces

### The Galerkin boundary element method

Where should a fixed number of unknowns go? The [capacitance error formula](#capacitance-error) gives the mesh its objective. Fit the surface charge so that the Coulomb energy of the charge error is as small as possible. If one region accounts for most of the error, a better fit there does more for the capacitance than further refinement where the fit is already good. I therefore aim to equalise the estimated error across patches. This strategy is called *error equidistribution*. In a finite-element approximation model it gives a near-optimal mesh for a fixed number of elements. [Babuška and Rheinboldt (1978)](https://doi.org/10.1137/0715049) and [Bonito et al. (2024), Eq. (3.24)](https://doi.org/10.1017/S0962492924000011)

Two choices work together. The $\tanh$ map makes the rectangular patches shrink by nearly the same factor from one layer to the next near an edge. At distance $d$ from the edge, a narrow patch resolves the $d^{-1/3}$ rise in density and can still extend a long way along the edge. The polynomial degree is highest on the broad central patches and falls toward the edge. A narrow edge layer carries little total charge, so a larger relative error there can have the same effect as a smaller one in the centre. Choosing both patch width $h$ and degree $p$ gives the method its name, the $hp$ boundary element method. [Heuer, Maischak and Stephan on geometric meshes and variable degree](https://link.springer.com/article/10.1007/s002119900082)

<figure>
<svg viewBox="0 0 720 358" width="720" role="img" aria-label="Left: a face of the cube divided into rectangular patches that become thin near the edges. Right: the charge density across the face, which grows without limit at the edges." style="max-width:100%;height:auto;font-family:inherit">
<g fill="none" stroke-width="1">
<rect x="30.0" y="20.0" width="0.4" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="20.4" width="0.4" height="0.8" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="21.1" width="0.4" height="2.3" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="23.4" width="0.4" height="6.6" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="30.0" width="0.4" height="18.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="47.9" width="0.4" height="42.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="89.9" width="0.4" height="70.1" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="160.0" width="0.4" height="0.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="160.0" width="0.4" height="70.1" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="230.1" width="0.4" height="42.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="272.1" width="0.4" height="18.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="290.0" width="0.4" height="6.6" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="296.6" width="0.4" height="2.3" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="298.9" width="0.4" height="0.8" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.0" y="299.6" width="0.4" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.4" y="20.0" width="0.8" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="30.4" y="20.4" width="0.8" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="21.1" width="0.8" height="2.3" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="23.4" width="0.8" height="6.6" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="30.0" width="0.8" height="18.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="47.9" width="0.8" height="42.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="89.9" width="0.8" height="70.1" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="160.0" width="0.8" height="0.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="160.0" width="0.8" height="70.1" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="230.1" width="0.8" height="42.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="272.1" width="0.8" height="18.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="290.0" width="0.8" height="6.6" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="296.6" width="0.8" height="2.3" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="298.9" width="0.8" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="30.4" y="299.6" width="0.8" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="31.1" y="20.0" width="2.3" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="31.1" y="20.4" width="2.3" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="31.1" y="21.1" width="2.3" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="23.4" width="2.3" height="6.6" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="30.0" width="2.3" height="18.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="47.9" width="2.3" height="42.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="89.9" width="2.3" height="70.1" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="160.0" width="2.3" height="0.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="160.0" width="2.3" height="70.1" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="230.1" width="2.3" height="42.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="272.1" width="2.3" height="18.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="290.0" width="2.3" height="6.6" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="296.6" width="2.3" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="31.1" y="298.9" width="2.3" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="31.1" y="299.6" width="2.3" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="33.4" y="20.0" width="6.6" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="33.4" y="20.4" width="6.6" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="33.4" y="21.1" width="6.6" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="33.4" y="23.4" width="6.6" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="30.0" width="6.6" height="18.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="47.9" width="6.6" height="42.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="89.9" width="6.6" height="70.1" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="160.0" width="6.6" height="0.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="160.0" width="6.6" height="70.1" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="230.1" width="6.6" height="42.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="272.1" width="6.6" height="18.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="290.0" width="6.6" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="33.4" y="296.6" width="6.6" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="33.4" y="298.9" width="6.6" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="33.4" y="299.6" width="6.6" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="40.0" y="20.0" width="18.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="40.0" y="20.4" width="18.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="40.0" y="21.1" width="18.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="40.0" y="23.4" width="18.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="40.0" y="30.0" width="18.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="40.0" y="47.9" width="18.0" height="42.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="40.0" y="89.9" width="18.0" height="70.1" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="40.0" y="160.0" width="18.0" height="0.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="40.0" y="160.0" width="18.0" height="70.1" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="40.0" y="230.1" width="18.0" height="42.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="40.0" y="272.1" width="18.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="40.0" y="290.0" width="18.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="40.0" y="296.6" width="18.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="40.0" y="298.9" width="18.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="40.0" y="299.6" width="18.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="57.9" y="20.0" width="42.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="57.9" y="20.4" width="42.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="57.9" y="21.1" width="42.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="57.9" y="23.4" width="42.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="57.9" y="30.0" width="42.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="57.9" y="47.9" width="42.0" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="57.9" y="89.9" width="42.0" height="70.1" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="57.9" y="160.0" width="42.0" height="0.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="57.9" y="160.0" width="42.0" height="70.1" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="57.9" y="230.1" width="42.0" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="57.9" y="272.1" width="42.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="57.9" y="290.0" width="42.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="57.9" y="296.6" width="42.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="57.9" y="298.9" width="42.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="57.9" y="299.6" width="42.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="99.9" y="20.0" width="70.1" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="99.9" y="20.4" width="70.1" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="99.9" y="21.1" width="70.1" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="99.9" y="23.4" width="70.1" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="99.9" y="30.0" width="70.1" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="99.9" y="47.9" width="70.1" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="99.9" y="89.9" width="70.1" height="70.1" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="99.9" y="160.0" width="70.1" height="0.0" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="99.9" y="160.0" width="70.1" height="70.1" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="99.9" y="230.1" width="70.1" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="99.9" y="272.1" width="70.1" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="99.9" y="290.0" width="70.1" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="99.9" y="296.6" width="70.1" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="99.9" y="298.9" width="70.1" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="99.9" y="299.6" width="70.1" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="170.0" y="20.0" width="0.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="170.0" y="20.4" width="0.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="170.0" y="21.1" width="0.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="170.0" y="23.4" width="0.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="170.0" y="30.0" width="0.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="170.0" y="47.9" width="0.0" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="170.0" y="89.9" width="0.0" height="70.1" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="170.0" y="160.0" width="0.0" height="0.0" fill="var(--code-function)" fill-opacity="0.24" stroke="none"/>
<rect x="170.0" y="160.0" width="0.0" height="70.1" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="170.0" y="230.1" width="0.0" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="170.0" y="272.1" width="0.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="170.0" y="290.0" width="0.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="170.0" y="296.6" width="0.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="170.0" y="298.9" width="0.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="170.0" y="299.6" width="0.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="170.0" y="20.0" width="70.1" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="170.0" y="20.4" width="70.1" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="170.0" y="21.1" width="70.1" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="170.0" y="23.4" width="70.1" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="170.0" y="30.0" width="70.1" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="170.0" y="47.9" width="70.1" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="170.0" y="89.9" width="70.1" height="70.1" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="170.0" y="160.0" width="70.1" height="0.0" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="170.0" y="160.0" width="70.1" height="70.1" fill="var(--code-function)" fill-opacity="0.21" stroke="none"/>
<rect x="170.0" y="230.1" width="70.1" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="170.0" y="272.1" width="70.1" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="170.0" y="290.0" width="70.1" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="170.0" y="296.6" width="70.1" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="170.0" y="298.9" width="70.1" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="170.0" y="299.6" width="70.1" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="240.1" y="20.0" width="42.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="240.1" y="20.4" width="42.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="240.1" y="21.1" width="42.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="240.1" y="23.4" width="42.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="240.1" y="30.0" width="42.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="240.1" y="47.9" width="42.0" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="240.1" y="89.9" width="42.0" height="70.1" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="240.1" y="160.0" width="42.0" height="0.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="240.1" y="160.0" width="42.0" height="70.1" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="240.1" y="230.1" width="42.0" height="42.0" fill="var(--code-function)" fill-opacity="0.18" stroke="none"/>
<rect x="240.1" y="272.1" width="42.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="240.1" y="290.0" width="42.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="240.1" y="296.6" width="42.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="240.1" y="298.9" width="42.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="240.1" y="299.6" width="42.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="282.1" y="20.0" width="18.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="282.1" y="20.4" width="18.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="282.1" y="21.1" width="18.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="282.1" y="23.4" width="18.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="282.1" y="30.0" width="18.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="282.1" y="47.9" width="18.0" height="42.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="282.1" y="89.9" width="18.0" height="70.1" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="282.1" y="160.0" width="18.0" height="0.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="282.1" y="160.0" width="18.0" height="70.1" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="282.1" y="230.1" width="18.0" height="42.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="282.1" y="272.1" width="18.0" height="18.0" fill="var(--code-function)" fill-opacity="0.15" stroke="none"/>
<rect x="282.1" y="290.0" width="18.0" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="282.1" y="296.6" width="18.0" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="282.1" y="298.9" width="18.0" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="282.1" y="299.6" width="18.0" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="300.0" y="20.0" width="6.6" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="300.0" y="20.4" width="6.6" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="300.0" y="21.1" width="6.6" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="300.0" y="23.4" width="6.6" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="30.0" width="6.6" height="18.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="47.9" width="6.6" height="42.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="89.9" width="6.6" height="70.1" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="160.0" width="6.6" height="0.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="160.0" width="6.6" height="70.1" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="230.1" width="6.6" height="42.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="272.1" width="6.6" height="18.0" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="290.0" width="6.6" height="6.6" fill="var(--code-function)" fill-opacity="0.12" stroke="none"/>
<rect x="300.0" y="296.6" width="6.6" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="300.0" y="298.9" width="6.6" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="300.0" y="299.6" width="6.6" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="306.6" y="20.0" width="2.3" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="306.6" y="20.4" width="2.3" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="306.6" y="21.1" width="2.3" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="23.4" width="2.3" height="6.6" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="30.0" width="2.3" height="18.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="47.9" width="2.3" height="42.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="89.9" width="2.3" height="70.1" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="160.0" width="2.3" height="0.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="160.0" width="2.3" height="70.1" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="230.1" width="2.3" height="42.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="272.1" width="2.3" height="18.0" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="290.0" width="2.3" height="6.6" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="296.6" width="2.3" height="2.3" fill="var(--code-function)" fill-opacity="0.09" stroke="none"/>
<rect x="306.6" y="298.9" width="2.3" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="306.6" y="299.6" width="2.3" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="308.9" y="20.0" width="0.8" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="308.9" y="20.4" width="0.8" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="21.1" width="0.8" height="2.3" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="23.4" width="0.8" height="6.6" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="30.0" width="0.8" height="18.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="47.9" width="0.8" height="42.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="89.9" width="0.8" height="70.1" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="160.0" width="0.8" height="0.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="160.0" width="0.8" height="70.1" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="230.1" width="0.8" height="42.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="272.1" width="0.8" height="18.0" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="290.0" width="0.8" height="6.6" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="296.6" width="0.8" height="2.3" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="298.9" width="0.8" height="0.8" fill="var(--code-function)" fill-opacity="0.06" stroke="none"/>
<rect x="308.9" y="299.6" width="0.8" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="20.0" width="0.4" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="20.4" width="0.4" height="0.8" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="21.1" width="0.4" height="2.3" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="23.4" width="0.4" height="6.6" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="30.0" width="0.4" height="18.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="47.9" width="0.4" height="42.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="89.9" width="0.4" height="70.1" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="160.0" width="0.4" height="0.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="160.0" width="0.4" height="70.1" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="230.1" width="0.4" height="42.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="272.1" width="0.4" height="18.0" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="290.0" width="0.4" height="6.6" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="296.6" width="0.4" height="2.3" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="298.9" width="0.4" height="0.8" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<rect x="309.6" y="299.6" width="0.4" height="0.4" fill="var(--code-function)" fill-opacity="0.03" stroke="none"/>
<line x1="30.0" y1="20.0" x2="30.0" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="20.0" x2="310.0" y2="20.0" stroke="var(--code-function)"/>
<line x1="30.4" y1="20.0" x2="30.4" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="20.4" x2="310.0" y2="20.4" stroke="var(--code-function)"/>
<line x1="31.1" y1="20.0" x2="31.1" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="21.1" x2="310.0" y2="21.1" stroke="var(--code-function)"/>
<line x1="33.4" y1="20.0" x2="33.4" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="23.4" x2="310.0" y2="23.4" stroke="var(--code-function)"/>
<line x1="40.0" y1="20.0" x2="40.0" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="30.0" x2="310.0" y2="30.0" stroke="var(--code-function)"/>
<line x1="57.9" y1="20.0" x2="57.9" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="47.9" x2="310.0" y2="47.9" stroke="var(--code-function)"/>
<line x1="99.9" y1="20.0" x2="99.9" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="89.9" x2="310.0" y2="89.9" stroke="var(--code-function)"/>
<line x1="170.0" y1="20.0" x2="170.0" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="160.0" x2="310.0" y2="160.0" stroke="var(--code-function)"/>
<line x1="170.0" y1="20.0" x2="170.0" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="160.0" x2="310.0" y2="160.0" stroke="var(--code-function)"/>
<line x1="240.1" y1="20.0" x2="240.1" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="230.1" x2="310.0" y2="230.1" stroke="var(--code-function)"/>
<line x1="282.1" y1="20.0" x2="282.1" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="272.1" x2="310.0" y2="272.1" stroke="var(--code-function)"/>
<line x1="300.0" y1="20.0" x2="300.0" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="290.0" x2="310.0" y2="290.0" stroke="var(--code-function)"/>
<line x1="306.6" y1="20.0" x2="306.6" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="296.6" x2="310.0" y2="296.6" stroke="var(--code-function)"/>
<line x1="308.9" y1="20.0" x2="308.9" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="298.9" x2="310.0" y2="298.9" stroke="var(--code-function)"/>
<line x1="309.6" y1="20.0" x2="309.6" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="299.6" x2="310.0" y2="299.6" stroke="var(--code-function)"/>
<line x1="310.0" y1="20.0" x2="310.0" y2="300.0" stroke="var(--code-function)"/>
<line x1="30.0" y1="300.0" x2="310.0" y2="300.0" stroke="var(--code-function)"/>
<rect x="30.0" y="20.0" width="280.0" height="280.0" stroke="var(--ink)" stroke-width="2"/>
<line x1="410.0" y1="20.0" x2="410.0" y2="300.0" stroke="var(--rule)"/>
<line x1="410.4" y1="20.0" x2="410.4" y2="300.0" stroke="var(--rule)"/>
<line x1="411.1" y1="20.0" x2="411.1" y2="300.0" stroke="var(--rule)"/>
<line x1="413.4" y1="20.0" x2="413.4" y2="300.0" stroke="var(--rule)"/>
<line x1="420.0" y1="20.0" x2="420.0" y2="300.0" stroke="var(--rule)"/>
<line x1="437.9" y1="20.0" x2="437.9" y2="300.0" stroke="var(--rule)"/>
<line x1="479.9" y1="20.0" x2="479.9" y2="300.0" stroke="var(--rule)"/>
<line x1="550.0" y1="20.0" x2="550.0" y2="300.0" stroke="var(--rule)"/>
<line x1="550.0" y1="20.0" x2="550.0" y2="300.0" stroke="var(--rule)"/>
<line x1="620.1" y1="20.0" x2="620.1" y2="300.0" stroke="var(--rule)"/>
<line x1="662.1" y1="20.0" x2="662.1" y2="300.0" stroke="var(--rule)"/>
<line x1="680.0" y1="20.0" x2="680.0" y2="300.0" stroke="var(--rule)"/>
<line x1="686.6" y1="20.0" x2="686.6" y2="300.0" stroke="var(--rule)"/>
<line x1="688.9" y1="20.0" x2="688.9" y2="300.0" stroke="var(--rule)"/>
<line x1="689.6" y1="20.0" x2="689.6" y2="300.0" stroke="var(--rule)"/>
<line x1="690.0" y1="20.0" x2="690.0" y2="300.0" stroke="var(--rule)"/>
<line x1="410.0" y1="300.0" x2="690.0" y2="300.0" stroke="var(--ink)" stroke-width="2"/>
<polyline points="413.2,33.1 413.9,49.8 414.6,63.0 415.3,73.7 416.0,82.6 416.7,90.3 417.4,96.9 418.1,102.8 418.8,107.9 419.5,112.6 420.2,116.8 420.9,120.7 421.6,124.2 422.3,127.5 423.0,130.5 423.7,133.2 424.4,135.8 425.1,138.3 425.8,140.6 426.5,142.7 427.2,144.7 427.9,146.6 428.6,148.4 429.3,150.2 430.0,151.8 430.7,153.4 431.4,154.8 432.1,156.3 432.8,157.6 433.5,158.9 434.2,160.2 434.9,161.4 435.6,162.5 436.3,163.6 437.0,164.7 437.7,165.7 438.4,166.7 439.1,167.6 439.8,168.6 440.5,169.4 441.2,170.3 441.9,171.1 442.6,172.0 443.3,172.7 444.0,173.5 444.7,174.2 445.4,174.9 446.1,175.6 446.8,176.3 447.5,177.0 448.2,177.6 448.9,178.2 449.6,178.8 450.3,179.4 451.0,180.0 451.7,180.6 452.4,181.1 453.1,181.6 453.8,182.1 454.5,182.7 455.2,183.1 455.9,183.6 456.6,184.1 457.3,184.6 458.0,185.0 458.7,185.4 459.4,185.9 460.1,186.3 460.8,186.7 461.5,187.1 462.2,187.5 462.9,187.9 463.6,188.2 464.3,188.6 465.0,189.0 465.7,189.3 466.4,189.7 467.1,190.0 467.8,190.3 468.5,190.7 469.2,191.0 469.9,191.3 470.6,191.6 471.3,191.9 472.0,192.2 472.7,192.5 473.4,192.8 474.1,193.0 474.8,193.3 475.5,193.6 476.2,193.8 476.9,194.1 477.6,194.3 478.3,194.6 479.0,194.8 479.7,195.1 480.4,195.3 481.1,195.5 481.8,195.8 482.5,196.0 483.2,196.2 483.9,196.4 484.6,196.6 485.3,196.8 486.0,197.0 486.7,197.2 487.4,197.4 488.1,197.6 488.8,197.8 489.5,198.0 490.2,198.1 490.9,198.3 491.6,198.5 492.3,198.7 493.0,198.8 493.7,199.0 494.4,199.1 495.1,199.3 495.8,199.5 496.5,199.6 497.2,199.8 497.9,199.9 498.6,200.0 499.3,200.2 500.0,200.3 500.7,200.5 501.4,200.6 502.1,200.7 502.8,200.8 503.5,201.0 504.2,201.1 504.9,201.2 505.6,201.3 506.3,201.4 507.0,201.6 507.7,201.7 508.4,201.8 509.1,201.9 509.8,202.0 510.5,202.1 511.2,202.2 511.9,202.3 512.6,202.4 513.3,202.5 514.0,202.6 514.7,202.6 515.4,202.7 516.1,202.8 516.8,202.9 517.5,203.0 518.2,203.1 518.9,203.1 519.6,203.2 520.3,203.3 521.0,203.3 521.7,203.4 522.4,203.5 523.1,203.6 523.8,203.6 524.5,203.7 525.2,203.7 525.9,203.8 526.6,203.8 527.3,203.9 528.0,204.0 528.7,204.0 529.4,204.1 530.1,204.1 530.8,204.1 531.5,204.2 532.2,204.2 532.9,204.3 533.6,204.3 534.3,204.4 535.0,204.4 535.7,204.4 536.4,204.5 537.1,204.5 537.8,204.5 538.5,204.5 539.2,204.6 539.9,204.6 540.6,204.6 541.3,204.6 542.0,204.7 542.7,204.7 543.4,204.7 544.1,204.7 544.8,204.7 545.5,204.7 546.2,204.7 546.9,204.7 547.6,204.7 548.3,204.8 549.0,204.8 549.7,204.8 550.3,204.8 551.0,204.8 551.7,204.8 552.4,204.7 553.1,204.7 553.8,204.7 554.5,204.7 555.2,204.7 555.9,204.7 556.6,204.7 557.3,204.7 558.0,204.7 558.7,204.6 559.4,204.6 560.1,204.6 560.8,204.6 561.5,204.5 562.2,204.5 562.9,204.5 563.6,204.5 564.3,204.4 565.0,204.4 565.7,204.4 566.4,204.3 567.1,204.3 567.8,204.2 568.5,204.2 569.2,204.1 569.9,204.1 570.6,204.1 571.3,204.0 572.0,204.0 572.7,203.9 573.4,203.8 574.1,203.8 574.8,203.7 575.5,203.7 576.2,203.6 576.9,203.6 577.6,203.5 578.3,203.4 579.0,203.3 579.7,203.3 580.4,203.2 581.1,203.1 581.8,203.1 582.5,203.0 583.2,202.9 583.9,202.8 584.6,202.7 585.3,202.6 586.0,202.6 586.7,202.5 587.4,202.4 588.1,202.3 588.8,202.2 589.5,202.1 590.2,202.0 590.9,201.9 591.6,201.8 592.3,201.7 593.0,201.6 593.7,201.4 594.4,201.3 595.1,201.2 595.8,201.1 596.5,201.0 597.2,200.8 597.9,200.7 598.6,200.6 599.3,200.5 600.0,200.3 600.7,200.2 601.4,200.0 602.1,199.9 602.8,199.8 603.5,199.6 604.2,199.5 604.9,199.3 605.6,199.1 606.3,199.0 607.0,198.8 607.7,198.7 608.4,198.5 609.1,198.3 609.8,198.1 610.5,198.0 611.2,197.8 611.9,197.6 612.6,197.4 613.3,197.2 614.0,197.0 614.7,196.8 615.4,196.6 616.1,196.4 616.8,196.2 617.5,196.0 618.2,195.8 618.9,195.5 619.6,195.3 620.3,195.1 621.0,194.8 621.7,194.6 622.4,194.3 623.1,194.1 623.8,193.8 624.5,193.6 625.2,193.3 625.9,193.0 626.6,192.8 627.3,192.5 628.0,192.2 628.7,191.9 629.4,191.6 630.1,191.3 630.8,191.0 631.5,190.7 632.2,190.3 632.9,190.0 633.6,189.7 634.3,189.3 635.0,189.0 635.7,188.6 636.4,188.2 637.1,187.9 637.8,187.5 638.5,187.1 639.2,186.7 639.9,186.3 640.6,185.9 641.3,185.4 642.0,185.0 642.7,184.6 643.4,184.1 644.1,183.6 644.8,183.1 645.5,182.7 646.2,182.1 646.9,181.6 647.6,181.1 648.3,180.6 649.0,180.0 649.7,179.4 650.4,178.8 651.1,178.2 651.8,177.6 652.5,177.0 653.2,176.3 653.9,175.6 654.6,174.9 655.3,174.2 656.0,173.5 656.7,172.7 657.4,172.0 658.1,171.1 658.8,170.3 659.5,169.4 660.2,168.6 660.9,167.6 661.6,166.7 662.3,165.7 663.0,164.7 663.7,163.6 664.4,162.5 665.1,161.4 665.8,160.2 666.5,158.9 667.2,157.6 667.9,156.3 668.6,154.8 669.3,153.4 670.0,151.8 670.7,150.2 671.4,148.4 672.1,146.6 672.8,144.7 673.5,142.7 674.2,140.6 674.9,138.3 675.6,135.8 676.3,133.2 677.0,130.5 677.7,127.5 678.4,124.2 679.1,120.7 679.8,116.8 680.5,112.6 681.2,107.9 681.9,102.8 682.6,96.9 683.3,90.3 684.0,82.6 684.7,73.7 685.4,63.0 686.1,49.8 686.8,33.1" stroke="var(--accent)" stroke-width="2"/>
</g>
<g fill="var(--ink)" font-size="17" text-anchor="middle">
<text x="550.0" y="185.0" fill="var(--accent)" font-style="italic">charge density</text>
<text x="170.0" y="328.0">one face: patches graded toward the edges</text>
<text x="170.0" y="349.0" fill="var(--muted)" font-size="15">darker patches carry polynomials of higher degree</text>
<text x="550.0" y="328.0">density across the face</text>
<text x="550.0" y="349.0" fill="var(--muted)" font-size="15">it grows like (distance to the edge)^(−1/3)</text>
</g>
</svg>
<figcaption>The fast family. Each layer of patches is a fixed fraction of the layer before it, so a few tens of layers reach the scale 10⁻¹² at the edges.</figcaption>
</figure>

A rectangular patch spans one interval in each face coordinate, $x$ and $y$. A basis function on that patch is a Legendre polynomial in $x$ times a Legendre polynomial in $y$, divided by the patch area. Each unknown coefficient multiplies one such function. Their weighted sum gives the trial charge density on the patch. The coefficient of the constant function is the total patch charge. The other functions integrate to zero, so their coefficients change how that charge is distributed within the patch.

In the Galerkin method the same basis functions serve a second purpose. For each function, the solver sets the integral of that function times the potential error (trial potential minus 1) to zero. This gives the surface version of $Gc=b$, written here as $HC=m$. The unknowns in $C$ are the weights of the patch functions. Each entry of $m$ is the integral of one function on one face. Each entry of $H$ includes its interaction with a second function repeated on all six faces. At the solution, $m^{\mathsf T}C$ is the charge on one face. Multiplying by six gives the capacitance estimate for the cube. With a single constant charge density on the whole surface, that estimate is $0.648818$. [Patch integrals and the one-function example](#b-closed-form-integrals-for-the-patch-system)

<figure>
<svg viewBox="0 0 720 388" width="720" role="img" aria-label="Left: the computed charge density on a full face of the cube, lowest in the centre and high at the edges. Right: one quarter of the face with all patches drawn at equal size, with the density rising over seven decades toward the corner." style="max-width:100%;height:auto;font-family:inherit">
<image href="density_face.png" x="30" y="20" width="280" height="280"/>
<image href="density_quarter.png" x="410" y="20" width="280" height="280"/>
<image href="density_face_scale.png" x="30" y="308" width="280" height="8" preserveAspectRatio="none"/>
<image href="density_quarter_scale.png" x="410" y="308" width="280" height="8" preserveAspectRatio="none"/>
<g fill="var(--muted)" font-size="13" text-anchor="middle">
<text x="65.0" y="332">0.1</text><text x="131.8" y="332">0.3</text><text x="205.0" y="332">1</text><text x="271.8" y="332">3</text>
<text x="419.3" y="332">10⁻¹</text><text x="456.7" y="332">1</text><text x="494.0" y="332">10</text><text x="531.3" y="332">10²</text><text x="568.7" y="332">10³</text><text x="606.0" y="332">10⁴</text><text x="643.3" y="332">10⁵</text><text x="680.7" y="332">10⁶</text>
</g>
<g fill="var(--ink)" font-size="17" text-anchor="middle">
<text x="170.0" y="360.0">the full face, true geometry</text>
<text x="170.0" y="381.0" fill="var(--muted)" font-size="15">only four layers are wide enough to see</text>
<text x="550.0" y="360.0">one quarter, all patches at equal size</text>
<text x="550.0" y="381.0" fill="var(--muted)" font-size="15">face centre bottom left, cube corner top right</text>
</g>
</svg>
<figcaption>The computed density of the run with 16 layers and top degree 6. The colour is the logarithm of the density, and each band is a factor of 1.12, so the bands are level lines. White lines are patch borders. In this run each layer is 7.4 times thinner than the layer before it.</figcaption>
</figure>

The density is $0.068$ in the centre of the face, and its mean over the corner patch is $10^6$. The bands bend inside the patches: the density is not uniform there. They go across the patch borders almost without a step, so the density is almost continuous, but only because that is the best fit. In the last two layers the degree is 0, and the bands are straight. The density is positive at all the 65 536 points that I tested. The white cross in the centre is the mirror: the mesh is made for one half of the edge, so the middle of the face is four patches, not one.

A one-edge model tests the choice with 182 unknowns on each mesh. With 23 layers and degrees from 10 to 0, the geometric mesh gives a summed model error of $6\cdot10^{-15}$. Spacing the layers to carry equal charge gives $6\cdot10^{-4}$ with the same degrees. The cube error depends on interactions between patches. I assess it by changing the mesh and degree in the full solve. [Mesh comparisons and convergence argument](#c-mesh-grading-and-the-density-on-one-patch)

### Solver 1. Dense Cholesky factorization

Every patch interacts with every other patch. The matrix is dense. Cube symmetry lets me use the same density on all six faces and impose $C_{ab}=C_{ba}$ on one face. On this space $H$ is symmetric positive definite. The dense solver scales the system to unit diagonal, factors it as $LL^{\mathsf T}$ in double precision, and reuses the factor to correct the solution with double-double residuals. As with the shells, the capacitance is a sum of squares, $6\lVert L^{-1}m\rVert^2$, with $m$ scaled in the same way.

| Layers | Top degree | Unknowns | $\kappa_M$ | Gap to last row | Time |
|---:|---:|---:|:---|:---|---:|
| 8 | 2 | 190 | 0.660605384086 | $7\cdot10^{-5}$ | 6 s |
| 12 | 4 | 903 | 0.660678004068 | $1.5\cdot10^{-7}$ | 14 s |
| 16 | 6 | 2 701 | 0.660678153932361 | $2\cdot10^{-10}$ | 30 s |
| 20 | 8 | 6 328 | 0.660678154099484426 | $8\cdot10^{-14}$ | 59 s |
| 23 | 10 | 16 653 | 0.660678154099567955 | $4\cdot10^{-17}$ | 159 s |
| 23 | 12 | 19 503 | 0.660678154099567999066 | $3\cdot10^{-19}$ | 203 s |
| 32 | 14 | 58 996 | 0.660678154099567999411 | | 1 123 s |

The gap column compares each value with the last row of this table. Here $M$ is the number of independent coefficients. At 58 996 unknowns the matrix alone takes 28 GB and the run takes 1 123 s. These runs give $\kappa=0.660\,678\,154\,099\,568\,000 \pm 10^{-18}$. Their truncated Gaussian sum shifts the values up by about $3\cdot10^{-19}$, so the extra printed digits cannot establish a lower bound for the physical cube. [Gaussian range checks](#accuracy-of-the-gaussian-sum)

### Solver 2. Matrix-free conjugate gradient

The dense solver already computes its residual without storing a high-precision copy of $H$. The same product can do the entire solve. For each Gaussian, two tables describe interactions along one coordinate. The product combines them along both coordinates of a face. With $N$ functions along an edge and $K$ Gaussians, it takes about $4KN^3$ operations and stores about $KN^2$ numbers. The full matrix would store $M^2$ entries for $M=N(N+1)/2$ unknowns.

Start with zero charge. At each conjugate gradient step, form the residual $r=m-HC$, scale it by the diagonal, and combine it with the previous search direction. One application of $H$ to the new direction sets the step length. Why use this solver? Mutual energy is symmetric on the space of cube-symmetric charges. Each Gaussian has positive energy for every nonzero charge, and its weight is positive. These two facts make the scaled system symmetric positive definite.

After step $k$, the coefficients $C_k$ specify a trial surface charge. Evaluating twice its total charge minus its energy with the Gaussian sum gives a lower bound $B_k$ on the capacitance of the discrete system,

$$
B_k=6\big(2m^{\mathsf T}C_k-C_k^{\mathsf T}HC_k\big).
$$

In exact arithmetic each step with nonzero residual raises $B_k$ toward the capacitance that a dense solve would give on the same mesh with the same Gaussian sum. The increase measures how much capacitance that step recovers. A second round starts with a residual computed in double-double precision. The final value uses the full energy expression above. [Iteration, symmetry and rounding checks](#d-conjugate-gradient-in-exact-and-floating-point-arithmetic)

<figure>
<svg viewBox="0 0 720 372" width="720" role="img" aria-label="The error of the lower bound falls in a nearly straight line on a logarithmic scale, from 1 at the first step to 3e-36 at step 697, and it stays below the bound from the condition number." style="max-width:100%;height:auto;font-family:inherit">
<g fill="none" stroke-width="1">
<line x1="78" y1="310.0" x2="696" y2="310.0" stroke="var(--rule)"/>
<line x1="78" y1="273.8" x2="696" y2="273.8" stroke="var(--rule)"/>
<line x1="78" y1="237.5" x2="696" y2="237.5" stroke="var(--rule)"/>
<line x1="78" y1="201.3" x2="696" y2="201.3" stroke="var(--rule)"/>
<line x1="78" y1="165.0" x2="696" y2="165.0" stroke="var(--rule)"/>
<line x1="78" y1="128.8" x2="696" y2="128.8" stroke="var(--rule)"/>
<line x1="78" y1="92.5" x2="696" y2="92.5" stroke="var(--rule)"/>
<line x1="78" y1="56.3" x2="696" y2="56.3" stroke="var(--rule)"/>
<line x1="78" y1="20.0" x2="696" y2="20.0" stroke="var(--rule)"/>
<line x1="78.0" y1="20" x2="78.0" y2="310" stroke="var(--rule)"/>
<line x1="166.3" y1="20" x2="166.3" y2="310" stroke="var(--rule)"/>
<line x1="254.6" y1="20" x2="254.6" y2="310" stroke="var(--rule)"/>
<line x1="342.9" y1="20" x2="342.9" y2="310" stroke="var(--rule)"/>
<line x1="431.1" y1="20" x2="431.1" y2="310" stroke="var(--rule)"/>
<line x1="519.4" y1="20" x2="519.4" y2="310" stroke="var(--rule)"/>
<line x1="607.7" y1="20" x2="607.7" y2="310" stroke="var(--rule)"/>
<line x1="696.0" y1="20" x2="696.0" y2="310" stroke="var(--rule)"/>
<line x1="78" y1="310" x2="696" y2="310" stroke="var(--ink)" stroke-width="2"/>
<polyline points="78.0,20.0 82.4,20.0 86.8,20.0 91.2,20.6 95.7,21.8 100.1,23.0 104.5,24.2 108.9,25.5 113.3,26.7 117.7,27.9 122.1,29.1 126.6,30.3 131.0,31.5 135.4,32.8 139.8,34.0 144.2,35.2 148.6,36.4 153.0,37.6 157.5,38.9 161.9,40.1 166.3,41.3 170.7,42.5 175.1,43.7 179.5,44.9 183.9,46.2 188.4,47.4 192.8,48.6 197.2,49.8 201.6,51.0 206.0,52.2 210.4,53.5 214.8,54.7 219.3,55.9 223.7,57.1 228.1,58.3 232.5,59.5 236.9,60.8 241.3,62.0 245.7,63.2 250.2,64.4 254.6,65.6 259.0,66.8 263.4,68.1 267.8,69.3 272.2,70.5 276.6,71.7 281.1,72.9 285.5,74.2 289.9,75.4 294.3,76.6 298.7,77.8 303.1,79.0 307.5,80.2 312.0,81.5 316.4,82.7 320.8,83.9 325.2,85.1 329.6,86.3 334.0,87.5 338.4,88.8 342.9,90.0 347.3,91.2 351.7,92.4 356.1,93.6 360.5,94.8 364.9,96.1 369.3,97.3 373.8,98.5 378.2,99.7 382.6,100.9 387.0,102.1 391.4,103.4 395.8,104.6 400.2,105.8 404.7,107.0 409.1,108.2 413.5,109.5 417.9,110.7 422.3,111.9 426.7,113.1 431.1,114.3 435.6,115.5 440.0,116.8 444.4,118.0 448.8,119.2 453.2,120.4 457.6,121.6 462.0,122.8 466.5,124.1 470.9,125.3 475.3,126.5 479.7,127.7 484.1,128.9 488.5,130.1 492.9,131.4 497.4,132.6 501.8,133.8 506.2,135.0 510.6,136.2 515.0,137.4 519.4,138.7 523.8,139.9 528.3,141.1 532.7,142.3 537.1,143.5 541.5,144.8 545.9,146.0 550.3,147.2 554.7,148.4 559.2,149.6 563.6,150.8 568.0,152.1 572.4,153.3 576.8,154.5 581.2,155.7 585.6,156.9 590.1,158.1 594.5,159.4 598.9,160.6 603.3,161.8 607.7,163.0 612.1,164.2 616.5,165.4 621.0,166.7 625.4,167.9 629.8,169.1 634.2,170.3 638.6,171.5 643.0,172.7 647.4,174.0 651.9,175.2 656.3,176.4 660.7,177.6 665.1,178.8 669.5,180.1 673.9,181.3 678.3,182.5 682.8,183.7 687.2,184.9 691.6,186.1" stroke="var(--muted)" stroke-dasharray="5 4" stroke-width="1.4"/>
<line x1="449.7" y1="20" x2="449.7" y2="310" stroke="var(--code-function)" stroke-dasharray="2 4" stroke-width="1.4"/>
<polyline points="78.9,24.8 79.8,28.0 80.6,30.7 81.5,32.2 82.4,35.2 83.3,36.1 84.2,37.7 85.1,38.4 85.9,40.1 86.8,40.8 87.7,41.7 88.6,42.3 89.5,43.3 90.4,43.8 91.2,44.4 92.1,44.8 93.0,45.3 93.9,45.8 94.8,46.1 95.7,47.0 96.5,47.4 97.4,48.4 98.3,49.2 99.2,50.0 100.1,51.3 101.0,51.8 101.8,52.1 102.7,52.8 103.6,53.2 104.5,53.6 105.4,54.0 106.3,54.3 107.1,54.7 108.0,55.0 108.9,55.2 109.8,55.5 110.7,55.8 111.5,56.0 112.4,56.5 113.3,56.9 114.2,57.5 115.1,58.3 116.0,58.8 116.8,59.4 117.7,59.9 118.6,60.4 119.5,60.9 120.4,61.4 121.3,61.9 122.1,62.2 123.0,62.7 123.9,63.1 124.8,63.4 125.7,63.8 126.6,64.3 127.4,64.7 128.3,65.2 129.2,65.6 130.1,66.0 131.0,66.8 131.9,67.3 132.7,68.0 133.6,68.7 134.5,69.4 135.4,70.0 136.3,70.7 137.2,71.1 138.0,71.6 138.9,72.1 139.8,72.6 140.7,72.9 141.6,73.4 142.4,73.8 143.3,74.0 144.2,74.4 145.1,74.7 146.0,75.1 146.9,75.6 147.7,76.0 148.6,76.5 149.5,76.9 150.4,77.3 151.3,77.8 152.2,78.2 153.0,78.7 153.9,79.1 154.8,79.5 155.7,79.9 156.6,80.2 157.5,80.6 158.3,81.1 159.2,81.4 160.1,81.7 161.0,82.3 161.9,82.7 162.8,83.2 163.6,83.8 164.5,84.3 165.4,85.0 166.3,85.7 167.2,86.2 168.1,86.7 168.9,87.2 169.8,87.6 170.7,88.0 171.6,88.3 172.5,88.6 173.3,88.9 174.2,89.3 175.1,89.7 176.0,90.1 176.9,90.5 177.8,90.9 178.6,91.3 179.5,91.9 180.4,92.4 181.3,92.9 182.2,93.4 183.1,93.9 183.9,94.3 184.8,94.7 185.7,95.1 186.6,95.4 187.5,95.8 188.4,96.1 189.2,96.5 190.1,96.8 191.0,97.2 191.9,97.6 192.8,98.0 193.7,98.5 194.5,98.9 195.4,99.2 196.3,99.6 197.2,100.1 198.1,100.6 199.0,101.1 199.8,101.4 200.7,102.0 201.6,102.3 202.5,102.6 203.4,103.1 204.2,103.5 205.1,103.9 206.0,104.3 206.9,104.6 207.8,105.0 208.7,105.5 209.5,105.9 210.4,106.2 211.3,106.8 212.2,107.1 213.1,107.5 214.0,108.0 214.8,108.4 215.7,108.8 216.6,109.2 217.5,109.5 218.4,109.7 219.3,110.2 220.1,110.7 221.0,111.0 221.9,111.4 222.8,111.8 223.7,112.1 224.6,112.5 225.4,112.8 226.3,113.2 227.2,113.5 228.1,113.8 229.0,114.2 229.9,114.6 230.7,115.0 231.6,115.6 232.5,116.0 233.4,116.4 234.3,116.8 235.1,117.2 236.0,117.6 236.9,118.0 237.8,118.5 238.7,118.9 239.6,119.3 240.4,119.5 241.3,119.9 242.2,120.3 243.1,120.7 244.0,120.9 244.9,121.3 245.7,121.7 246.6,122.1 247.5,122.5 248.4,122.9 249.3,123.3 250.2,123.7 251.0,124.1 251.9,124.5 252.8,124.9 253.7,125.3 254.6,125.6 255.5,126.0 256.3,126.4 257.2,126.7 258.1,127.0 259.0,127.3 259.9,127.7 260.8,128.1 261.6,128.4 262.5,128.7 263.4,129.1 264.3,129.5 265.2,129.9 266.0,130.3 266.9,130.7 267.8,131.1 268.7,131.5 269.6,131.8 270.5,132.3 271.3,132.6 272.2,133.0 273.1,133.4 274.0,133.7 274.9,134.1 275.8,134.5 276.6,134.8 277.5,135.2 278.4,135.6 279.3,135.9 280.2,136.3 281.1,136.7 281.9,137.1 282.8,137.4 283.7,137.6 284.6,137.9 285.5,138.2 286.4,138.6 287.2,138.9 288.1,139.2 289.0,139.6 289.9,140.1 290.8,140.4 291.7,140.9 292.5,141.4 293.4,141.9 294.3,142.4 295.2,142.8 296.1,143.2 296.9,143.6 297.8,143.8 298.7,144.2 299.6,144.4 300.5,144.8 301.4,145.1 302.2,145.3 303.1,145.6 304.0,146.0 304.9,146.3 305.8,146.6 306.7,146.8 307.5,147.2 308.4,147.6 309.3,148.0 310.2,148.4 311.1,148.7 312.0,149.1 312.8,149.5 313.7,149.8 314.6,150.1 315.5,150.4 316.4,150.7 317.3,151.0 318.1,151.3 319.0,151.7 319.9,152.1 320.8,152.4 321.7,152.8 322.6,153.2 323.4,153.6 324.3,153.9 325.2,154.2 326.1,154.6 327.0,154.9 327.8,155.3 328.7,155.5 329.6,155.7 330.5,156.1 331.4,156.4 332.3,156.7 333.1,157.0 334.0,157.3 334.9,157.5 335.8,157.8 336.7,158.2 337.6,158.5 338.4,158.9 339.3,159.4 340.2,159.7 341.1,160.2 342.0,160.5 342.9,160.8 343.7,161.1 344.6,161.4 345.5,161.7 346.4,162.0 347.3,162.3 348.2,162.5 349.0,162.8 349.9,163.1 350.8,163.3 351.7,163.6 352.6,163.8 353.5,164.1 354.3,164.5 355.2,164.8 356.1,165.0 357.0,165.3 357.9,165.7 358.7,166.0 359.6,166.3 360.5,166.6 361.4,167.0 362.3,167.3 363.2,167.7 364.0,168.0 364.9,168.4 365.8,168.7 366.7,169.1 367.6,169.4 368.5,169.7 369.3,170.0 370.2,170.3 371.1,170.6 372.0,170.8 372.9,171.0 373.8,171.2 374.6,171.4 375.5,171.7 376.4,171.9 377.3,172.1 378.2,172.4 379.1,172.7 379.9,172.9 380.8,173.3 381.7,173.6 382.6,173.8 383.5,174.2 384.4,174.4 385.2,174.7 386.1,175.0 387.0,175.2 387.9,175.6 388.8,175.8 389.6,176.0 390.5,176.3 391.4,176.6 392.3,176.9 393.2,177.1 394.1,177.3 394.9,177.6 395.8,178.1 396.7,178.4 397.6,178.7 398.5,179.0 399.4,179.4 400.2,179.7 401.1,180.0 402.0,180.2 402.9,180.4 403.8,180.8 404.7,180.9 405.5,181.2 406.4,181.5 407.3,181.8 408.2,182.1 409.1,182.4 410.0,182.7 410.8,183.0 411.7,183.3 412.6,183.6 413.5,183.9 414.4,184.1 415.3,184.3 416.1,184.6 417.0,184.8 417.9,185.0 418.8,185.3 419.7,185.6 420.5,185.9 421.4,186.1 422.3,186.3 423.2,186.7 424.1,187.0 425.0,187.2 425.8,187.6 426.7,187.8 427.6,188.1 428.5,188.4 429.4,188.7 430.3,189.1 431.1,189.3 432.0,189.6 432.9,190.0 433.8,190.2 434.7,190.7 435.6,190.9 436.4,191.1 437.3,191.5 438.2,191.9 439.1,192.1 440.0,192.6 440.9,192.9 441.7,193.3 442.6,193.7 443.5,194.0 444.4,194.4 445.3,194.8 446.2,195.1 447.0,195.4 447.9,195.6 448.8,195.9 449.7,196.2 450.6,196.4 451.4,196.5 452.3,196.6 453.2,196.8 454.1,197.0 455.0,197.1 455.9,197.3 456.7,197.5 457.6,197.6 458.5,197.9 459.4,198.0 460.3,198.2 461.2,198.5 462.0,198.6 462.9,198.8 463.8,199.2 464.7,199.4 465.6,199.6 466.5,199.9 467.3,200.1 468.2,200.4 469.1,200.7 470.0,200.9 470.9,201.4 471.8,201.6 472.6,201.9 473.5,202.3 474.4,202.6 475.3,203.0 476.2,203.2 477.1,203.6 477.9,203.9 478.8,204.1 479.7,204.4 480.6,204.6 481.5,204.8 482.3,205.0 483.2,205.4 484.1,205.5 485.0,205.8 485.9,206.1 486.8,206.3 487.6,206.6 488.5,206.8 489.4,207.0 490.3,207.3 491.2,207.5 492.1,207.7 492.9,207.9 493.8,208.2 494.7,208.4 495.6,208.6 496.5,208.8 497.4,209.0 498.2,209.3 499.1,209.5 500.0,209.7 500.9,210.0 501.8,210.4 502.7,210.7 503.5,211.1 504.4,211.4 505.3,211.6 506.2,212.0 507.1,212.3 508.0,212.7 508.8,213.1 509.7,213.4 510.6,213.8 511.5,214.1 512.4,214.4 513.2,214.7 514.1,215.1 515.0,215.4 515.9,215.7 516.8,216.0 517.7,216.3 518.5,216.5 519.4,216.8 520.3,217.0 521.2,217.3 522.1,217.6 523.0,217.8 523.8,218.1 524.7,218.3 525.6,218.5 526.5,218.7 527.4,218.9 528.3,219.1 529.1,219.3 530.0,219.4 530.9,219.6 531.8,219.9 532.7,220.2 533.6,220.4 534.4,220.8 535.3,221.0 536.2,221.4 537.1,221.7 538.0,221.9 538.9,222.2 539.7,222.5 540.6,222.7 541.5,223.1 542.4,223.4 543.3,223.7 544.1,224.1 545.0,224.4 545.9,224.7 546.8,225.1 547.7,225.4 548.6,225.8 549.4,226.1 550.3,226.4 551.2,226.8 552.1,227.1 553.0,227.3 553.9,227.7 554.7,227.9 555.6,228.1 556.5,228.3 557.4,228.6 558.3,228.9 559.2,229.2 560.0,229.4 560.9,229.7 561.8,230.0 562.7,230.3 563.6,230.6 564.5,230.9 565.3,231.2 566.2,231.5 567.1,231.8 568.0,232.0 568.9,232.3 569.8,232.6 570.6,232.8 571.5,233.1 572.4,233.4 573.3,233.6 574.2,233.9 575.0,234.1 575.9,234.4 576.8,234.6 577.7,234.9 578.6,235.1 579.5,235.3 580.3,235.6 581.2,235.8 582.1,236.1 583.0,236.4 583.9,236.6 584.8,236.8 585.6,237.1 586.5,237.3 587.4,237.6 588.3,237.9 589.2,238.3 590.1,238.5 590.9,238.8 591.8,239.1 592.7,239.4 593.6,239.7 594.5,240.1 595.4,240.3 596.2,240.6 597.1,240.9 598.0,241.1 598.9,241.4 599.8,241.6 600.7,241.8 601.5,242.0 602.4,242.3 603.3,242.5 604.2,242.7 605.1,242.9 605.9,243.2 606.8,243.5 607.7,243.8 608.6,244.0 609.5,244.2 610.4,244.5 611.2,244.8 612.1,245.0 613.0,245.2 613.9,245.5 614.8,245.7 615.7,245.9 616.5,246.1 617.4,246.3 618.3,246.6 619.2,246.9 620.1,247.2 621.0,247.4 621.8,247.8 622.7,248.1 623.6,248.4 624.5,248.7 625.4,249.0 626.3,249.3 627.1,249.6 628.0,249.9 628.9,250.2 629.8,250.4 630.7,250.6 631.6,250.9 632.4,251.2 633.3,251.4 634.2,251.7 635.1,251.9 636.0,252.2 636.8,252.5 637.7,252.7 638.6,252.9 639.5,253.1 640.4,253.4 641.3,253.6 642.1,253.9 643.0,254.1 643.9,254.4 644.8,254.7 645.7,255.0 646.6,255.2 647.4,255.5 648.3,255.8 649.2,256.2 650.1,256.5 651.0,256.7 651.9,257.1 652.7,257.3 653.6,257.5 654.5,257.8 655.4,258.2 656.3,258.4 657.2,258.8 658.0,259.0 658.9,259.3 659.8,259.7 660.7,260.0 661.6,260.4 662.5,260.7 663.3,261.1 664.2,261.4 665.1,261.7 666.0,262.1 666.9,262.4 667.7,262.7 668.6,263.0 669.5,263.3 670.4,263.7 671.3,264.0 672.2,264.3 673.0,264.7 673.9,265.0 674.8,265.3 675.7,265.5 676.6,265.8 677.5,266.1 678.3,266.5 679.2,266.8 680.1,267.1 681.0,267.5 681.9,267.8 682.8,268.3 683.6,268.6 684.5,269.0 685.4,269.4 686.3,269.9 687.2,270.2 688.1,270.8 688.9,271.3 689.8,272.1 690.7,273.2 691.6,274.1 692.5,275.6 693.4,278.0" stroke="var(--accent)" stroke-width="2"/>
</g>
<g fill="var(--muted)" font-size="13" text-anchor="end">
<text x="70" y="314.5">10⁻⁴⁰</text>
<text x="70" y="278.3">10⁻³⁵</text>
<text x="70" y="242.0">10⁻³⁰</text>
<text x="70" y="205.8">10⁻²⁵</text>
<text x="70" y="169.5">10⁻²⁰</text>
<text x="70" y="133.3">10⁻¹⁵</text>
<text x="70" y="97.0">10⁻¹⁰</text>
<text x="70" y="60.8">10⁻⁵</text>
<text x="70" y="24.5">1</text>
</g>
<g fill="var(--muted)" font-size="13" text-anchor="middle">
<text x="78.0" y="328">0</text>
<text x="166.3" y="328">100</text>
<text x="254.6" y="328">200</text>
<text x="342.9" y="328">300</text>
<text x="431.1" y="328">400</text>
<text x="519.4" y="328">500</text>
<text x="607.7" y="328">600</text>
<text x="696.0" y="328">700</text>
</g>
<g fill="var(--ink)" font-size="17" text-anchor="middle">
<text x="387" y="354">step of the conjugate gradient method</text>
<text x="262.9" y="163.1" fill="var(--accent)" font-style="italic" text-anchor="end">error of the bound</text>
<text x="474.0" y="94.0" fill="var(--muted)" font-size="15" text-anchor="start">bound from the condition number</text>
<text x="457.7" y="38" fill="var(--code-function)" font-size="15" text-anchor="start">second round</text>
</g>
</svg>
<figcaption>The remaining solver error after each step, for the run with 27 layers and top degree 14 (36 046 unknowns). The error is the sum of the gains of all later steps. Its average factor per step is 0.89, 20 steps for one digit, and it is below 10⁻²⁰ after 315 steps. The bound from the condition number 2 680 gives the factor 0.93.</figcaption>
</figure>

On the mesh with 27 layers and degree 14, diagonal scaling gives a measured condition number of 2 680. The remaining solver error falls below $10^{-20}$ after 315 steps. That measures how closely the iteration solves this mesh. A second mesh tests how closely the mesh represents the cube.

### What supports the 20 decimals

Both runs use 1 161 Gaussians with log step $0.10$ from $t=e^{-56}$ to $e^{60}$. Run A puts its smallest patches closer to the edge. Run B uses a higher polynomial degree. Both ran on a 32-thread Core i9-13900K with 64 GB.

| | Run A | Run B |
|:---|---:|---:|
| Layers, top degree | 27, 14 | 26, 15 |
| Nominal edge scale | $e^{-38}$ | $e^{-36}$ |
| Edge functions, unknowns | 268, 36 046 | 259, 33 670 |
| Tables | 374 s | 395 s |
| Steps, first and second round | 421, 277 | 415, 259 |
| One product | 0.85 s | 0.73 s |
| One product in double-double | 14 s | 14 to 15 s |
| Total | 16 min | 15 min |
| Peak memory | 24 GB | 22 GB |

$$
\small
\begin{aligned}
\kappa_A &= 0.660\,678\,154\,099\,567\,999\,152\,95, \\
\kappa_B &= 0.660\,678\,154\,099\,567\,999\,155\,72.
\end{aligned}
$$

The change on the second solver round is $5\cdot10^{-25}$ for A and $3\cdot10^{-25}$ for B. Changing the mesh and degree shifts the value by $2.8\cdot10^{-21}$. Rounded to 20 places, A ends in 15 and B ends in 16. The mesh argument puts the unresolved error near $3\cdot10^{-21}$ from the degree in A and $10^{-21}$ from the edge scale in B. On this evidence I take $\kappa=0.660\,678\,154\,099\,567\,999\,16$ with an estimated absolute uncertainty of $10^{-20}$. The two discrete lower bounds do not prove a two-sided interval for the cube. The estimate rounds to the published value $0.66067815409957$. [Helsing and Perfekt](https://arxiv.org/abs/1203.5997)

Run A used 2.0 GB for its Gaussian tables. A dense matrix on that mesh would take about 10 GB. Peak memory reached 24 GB while the threads built the tables at 1024-bit precision. Of the 16 minutes, about six went into these tables and ten into the solve. The mesh resolves the charge where it changes fastest, and the matrix-free product lets each iteration reuse that work. [Programs and cost estimates](#e-programs-and-estimates-for-finer-meshes)

## Part III. Twenty-six decimals on a graphics card

The solver of Part II spends its time in matrix products. Part III keeps the method: the same patches, the same Gaussian sum, the same conjugate gradient steps. It moves the triple products $A_tCA_t$ to a graphics card (GPU), an NVIDIA GeForce RTX 4080 with 16 GB. There they are sums of 8-bit integers, and they are exact. A mesh of 100 000 unknowns then takes about 4 minutes on the GPU, and two such meshes give 26 decimals.

### The Ozaki scheme II

The *Ozaki scheme* makes an accurate matrix product from fast inexact ones. Ozaki, Ogita, Oishi and Rump (2012) split each matrix into slices of few bits, so that the floating-point product of two slices has no rounding error. They name this an *error-free transformation*. For $k$ slices it needs $k(k+1)/2$ products. [Ozaki, Ogita, Oishi and Rump (2012)](https://doi.org/10.1007/s11075-011-9478-1)

*Scheme II* of Ozaki, Uchino and Imamura (2025) replaces the slices by remainders. It has three steps.

1. *Scale.* Multiply the rows and the columns by powers of two and round, so that the two matrices have integer entries.
2. *Multiply modulo small numbers.* Take moduli $p_1,\dots,p_s$ that have no common factors. For each $p_j$, replace each entry by its remainder after division by $p_j$, and multiply the two remainder matrices. For $p_j\le256$ a remainder is an 8-bit integer (INT8), and a product of INT8 matrices is exact in 32-bit integers.
3. *Join.* The Chinese remainder theorem gives one integer from its $s$ remainders, if the integer is below half the product of the moduli. This integer matrix is the exact product.

The number of products is the number of moduli, so it grows in proportion to the number of bits and not to its square. The paper gives 16 moduli for the 53 bits of double precision. [Ozaki, Uchino and Imamura (2025)](https://arxiv.org/abs/2504.08009) and, for INT8 on GPUs, [Uchino, Ozaki and Imamura (2025)](https://arxiv.org/abs/2508.03984)

### Why this fits the RTX 4080

A consumer card is made for 32-bit floating point (FP32) and for INT8. Double precision (FP64) is its weak point. I measured the two matrix products of one step on this card, for a tall matrix of 130 560 by 384 and a square one of 384 by 384. The unit is TFLOPs, $10^{12}$ operations in one second. One multiplication with one addition is 2 operations, also for the integers.

| Number type | Product 1 | Product 2 |
|:---|---:|---:|
| INT8, exact in INT32 | 70 TFLOPs | 83 TFLOPs |
| FP32 | 31 TFLOPs | 20 TFLOPs |
| FP64 | 0.75 TFLOPs | 0.72 TFLOPs |

On this card FP64 is about 100 times slower than INT8. The calculation needs two precisions, and the scheme gives both from the fast number type.

- *The steps* need about double precision. That is 25 moduli, so the INT8 route does 25 products where FP64 does one, and it is still 3 times faster than the FP64 products of the card.
- *The last residual* needs quadruple precision. In FP64 that is double-double arithmetic: about 20 operations for one multiplication with addition, and no library product does it. In scheme II it is the same INT8 product with 54 moduli.
- *Exact means symmetric and repeatable.* The integer sum has no rounding. The product of a symmetric matrix is symmetric in all bits, and the order of the parallel sums cannot change the result. In Part II the program must repair the symmetry after each product.

### How the solver uses the GPU

**One integer sum for all Gaussians.** The diagonal of the system covers 20 decades, and fixed-point integers cannot. The program scales first: $\hat A_t=\sqrt{2w_t(1+e^{-t^2})}\,DA_tD$ and $\hat C=D^{-1}CD^{-1}$, with a diagonal matrix $D$ of powers of two that brings the diagonal of the system near 1. Then all entries of the tables are below 1, and the weight of each Gaussian is inside its table. The rounded tables $2^a\hat A_t$ and the rounded $2^c\hat C$ are integer matrices, and

$$
\sum_t \hat A_t\,\hat C\,\hat A_t
$$

is one exact integer matrix. The program stacks the $K$ tables into one tall matrix $Q$. Product 1 is $V=Q\hat C$: it gives all $\hat A_t\hat C$ at once. Then the program reorders $V$ to a tall matrix $X$ with the pair (Gaussian, column) as its row index. Product 2 is $X^{\mathsf T}Q$. Its inner index is this pair, so the matrix product does the sum over the Gaussians too.

**Remainders stay remainders.** Between the two products the GPU only takes the remainder of each INT32 again, in the same pass that reorders $V$. The Chinese remainder theorem runs one time, on the final matrix of $N\times N$ numbers, on the processor.

**The form of each product is measured.** cuBLAS does the same INT8 product at very different speeds in different forms. As the transpose of a tall matrix times a tall one, product 2 runs at 83 TFLOPs. As a wide matrix times a tall one it runs at 11 TFLOPs. The speed also changes with the edge size of the matrices, so the program tries the sizes from $N$ upward, tests that the products are exact, and pads the matrices to the fastest size.

**Limits are calculated.** A sum of INT8 products must stay below $2^{31}$. That limits one chunk of product 2 to about 300 Gaussians, and the program calculates the chunk from this. It also calculates a bound of the integer sum from the row sums of the tables and takes as many moduli as the bound needs. With too few moduli it stops.

**Two precisions, one program.** The steps use tables of 60 bits and a direction of 60 bits: 25 moduli. Their remainder tables stay in the GPU memory as INT8. The residual in quadruple precision uses all 54 moduli up to 256 that have no common factors. Their product has 363 bits, and that gives tables and a charge of 118 bits. These remainder tables stay in the main memory and go to the GPU one modulus at a time. A fixed-point table gives all entries the same absolute error, so it needs more bits than a floating-point table. For a random symmetric matrix on the mesh of run H below, the step product has a relative error of $2.8\cdot10^{-10}$, and the product in quadruple precision differs from the double-double product of `cg.jl` by $4.9\cdot10^{-29}$ of its size.

**No restart.** Part II runs two rounds of steps, and the second round starts from zero knowledge. Here the charge is summed in double-double, and when the residual of the steps reaches $10^{-6}$ and $10^{-11}$ of its first value, the true residual in quadruple precision replaces it. The steps keep their direction and go on. This is *residual replacement*. [Van der Vorst and Ye (2000)](https://scholars.uky.edu/en/publications/residual-replacement-strategies-for-krylov-subspace-iterative-met/)

**The other parts.** The two terms of rank 2 of the product cost only $KN^2$ operations. They are a batched FP64 product on the GPU. The tables need high-precision numbers, as before, and stay on the processor. A new table program sums in two stages and calculates one half of each symmetric table. Its entries are equal in all bits to those of `patches.jl`, for all entries above $10^{-60}$ of the largest entry of their Gaussian, on two test meshes.

### The runs

There are six runs. C and D are the two meshes that the scaling rules of [Appendix E](#e-programs-and-estimates-for-finer-meshes) give for 24 digits. E and F each change one property of one of them, to measure the mesh error. G and H are finer in the degree and at the edge. The nominal edge scale of a mesh is $e^{-2T}$ for the depth $T$.

| Run | Layers, top degree, depth $T$ | Unknowns | Gaussians, log step | Tables | Steps | Solver |
|:---|:---|---:|---:|---:|---:|---:|
| C | 32, 18, 22 | 73 536 | 1 365, 1/11 | 299 s | 594 | 150 s |
| D | 31, 19, 21 | 68 635 | 1 489, 1/12 | 324 s | 585 | 148 s |
| E | 32, 17, 22 | 70 500 | 1 365, 1/11 | 285 s | 587 | 150 s |
| F | 31, 19, 20 | 68 635 | 1 489, 1/12 | 306 s | 582 | 170 s |
| G | 34, 20, 23 | 96 141 | 1 717, 1/13 | 568 s | 632 | 243 s |
| H | 35, 21, 24 | 108 811 | 1 585, 1/12 | 788 s | 647 | 265 s |

The Gaussian sum goes from $t=e^{-64}$ to $e^{60}$ in runs C to F, and from $e^{-66}$ to $e^{66}$ in G and H. The tables use 1024-bit numbers in C to F and 1280-bit numbers in G and H. During the tables of H the processor also did other work. Each run ends by itself when the true residual, calculated in quadruple precision, is below $3\cdot10^{-15}$ of its first value. The last column is the full time of the solver, with the reading of the tables.

| Run | Lower bound | Below run H by |
|:---|:---|---:|
| C | 0.660678154099567999156290023892 | $1.22\cdot10^{-25}$ |
| D | 0.660678154099567999156290028304 | $1.17\cdot10^{-25}$ |
| E | 0.660678154099567999156288873364 | $1.27\cdot10^{-24}$ |
| F | 0.660678154099567999156288676741 | $1.47\cdot10^{-24}$ |
| G | 0.660678154099567999156290144416 | $1.12\cdot10^{-27}$ |
| H | 0.660678154099567999156290145534 | |

Run H has 466 edge functions. Its matrices are padded to the edge size 480, in 6 chunks of 272 Gaussians. One step takes 0.275 s, and one product in quadruple precision takes 22 s. The true residual replaces the residual of the steps at steps 151 and 390, and at the end it is $9.3\cdot10^{-16}$. All 647 gains are positive.

<figure>
<svg viewBox="0 0 720 372" width="720" role="img" aria-label="The error of the lower bound falls in a nearly straight line on a logarithmic scale, from 1 at the first step to 2e-30 at step 646. Two dotted lines mark the steps where the residual in quadruple precision replaces the residual of the steps." style="max-width:100%;height:auto;font-family:inherit">
<g fill="none" stroke-width="1">
<line x1="78" y1="20.0" x2="696" y2="20.0" stroke="var(--rule)"/>
<line x1="78" y1="68.3" x2="696" y2="68.3" stroke="var(--rule)"/>
<line x1="78" y1="116.7" x2="696" y2="116.7" stroke="var(--rule)"/>
<line x1="78" y1="165.0" x2="696" y2="165.0" stroke="var(--rule)"/>
<line x1="78" y1="213.3" x2="696" y2="213.3" stroke="var(--rule)"/>
<line x1="78" y1="261.7" x2="696" y2="261.7" stroke="var(--rule)"/>
<line x1="78" y1="310.0" x2="696" y2="310.0" stroke="var(--rule)"/>
<line x1="78.0" y1="20" x2="78.0" y2="310" stroke="var(--rule)"/>
<line x1="166.3" y1="20" x2="166.3" y2="310" stroke="var(--rule)"/>
<line x1="254.6" y1="20" x2="254.6" y2="310" stroke="var(--rule)"/>
<line x1="342.9" y1="20" x2="342.9" y2="310" stroke="var(--rule)"/>
<line x1="431.1" y1="20" x2="431.1" y2="310" stroke="var(--rule)"/>
<line x1="519.4" y1="20" x2="519.4" y2="310" stroke="var(--rule)"/>
<line x1="607.7" y1="20" x2="607.7" y2="310" stroke="var(--rule)"/>
<line x1="696.0" y1="20" x2="696.0" y2="310" stroke="var(--rule)"/>
<line x1="78" y1="310" x2="696" y2="310" stroke="var(--ink)" stroke-width="2"/>
<line x1="211.3" y1="20" x2="211.3" y2="310" stroke="var(--code-function)" stroke-dasharray="2 4" stroke-width="1.4"/>
<line x1="422.3" y1="20" x2="422.3" y2="310" stroke="var(--code-function)" stroke-dasharray="2 4" stroke-width="1.4"/>
<polyline points="78.9,25.9 79.8,30.5 80.6,33.1 81.5,35.7 82.4,39.2 83.3,40.5 84.2,42.6 85.1,43.5 85.9,45.9 86.8,46.5 87.7,47.9 88.6,48.5 89.5,50.3 90.4,50.8 91.2,52.0 92.1,52.4 93.0,53.6 93.9,54.0 94.8,54.7 95.7,55.2 96.5,55.7 97.4,56.2 98.3,56.5 99.2,57.2 100.1,57.4 101.0,57.9 101.8,58.3 102.7,58.5 103.6,59.2 104.5,59.9 105.4,60.3 106.3,61.5 107.1,62.3 108.0,63.2 108.9,64.3 109.8,64.9 110.7,65.9 111.5,66.6 112.4,67.0 113.3,67.7 114.2,68.1 115.1,68.5 116.0,68.9 116.8,69.2 117.7,69.6 118.6,70.0 119.5,70.3 120.4,70.6 121.3,71.0 122.1,71.2 123.0,71.5 123.9,71.8 124.8,72.1 125.7,72.4 126.6,72.8 127.4,73.2 128.3,73.6 129.2,74.4 130.1,75.1 131.0,75.7 131.9,76.5 132.7,77.1 133.6,77.7 134.5,78.7 135.4,79.3 136.3,79.9 137.2,80.8 138.0,81.4 138.9,82.1 139.8,82.6 140.7,83.2 141.6,83.8 142.4,84.6 143.3,85.0 144.2,85.5 145.1,86.0 146.0,86.6 146.9,86.9 147.7,87.2 148.6,87.5 149.5,87.9 150.4,88.2 151.3,88.6 152.2,88.9 153.0,89.5 153.9,90.3 154.8,90.9 155.7,91.5 156.6,92.2 157.5,93.2 158.3,93.7 159.2,94.2 160.1,94.8 161.0,95.3 161.9,96.0 162.8,96.5 163.6,96.9 164.5,97.5 165.4,98.1 166.3,98.6 167.2,99.0 168.1,99.4 168.9,99.8 169.8,100.1 170.7,100.5 171.6,100.8 172.5,101.1 173.3,101.6 174.2,101.8 175.1,102.1 176.0,102.6 176.9,103.0 177.8,103.5 178.6,104.2 179.5,104.7 180.4,105.3 181.3,106.0 182.2,106.7 183.1,107.5 183.9,108.1 184.8,108.6 185.7,109.1 186.6,109.6 187.5,110.1 188.4,110.6 189.2,110.9 190.1,111.5 191.0,111.9 191.9,112.3 192.8,112.7 193.7,113.0 194.5,113.4 195.4,113.8 196.3,114.2 197.2,114.6 198.1,115.3 199.0,115.8 199.8,116.2 200.7,116.6 201.6,117.3 202.5,118.1 203.4,118.5 204.2,119.1 205.1,119.6 206.0,120.1 206.9,120.6 207.8,121.1 208.7,121.5 209.5,122.0 210.4,122.4 211.3,122.7 212.2,123.2 213.1,123.7 214.0,124.0 214.8,124.4 215.7,124.9 216.6,125.3 217.5,125.6 218.4,126.1 219.3,126.5 220.1,126.9 221.0,127.4 221.9,127.8 222.8,128.2 223.7,128.6 224.6,129.2 225.4,129.6 226.3,130.2 227.2,130.7 228.1,131.2 229.0,131.7 229.9,132.1 230.7,132.5 231.6,132.9 232.5,133.3 233.4,133.7 234.3,134.1 235.1,134.5 236.0,135.0 236.9,135.4 237.8,135.9 238.7,136.4 239.6,136.8 240.4,137.4 241.3,137.8 242.2,138.3 243.1,138.7 244.0,139.2 244.9,139.7 245.7,140.1 246.6,140.6 247.5,140.9 248.4,141.2 249.3,141.7 250.2,142.1 251.0,142.5 251.9,143.0 252.8,143.3 253.7,143.8 254.6,144.2 255.5,144.6 256.3,145.0 257.2,145.5 258.1,146.0 259.0,146.5 259.9,146.9 260.8,147.4 261.6,147.9 262.5,148.3 263.4,148.8 264.3,149.2 265.2,149.7 266.0,150.1 266.9,150.5 267.8,150.9 268.7,151.2 269.6,151.5 270.5,151.9 271.3,152.2 272.2,152.5 273.1,152.9 274.0,153.3 274.9,153.7 275.8,154.2 276.6,154.6 277.5,155.0 278.4,155.4 279.3,155.8 280.2,156.2 281.1,156.8 281.9,157.2 282.8,157.9 283.7,158.4 284.6,158.9 285.5,159.4 286.4,160.0 287.2,160.4 288.1,160.7 289.0,161.1 289.9,161.5 290.8,161.9 291.7,162.4 292.5,162.8 293.4,163.2 294.3,163.6 295.2,163.8 296.1,164.1 296.9,164.4 297.8,164.8 298.7,165.2 299.6,165.5 300.5,165.9 301.4,166.4 302.2,166.8 303.1,167.3 304.0,167.7 304.9,168.3 305.8,168.9 306.7,169.3 307.5,169.7 308.4,170.3 309.3,170.8 310.2,171.2 311.1,171.6 312.0,171.9 312.8,172.3 313.7,172.6 314.6,172.9 315.5,173.2 316.4,173.7 317.3,174.0 318.1,174.4 319.0,174.7 319.9,174.9 320.8,175.3 321.7,175.8 322.6,176.2 323.4,176.6 324.3,177.1 325.2,177.6 326.1,178.0 327.0,178.5 327.8,179.1 328.7,179.5 329.6,180.0 330.5,180.5 331.4,180.9 332.3,181.2 333.1,181.6 334.0,181.9 334.9,182.2 335.8,182.6 336.7,182.9 337.6,183.3 338.4,183.6 339.3,184.0 340.2,184.5 341.1,184.9 342.0,185.3 342.9,185.7 343.7,186.0 344.6,186.3 345.5,186.8 346.4,187.1 347.3,187.5 348.2,188.0 349.0,188.4 349.9,188.8 350.8,189.2 351.7,189.6 352.6,190.1 353.5,190.6 354.3,190.9 355.2,191.3 356.1,191.7 357.0,192.1 357.9,192.4 358.7,192.7 359.6,193.1 360.5,193.5 361.4,193.8 362.3,194.2 363.2,194.6 364.0,195.1 364.9,195.5 365.8,195.9 366.7,196.3 367.6,196.7 368.5,197.1 369.3,197.5 370.2,197.9 371.1,198.3 372.0,198.9 372.9,199.3 373.8,199.7 374.6,200.1 375.5,200.4 376.4,200.8 377.3,201.1 378.2,201.4 379.1,201.8 379.9,202.2 380.8,202.6 381.7,202.9 382.6,203.3 383.5,203.6 384.4,204.0 385.2,204.4 386.1,204.8 387.0,205.1 387.9,205.6 388.8,206.0 389.6,206.4 390.5,206.7 391.4,207.2 392.3,207.6 393.2,207.8 394.1,208.2 394.9,208.6 395.8,208.9 396.7,209.3 397.6,209.7 398.5,210.0 399.4,210.3 400.2,210.7 401.1,211.1 402.0,211.5 402.9,211.8 403.8,212.2 404.7,212.5 405.5,212.8 406.4,213.2 407.3,213.5 408.2,213.8 409.1,214.2 410.0,214.5 410.8,214.9 411.7,215.3 412.6,215.7 413.5,216.1 414.4,216.5 415.3,216.8 416.1,217.1 417.0,217.5 417.9,217.9 418.8,218.1 419.7,218.5 420.5,218.9 421.4,219.3 422.3,219.6 423.2,220.0 424.1,220.4 425.0,220.7 425.8,221.1 426.7,221.5 427.6,221.8 428.5,222.1 429.4,222.3 430.3,222.6 431.1,222.8 432.0,223.0 432.9,223.3 433.8,223.6 434.7,223.9 435.6,224.2 436.4,224.5 437.3,224.8 438.2,225.1 439.1,225.4 440.0,225.7 440.9,226.0 441.7,226.3 442.6,226.6 443.5,226.9 444.4,227.3 445.3,227.6 446.2,227.8 447.0,228.1 447.9,228.4 448.8,228.7 449.7,229.0 450.6,229.3 451.4,229.6 452.3,230.0 453.2,230.2 454.1,230.5 455.0,230.8 455.9,231.2 456.7,231.4 457.6,231.7 458.5,231.9 459.4,232.2 460.3,232.5 461.2,232.8 462.0,233.0 462.9,233.3 463.8,233.6 464.7,234.0 465.6,234.3 466.5,234.6 467.3,234.9 468.2,235.2 469.1,235.6 470.0,235.9 470.9,236.1 471.8,236.4 472.6,236.6 473.5,236.8 474.4,237.1 475.3,237.3 476.2,237.5 477.1,237.7 477.9,237.9 478.8,238.2 479.7,238.4 480.6,238.7 481.5,239.0 482.3,239.3 483.2,239.6 484.1,239.9 485.0,240.2 485.9,240.5 486.8,240.8 487.6,241.1 488.5,241.4 489.4,241.8 490.3,242.1 491.2,242.3 492.1,242.6 492.9,243.0 493.8,243.3 494.7,243.6 495.6,243.9 496.5,244.2 497.4,244.5 498.2,244.9 499.1,245.2 500.0,245.5 500.9,245.8 501.8,246.0 502.7,246.4 503.5,246.7 504.4,247.0 505.3,247.2 506.2,247.5 507.1,247.8 508.0,248.0 508.8,248.4 509.7,248.7 510.6,248.9 511.5,249.2 512.4,249.6 513.2,249.8 514.1,250.1 515.0,250.3 515.9,250.6 516.8,250.9 517.7,251.2 518.5,251.5 519.4,251.7 520.3,252.0 521.2,252.2 522.1,252.5 523.0,252.7 523.8,253.0 524.7,253.4 525.6,253.7 526.5,254.1 527.4,254.4 528.3,254.7 529.1,255.2 530.0,255.5 530.9,255.8 531.8,256.1 532.7,256.4 533.6,256.7 534.4,257.0 535.3,257.3 536.2,257.5 537.1,257.7 538.0,258.0 538.9,258.3 539.7,258.6 540.6,258.8 541.5,259.1 542.4,259.4 543.3,259.7 544.1,259.9 545.0,260.2 545.9,260.5 546.8,260.8 547.7,261.0 548.6,261.4 549.4,261.6 550.3,261.9 551.2,262.2 552.1,262.4 553.0,262.7 553.9,263.1 554.7,263.4 555.6,263.7 556.5,264.0 557.4,264.3 558.3,264.7 559.2,265.1 560.0,265.4 560.9,265.8 561.8,266.1 562.7,266.4 563.6,266.8 564.5,267.0 565.3,267.2 566.2,267.5 567.1,267.7 568.0,267.9 568.9,268.2 569.8,268.4 570.6,268.6 571.5,268.8 572.4,269.1 573.3,269.3 574.2,269.6 575.0,269.9 575.9,270.1 576.8,270.4 577.7,270.8 578.6,271.0 579.5,271.3 580.3,271.6 581.2,271.8 582.1,272.2 583.0,272.8 583.9,273.1 584.8,273.5 585.6,273.9 586.5,274.2 587.4,274.5 588.3,274.8 589.2,275.1 590.1,275.4 590.9,275.8 591.8,276.0 592.7,276.4 593.6,276.8 594.5,277.1 595.4,277.4 596.2,277.6 597.1,277.9 598.0,278.2 598.9,278.6 599.8,278.9 600.7,279.2 601.5,279.6 602.4,279.9 603.3,280.1 604.2,280.5 605.1,280.7 605.9,281.0 606.8,281.4 607.7,281.6 608.6,281.8 609.5,282.2 610.4,282.5 611.2,282.7 612.1,282.9 613.0,283.3 613.9,283.5 614.8,283.8 615.7,284.1 616.5,284.3 617.4,284.8 618.3,285.1 619.2,285.4 620.1,285.8 621.0,286.0 621.8,286.4 622.7,286.8 623.6,287.1 624.5,287.4 625.4,287.8 626.3,288.0 627.1,288.3 628.0,288.8 628.9,289.2 629.8,289.5 630.7,289.9 631.6,290.3 632.4,290.7 633.3,291.1 634.2,291.4 635.1,291.9 636.0,292.3 636.8,292.7 637.7,293.3 638.6,293.7 639.5,294.4 640.4,294.8 641.3,295.3 642.1,296.2 643.0,297.2 643.9,298.0 644.8,298.9 645.7,300.0 646.6,301.5 647.4,303.4 648.3,306.2" stroke="var(--accent)" stroke-width="2"/>
</g>
<g fill="var(--muted)" font-size="13" text-anchor="end">
<text x="70" y="24.5">1</text>
<text x="70" y="72.8">10⁻⁵</text>
<text x="70" y="121.2">10⁻¹⁰</text>
<text x="70" y="169.5">10⁻¹⁵</text>
<text x="70" y="217.8">10⁻²⁰</text>
<text x="70" y="266.2">10⁻²⁵</text>
<text x="70" y="314.5">10⁻³⁰</text>
</g>
<g fill="var(--muted)" font-size="13" text-anchor="middle">
<text x="78.0" y="328">0</text>
<text x="166.3" y="328">100</text>
<text x="254.6" y="328">200</text>
<text x="342.9" y="328">300</text>
<text x="431.1" y="328">400</text>
<text x="519.4" y="328">500</text>
<text x="607.7" y="328">600</text>
<text x="696.0" y="328">700</text>
</g>
<g fill="var(--ink)" font-size="17" text-anchor="middle">
<text x="387" y="354">step of the conjugate gradient method</text>
<text x="281.8" y="142.9" fill="var(--accent)" font-style="italic" text-anchor="start">error of the bound</text>
<text x="219.3" y="38" fill="var(--code-function)" font-size="15" text-anchor="start">residual replaced</text>
</g>
</svg>
<figcaption>The remaining solver error after each step of run H (108 811 unknowns). The error is the sum of the gains of all later steps. Its average factor per step is 0.902, 22 steps for one digit, and it is below 10⁻²⁴ after 501 steps. At the dotted lines, steps 151 and 390, the residual in quadruple precision replaces the residual of the steps.</figcaption>
</figure>

### How many digits are correct

$$
\small
\kappa = 0.660\,678\,154\,099\,567\,999\,156\,290\,15 .
$$

This is the value rounded to 26 places. Each run gives a lower bound of its discrete system, so a finer mesh gives a larger value. The question is how far the finest run, H, is below $\kappa$. Two measurements and one test answer it.

1. *One degree is a factor of about 11.* Run E is run C with one degree less, and it is $1.15\cdot10^{-24}$ below C. The dense table of Part II gives the factor 11 for one degree. So the degree of C leaves $1.1\cdot10^{-25}$.
2. *One unit of mesh depth is a factor of about 14.* Run F is run D with one unit less, and it is $1.35\cdot10^{-24}$ below D. By the rule of Appendix E the factor is $e^{8/3}=14.4$. So the edge of D leaves $1.0\cdot10^{-25}$.
3. *The two numbers predict the other runs.* They put C and D $1.1\cdot10^{-25}$ below $\kappa$, and H is above them by $1.2\cdot10^{-25}$. They put G $1.3\cdot10^{-27}$ and H $1.1\cdot10^{-28}$ below $\kappa$. That predicts $1.2\cdot10^{-27}$ between G and H, and the measured difference is $1.12\cdot10^{-27}$.

So the estimated mesh error of run H is $10^{-28}$, and the estimate of $\kappa$ ends in …290 145 6. The other errors of run H are smaller. The solver leaves $2\cdot10^{-29}$, by the square of its last residual. The product in quadruple precision has an error of $5\cdot10^{-29}$ of its size. The ends of the Gaussian sum leave out $2\cdot10^{-29}$ and $10^{-29}$, and G and H use different log steps.

The 26th decimal is robust. Run H is a lower bound, and it is already above …290 145, so the value rounds up to …290 15. To round to …290 16, $\kappa$ must be $9\cdot10^{-27}$ above run H, 90 times the estimated error. I state an absolute uncertainty of $10^{-27}$, ten times the estimate.

One limit is outside this argument. The published value, $0.66067815409957$, has 14 digits. Beyond them all runs use one method, one table program and one form of the Gaussian sum, and an error that all runs share cannot show in their agreement.

### The GPU at work

I recorded the state of the card each second during run H.

| Resource | Use in run H | For what |
|:---|---:|:---|
| GPU time | 93% busy | INT8 products, and the pass between them |
| GPU arithmetic | 68 TFLOPs | $1.8\cdot10^{13}$ INT8 operations in each step |
| GPU memory | 14.6 GB of 16.0 GB | see below |
| GPU power | 234 W of 320 W | |
| Main memory | 20.7 GB | tables in double-double, one remainder table |
| Processor | 32 threads | tables, remainders, last digits of each product |

The card has 9 728 CUDA cores. Each product is one program for the full card, and the driver reports the share of time and not the number of cores that work. Of the GPU memory, the remainder tables of the steps hold 8.8 GB, the FP64 tables of the rank-2 part 2.6 GB, the work arrays 0.4 GB and the desktop 2.1 GB. The memory of the card, not its speed, limits the mesh.

For the same job on the processor I measured one product of each kind on the mesh of run H, with the programs of Part II on 32 threads, and multiplied. I did not run the full job there.

| | Processor (Core i9-13900K) | GPU (RTX 4080) |
|:---|---:|---:|
| One step product | 8.0 s | 0.275 s |
| One product for the true residual | 154 s | 22 s |
| 647 steps and 3 true residuals | 94 min (estimate) | 4.2 min |

The solver is 23 times faster on the GPU. The tables take 13 minutes on the processor in both cases, so the full job of run H is 6 times faster.

**Checks.** For 12 layers with degree 4 and for 20 layers with degree 8, with the Gaussian sum of Part II, the solver and `cg.jl` agree in all 26 digits that `cg.jl` prints. On the same two meshes the product in quadruple precision differs from the double-double product of `cg.jl` by $3\cdot10^{-32}$ and $5\cdot10^{-32}$ of its size. A repeat of run C with a different order of the data in memory gave the same 594 steps and the same bound in all 30 printed digits.

The programs are [tables3.jl](tables3.jl) and [ozaki.jl](ozaki.jl). The second needs the package CUDA.jl and an NVIDIA GPU. These lines are run H:

```
julia -t auto tables3.jl tH.bin 35 21 0.75 24 12 -66 66 1280
julia -t auto ozaki.jl tH.bin 35 21 0.75
```

## Part IV. Ramm’s iteration on the cube

Put one unit of charge on an isolated metal cube. At equilibrium every face has the same potential $V$ relative to infinity. Since capacitance is charge divided by potential, the normalized capacitance is $\kappa=1/V$. Ramm starts with a uniform surface charge and uses Coulomb’s law to update its density. After each step he takes the reciprocal of the mean surface potential. As the charge approaches equilibrium, this number approaches $\kappa$. [Ramm’s 1970 paper, English translation, §2, equations (8)–(9)](https://www.math.ksu.edu/~ramm/papers/57j.pdf#page=3) and [Boikov and Ramm (2003), §9, equations (9.1)–(9.3)](https://arxiv.org/pdf/math/0301386#page=38)

<figure>
<svg viewBox="0 0 360 242" width="520" role="img" aria-label="One cube face and its enlarged upper left quarter. Two intervals on each axis form four patches. Four Gauss nodes lie inside each patch." style="max-width:100%;height:auto;font-family:inherit">
<rect x="12" y="72" width="46" height="46" fill="var(--accent)" fill-opacity=".12"/>
<g fill="none" stroke="var(--ink)" stroke-width="1.5">
<rect x="12" y="72" width="92" height="92"/>
<path d="M164 216 V36 H344"/>
</g>
<g fill="none" stroke="var(--muted)" stroke-dasharray="4 3">
<path d="M58 72 V164 M12 118 H104 M164 216 H344 V36"/>
</g>
<path d="M209 36 V216 M164 81 H344" fill="none" stroke="var(--rule)"/>
<path d="M42 89 L121 43 H151 M145 39 L151 43 L145 47" fill="none" stroke="var(--muted)"/>
<g fill="var(--accent)">
<circle cx="173.5096" cy="45.5096" r="2.8"/>
<circle cx="173.5096" cy="71.4904" r="2.8"/>
<circle cx="173.5096" cy="109.5289" r="2.8"/>
<circle cx="173.5096" cy="187.4711" r="2.8"/>
<circle cx="199.4904" cy="45.5096" r="2.8"/>
<circle cx="199.4904" cy="71.4904" r="2.8"/>
<circle cx="199.4904" cy="109.5289" r="2.8"/>
<circle cx="199.4904" cy="187.4711" r="2.8"/>
<circle cx="237.5289" cy="45.5096" r="2.8"/>
<circle cx="237.5289" cy="71.4904" r="2.8"/>
<circle cx="237.5289" cy="109.5289" r="2.8"/>
<circle cx="237.5289" cy="187.4711" r="2.8"/>
<circle cx="315.4711" cy="45.5096" r="2.8"/>
<circle cx="315.4711" cy="71.4904" r="2.8"/>
<circle cx="315.4711" cy="109.5289" r="2.8"/>
<circle cx="315.4711" cy="187.4711" r="2.8"/>
</g>
<g fill="var(--ink)" font-size="13">
<text x="58" y="184" text-anchor="middle">One face</text>
<text x="164" y="26">Cube corner</text>
<text x="344" y="235" text-anchor="end">Face centre</text>
</g>
</svg>
<figcaption>One quarter of a unit cube face, enlarged at right. Solid outer lines are cube edges. Dashed lines are lines of symmetry. Each axis has two intervals, of lengths 1/8 and 3/8 measured from the edge inward. The dots are the two Gauss nodes in each direction on each patch, giving 16 potential values.</figcaption>
</figure>

The small square at the cube corner and the large square at the face centre each contain four nodes. This puts the nodes closer together near the edges, where the charge density grows. In one transfer, the program updates the potential at each dot by integrating over the other five faces. Cube symmetry supplies their values from the same quarter-face mesh.

Ramm derives the formula from the mean surface potential in §3.1 of his book. Theorem 3.1 gives an error bound for each successive capacitance estimate. [*Wave Scattering by Small Bodies of Arbitrary Shapes*, pp. 25–27 (PDF)](https://www.math.ksu.edu/~ramm/papers/476.pdf#page=43)

### The surface integral

The electric field inside the metal is zero. Just inside a flat face at $y$, charge on that face produces an inward normal field of magnitude $2\pi\sigma(y)$ in these units. At equilibrium the other five faces supply an equal outward component. Ramm uses this balance to compute the next density from the current one. Write $\Gamma$ for the six faces and $n_y$ for the outward unit normal at $y$. The unit cube has surface area six, so the starting density is $\sigma_0=1/6$.

$$
\small
\begin{aligned}
k(x,y)&=\frac{n_y\cdot(y-x)}{2\pi |x-y|^3},\\[4pt]
\sigma_{j+1}(y)&=\int_\Gamma k(x,y)\,\sigma_j(x)\,dS_x .
\end{aligned}
$$

The weight has a geometric meaning. Seen from $x$, a patch of area $dS_y$ covers a fraction $k(x,y)\,dS_y$ of the inward hemisphere. Ramm’s update assigns that fraction of the charge at $x$ to the patch. Every inward ray meets another face, so the fractions sum to one and each step preserves the total charge.

The program evaluates the same integrals in a different order. It starts with the potential $v_0$ of the uniform charge. At each $x$ it averages the preceding values $v_j(y)$ with the same weights. Interchanging the surface integrals gives the same capacitance estimate at every step,

$$
\small
\begin{aligned}
v_0(x)&=\frac16\int_\Gamma\frac{dS_y}{|x-y|},\\[4pt]
v_{j+1}(x)&=\int_\Gamma k(x,y)v_j(y)\,dS_y,\\[4pt]
\kappa_j&=\left(\frac16\int_\Gamma v_j(x)\,dS_x\right)^{-1}.
\end{aligned}
$$

### Ramm’s iteration on six GPU meshes

I used cube symmetry to store the potential on one quarter of a face. Along each half-edge, the $L$ intervals get smaller toward the edge, where the charge density grows. Successive distances to the edge have ratio $1/4$. Each interval has $k$ Gauss nodes, so the program stores $(kL)^2$ potential values. The order $q$ sets the number of Gauss nodes used to integrate on a subinterval.

For adjacent faces I approximated the kernel factor $|x-y|^{-3}$ by a sum of Gaussians. Each Gaussian splits into functions of one coordinate, so the GPU can apply the transfer without storing the full matrix. The opposite face stays a full cube width away, so I interpolated its smooth kernel on a coarser grid. Ozaki scheme II uses 8-bit integer matrix products and reconstructs each sum from its remainders before rounding to the working precision. [Ozaki, Uchino and Imamura (2025)](https://arxiv.org/abs/2504.08009)

| Nodes $k$ | Layers $L$ | Gauss order $q$ | Gaussians | Fraction bits | Steps | Solver time |
|---:|---:|---:|---:|---:|---:|---:|
| 55 | 38 | 73 | 2 399 | 155 | 145 | 16.2 s |
| 72 | 48 | 89 | 3 436 | 187 | 175 | 115.3 s |
| 96 | 64 | 110 | 5 064 | 251 | 145 | 1 925.0 s |
| 105 | 68 | 114 | 5 254 | 251 | 120 | 941.9 s |
| 108 | 70 | 119 | 5 688 | 283 | 140 | 2 297.1 s |
| 114 | 74 | 122 | 5 884 | 283 | 175 | 4 465.8 s |

The first two rows start from the uniform charge potential. A Chebyshev recurrence combines successive transfers to speed convergence. For each finer mesh I transferred a trial function and computed its correction on that mesh. The 96- and 114-node runs started from the 72-node mesh. The 105- and 108-node runs started from the 96-node mesh. On the 72-node mesh I checked this procedure against the uniform start. The two starts differed by $4.23\cdot10^{-54}$ in the final capacitance. The times above exclude the earlier runs and the construction of the integration tables. [Golub and Varga (1961)](https://www.math.kent.edu/~varga/pub/paper_17.pdf) and [Barrett et al., *Templates for the Solution of Linear Systems*](https://www.netlib.org/linalg/old_html_templates/subsection2.6.3.9.html)

| Mesh comparison | Absolute change in $\kappa$ | Matching rounded places |
|:---|---:|---:|
| 55 to 72 nodes per interval | $8.66\cdot10^{-36}$ | 34 |
| 72 to 96 nodes per interval | $3.25\cdot10^{-44}$ | 42 |
| 96 to 105 nodes per interval | $2.07\cdot10^{-56}$ | 55 |
| 105 to 108 nodes per interval | $9.14\cdot10^{-61}$ | 60 |
| 108 to 114 nodes per interval | $3.25\cdot10^{-62}$ | 60 |

The 105-, 108- and 114-node meshes give the same 60-place estimate,

$$
\small
\begin{aligned}
\kappa \approx 0.&660\,678\,154\,099\,567\,999\,156\,290\,145\,458\\
&399\,859\,553\,181\,766\,132\,592\,953\,444\,905 .
\end{aligned}
$$

At 61 places the 108-node result rounds to a final digit of 4 and the 114-node result to 5. The last 20 steps on the 114-node mesh changed the estimate by $9.67\cdot10^{-76}$. All three meshes could share a spatial error.

The finest mesh has 8 436 nodes along each half-edge. One square field holds 71 166 096 values at 36 bytes each, or 2.56 GB.

The new estimate rounds to Part III’s result at 26 places. It lies $7.56\cdot10^{-29}$ below the printed value of run H. That difference is within Part III’s stated uncertainty of $10^{-27}$. The lower-bound principle applies to the exact trial energy. Run H used rounded tables and products.

### Error of the exact iteration

After folding the six faces onto one square and averaging over its eight symmetries, the probability densities for rays from any two starting points share a common part of mass at least $\delta$. Thus each exact transfer reduces the range of a symmetric potential by a factor at most $1-\delta$. The bounds $1/\sqrt3\le v_0\le2\sqrt\pi$ then give

$$
\small
\begin{aligned}
\delta &= \frac{6}{\pi\sqrt{3/2}}\arctan\frac{1}{4\sqrt3},\\[4pt]
|\kappa_j-\kappa|&\le 3(2\sqrt\pi-1/\sqrt3)(1-\delta)^j.
\end{aligned}
$$

For the cube, $\delta\approx0.22353528$. After 394 ordinary transfers this bound is below $4.55\cdot10^{-43}$ if every integral is exact. The GPU runs use an accelerated recurrence and numerical quadrature. The mesh comparisons above measure how their estimates change on refinement.

The new run logs store each reciprocal capacitance as an integer times $2^{-b}$, where $b$ is the number of fractional bits in the run table. Taking its reciprocal gives the estimate before decimal rounding. [60-place mesh results](ramm-60-places.zip)

The archive for the 55-, 72- and 96-node meshes includes a short program that reproduces the rounding directly from the saved integer results. It also contains the GPU source and both continuum bound calculations. The earlier runs include independent checks of the first transfer and the derivation of $\delta$. [Fine meshes, run logs and bounds](ramm-refinement.zip) and [earlier runs and derivation](ramm-part-iv.zip)

## Appendices

### A. The shell recursion

The energy of two shells of radii $R$ and $S$, with centres at distance $d$, is

$$
\small
G(R,S,d)=
\begin{cases}
1/\max(R,S), & d \le |R-S|\\[4pt]
\dfrac{1}{d}\left(1-\dfrac{(R+S-d)^2}{4RS}\right), & |R-S| < d < R+S\\[8pt]
1/d, & d \ge R+S.
\end{cases}
$$

The three cases correspond to containment, partial overlap and disjoint interiors.

The three objects have a simple meaning. $G$ holds the energies of the shells. $L$ makes the shells independent: it is the Gram–Schmidt process with the energy as the scalar product, and it replaces the shells one by one with charge distributions $e_0, e_1, \dots$ that have unit energy and zero mutual energy. The number $z_j$ is the total charge of $e_j$. The series is then Parseval's identity: the equilibrium charge is $\sum z_j e_j$, and its energy $\kappa$ is $\sum z_j^2$.

The series is also a recursion. Shell $n$ needs its energies $G_{nj}$ with the shells before it and the rows of $L$ before it:

$$
\small
\begin{gathered}
L_{nj} = \frac{1}{L_{jj}}\Big(G_{nj} - \sum_{k<j} L_{nk} L_{jk}\Big), \qquad
L_{nn}^2 = G_{nn} - \sum_{k<n} L_{nk}^2, \\[6pt]
z_n = \frac{1}{L_{nn}}\Big(1 - \sum_{k<n} L_{nk}\, z_k\Big).
\end{gathered}
$$

The sum in $z_n$ is the potential of the best charge so far, averaged over the new shell, so the numerator is what the potential there still lacks to 1. $L_{nn}^2$ is the energy of the part of the new shell that the earlier shells cannot imitate. The new term $z_n^2$ is the square of the first divided by the second. The recursion keeps all earlier rows: term $n$ costs about $n^2$ operations.

By hand, for the first two shells: the inscribed sphere has $G_{00} = 1/R = 2$, thus $L_{00} = \sqrt2$ and $z_0 = 1/\sqrt2$. The second shell has the radius $\frac14$ and the distance $\frac{\sqrt3}{4}$ to the first one. They overlap, and the energy formula gives $G_{10} = 3 - \frac{2}{\sqrt3}$ and $G_{11} = 4$. Then $L_{10} = G_{10}/\sqrt2$, $L_{11}^2 = 4 - G_{10}^2/2 = 2\sqrt3 - \frac76$ and $z_1 = (1 - G_{10}/2)/L_{11}$.

The centres and radii are rational, the distances are square roots of rationals, and the recursion needs only arithmetic and square roots, so each $z_j$ is an algebraic number. The first two are

$$
z_0^2 = \frac12, \qquad z_1^2 = \frac{\left(\frac1{\sqrt3}-\frac12\right)^2}{2\sqrt3-\frac76} = 0.002604\ldots .
$$

### B. Closed-form integrals for the patch system

A matrix entry starts as four integrals, two surface coordinates on each of two patches. For basis functions $f$ on $P$ and $g$ on $Q$, the interaction is

$$
\int_P\!\int_Q \frac{f(x)g(y)}{|x-y|}\,dS_y\,dS_x.
$$

The program approximates the Coulomb kernel by a finite sum. For each term in that sum the spatial integrals have closed forms.

$$
\frac1r = \frac{2}{\sqrt\pi}\int_0^\infty e^{-t^2 r^2}\,dt \;\approx\; \sum_k w_k\, e^{-t_k^2 r^2}.
$$

With $t=e^u$, the trapezoidal rule uses equally spaced values of $u$. The infinite grid has a relative discretization error that oscillates with $\ln r$. Its leading bound is $2\sqrt2\,e^{-\pi^2/(2h)}$ for step $h$. Truncating the grid at either end gives a separate error.

Each Gaussian factors by coordinate. Integration by parts differentiates the Legendre polynomials until they vanish. Only endpoint terms remain. They contain the repeated integrals of the Gaussian from zero to $v$, where $v$ is a difference of endpoints. Write $F_0(v)=e^{-t^2v^2}$, and let $F_k$ be the integral of $F_{k-1}$ from zero to $v$. The first two are

$$
\small
\begin{aligned}
F_1(v)&=\int_0^v e^{-t^2x^2}\,dx=\frac{\sqrt\pi}{2t}\operatorname{erf}(tv),\\[6pt]
F_2(v)&=\int_0^v (v-x)\,e^{-t^2x^2}\,dx\\[6pt]
&=v\,F_1(v)+\frac{e^{-t^2v^2}-1}{2t^2},
\end{aligned}
$$

and for each $k\ge1$

$$
\small
\begin{aligned}
&F_{k+1}(v)=\int_0^v \frac{(v-x)^k}{k!}\,e^{-t^2x^2}\,dx\\[6pt]
&\quad=\frac{v}{k}\,F_k(v)+\frac{1}{2t^2k}\Big(F_{k-1}(v)-\frac{v^{k-1}}{(k-1)!}\Big).
\end{aligned}
$$

Each $F_k$ is thus a combination of $\operatorname{erf}(tv)$, $e^{-t^2v^2}$ and polynomials in $v$. For a negative argument, $F_k(-v)=(-1)^kF_k(v)$. For $tv<0.75$ the program takes the two highest $F_k$ from their power series and uses the last formula downward. This evaluates each spatial factor, including those for touching patches.

**1. The Gaussians.** Take $t_k = e^{0.12\,k}$ and $w_k = \frac{2}{\sqrt\pi}\, 0.12\, t_k$ for $k = -350, \dots, 366$. These are the values of `patches.jl`. They are sufficient for 18 digits. The conjugate gradient runs in Part II use a smaller step and a wider range.

**2. One edge.** Choose functions $\varphi_1, \dots, \varphi_N$ of one variable on the edge $[-\frac12, \frac12]$. Here each is a Legendre polynomial on one interval of the mesh, and zero outside it. With the mesh nodes $x_0 < x_1 < \dots$ and the interval $[x_i, x_{i+1}]$ of length $h_i$, the function of degree $n$ on this interval is

$$
\small
\varphi_{i,n}(x) = \frac{1}{h_i}\, P_n(\xi), \qquad \xi = \frac{2x - x_i - x_{i+1}}{h_i} \in [-1, 1],
$$

where $P_0 = 1$, $P_1 = \xi$, $P_2 = \frac12(3\xi^2 - 1)$, and so on. The variable $\xi$ stretches the interval to $[-1, 1]$, where the Legendre polynomials live. The index $a$ counts the pairs $(i, n)$. The function of degree 0 is the uniform charge 1 on the interval. The higher degrees have the total charge 0, because $\int_{-1}^{1} P_n = 0$ for $n \ge 1$: they only move charge inside the interval, as a slope, a curvature, and so on. This normalization gives mass 1 to an unreflected degree-zero function.

The mesh has $I$ layers on each half-edge. The node positions and the degree on each interval follow the grading rules in [Appendix C](#c-mesh-grading-and-the-density-on-one-patch).

The density is the same on both halves, so the program uses each function together with its mirror image, $\varphi(x) + \varphi(-x)$, as one function. Its mass $m_a$ is 2 for degree zero and 0 for higher degrees. The tables below use these reflected functions.

For each $t = t_k$ make two tables and note the charges:

$$
\small
\begin{gathered}
A_{ac} = \iint \varphi_a(x)\, \varphi_c(x')\, e^{-t^2 (x-x')^2}\, dx\, dx', \\[6pt]
s_a = \int \varphi_a(y)\, e^{-t^2 (1/2-y)^2}\, dy, \qquad
m_a = \int \varphi_a(y)\, dy .
\end{gathered}
$$

Each table entry is a sum of integrals over single intervals, and these have exact values. Take a polynomial $\varphi$ on $[x_i,x_{i+1}]$ and a polynomial $\psi$ on $[x_j,x_{j+1}]$, and write $\varphi^{(\ell)}$ for the derivative of order $\ell$. A square bracket with limits is the value at the upper limit minus the value at the lower limit. Then

$$
\small
\begin{aligned}
&\int_{x_i}^{x_{i+1}}\!\varphi(y)\,e^{-t^2(1/2-y)^2}\,dy\\[2pt]
&\quad=-\sum_{\ell\ge0}\Big[\varphi^{(\ell)}(y)\,F_{\ell+1}\big(\tfrac12-y\big)\Big]_{y=x_i}^{x_{i+1}},\\[10pt]
&\int_{x_i}^{x_{i+1}}\!\!\int_{x_j}^{x_{j+1}}\!\varphi(x)\,\psi(x')\,e^{-t^2(x-x')^2}\,dx'\,dx\\[2pt]
&\quad=\sum_{\ell,\ell'\ge0}(-1)^{\ell+1}\Big[\Big[\varphi^{(\ell)}(x)\,\psi^{(\ell')}(x')\,F_{\ell+\ell'+2}(x-x')\Big]_{x=x_i}^{x_{i+1}}\Big]_{x'=x_j}^{x_{j+1}}.
\end{aligned}
$$

The sums stop at the degrees of the polynomials. The second formula is the same for two intervals that are apart, that touch, or that are one interval.

**3. One face.** The trial charges on a face are the products $\varphi_a(x)\,\varphi_b(y)$, and the density is $\sum C_{ab}\, \varphi_a(x)\, \varphi_b(y)$. The numbers $C_{ab}$ are the only unknowns. All six faces carry the same density. The energy of the product $(a,b)$ on one face with the product $(c,d)$ on all six faces is

$$
\small
H_{ab,cd} = \sum_k w_k \Big[ \big(1 + e^{-t_k^2}\big) A_{ac} A_{bd} + 2\, A_{ac}\, s_b\, s_d + 2\, s_a\, A_{bc}\, s_d \Big].
$$

The first term is the face itself and the opposite face, at distance 1. The other two are the four adjacent faces.

Here $H$ acts on a symmetric coefficient array. With the finite Gaussian sum, $\kappa_M$ denotes the capacitance of that discrete system. The right side has entries $m_{ab}=m_am_b$. At the discrete solution, $\kappa_M=6m^{\mathsf T}C$ for $M$ independent coefficients.

**4. A one-function check.** Take one function, $\varphi = 1$ on the full edge: a uniformly charged cube. The two factors are

$$
\small
\begin{aligned}
A(t) &= \int_{-1/2}^{1/2}\!\int_{-1/2}^{1/2} e^{-t^2(x-x')^2}\,dx'\,dx\\[6pt]
&= \frac{\sqrt\pi\, t\, \operatorname{erf} t + e^{-t^2} - 1}{t^2},\\[6pt]
s(t) &= \int_{-1/2}^{1/2} e^{-t^2(1/2-y)^2}\,dy = \frac{\sqrt\pi\, \operatorname{erf} t}{2t}.
\end{aligned}
$$

These are $2F_2(1)$ and $F_1(1)$, for example $A(1) = 0.861528$ and $s(1) = 0.746824$. The system is one equation, and

$$
\small
\begin{gathered}
h = \sum_k w_k \Big[ \big(1 + e^{-t_k^2}\big) A(t_k)^2 + 4\, A(t_k)\, s(t_k)^2 \Big] = 9.2475851, \\[6pt]
\kappa_1 = \frac6h \approx 0.648818 .
\end{gathered}
$$

A coarse Gaussian sum with step $0.5$ and 33 terms from $e^{-8}$ to $e^8$ already gives $0.6490$ in this example.

#### Accuracy of the Gaussian sum

Step sizes $0.20$, $0.15$ and $0.12$ shifted the calculated capacitance by $2\cdot10^{-13}$, $8\cdot10^{-17}$ and $5\cdot10^{-22}$ relative to a finer sum. The kernel error oscillates with distance and partly cancels in the energy. The programs form $\ln t_k$ as a rational number and evaluate $t_k$ with 1024-bit arithmetic.

The omitted tails also matter. On the 12-layer test, extending the lower end from $e^{-42}$ to $e^{-56}$ decreased the capacitance by $2.7\cdot10^{-19}$. A further extension to $e^{-70}$ left all 24 tested digits unchanged. Extending the upper end from about $e^{44}$ to $e^{52}$ shifted it by $2.8\cdot10^{-20}$. This accounts for the upward shift of about $3\cdot10^{-19}$ in the dense table. The final runs use $e^{-56}$ to $e^{60}$ and step $0.10$.

### C. Mesh grading and the density on one patch

**The density on one patch.** A patch is the product of the interval $i$ in $x$ and the interval $j$ in $y$. On it the density is

$$
\small
\sigma(x, y) = \frac{1}{h_i h_j} \sum_{n=0}^{p_i} \sum_{m=0}^{p_j} C_{(i,n)(j,m)}\, P_n(\xi)\, P_m(\eta),
$$

where $\xi$ and $\eta$ are $x$ and $y$ stretched to $[-1, 1]$ on the patch. The products $P_n(\xi) P_m(\eta)$ are fixed shapes, and each has its own coefficient. Their sum is one polynomial, of degree $p_i$ in $x$ and $p_j$ in $y$. So "a sum of many polynomials" and "one polynomial of high degree" are the same statement. A patch of degree 10 in both directions has $11 \times 11 = 121$ products. Only the product $n = m = 0$ has a total charge, and its coefficient is the charge of the patch. All the others have the total charge 0 and only move charge inside the patch. Nothing joins the polynomials of two adjacent patches: the density can jump at a patch border, and it can be negative at a point. The lower bound is true for each trial charge, so neither does harm.

**Patch widths.** On the positive half-edge, the interior nodes are $x_i=\tfrac12\tanh(iT/I)$ for $0\le i<I$. The program sets the final node to $x_I=1/2$ and reflects the nodes across the face centre. Near the centre, $\tanh u$ is nearly linear. Near the edge, the distance of an interior node from the edge is

$$
d_i=\tfrac12-x_i=\frac{1}{1+e^{2iT/I}}.
$$

Thus successive interior distances near the edge have almost constant ratio $q=e^{-2T/I}$. The layer width is then proportional to its distance from the edge. The power $d^{-1/3}$ has the same relative variation on each such layer. Any mesh with the same ratios there has this property. The parameter $T$ sets the nominal edge scale $e^{-2T}$. The actual width of the final interval is $d_{I-1}$, because the final node lies on the edge.

**Polynomial degrees.** Number the intervals $e=1,\ldots,I$ from centre to edge. Starting at degree zero on the last interval, the code rounds $\gamma(I-e)$ to the nearest integer and caps it at the chosen top degree. Here $\gamma$ is the degree increase per layer away from the edge. On a face this rule applies in each coordinate independently.

Why vary the degree if the relative variation is already the same on each layer? In the edge model, a degree-$p$ polynomial has relative misfit on the scale $\rho^{-p}$, where $\rho=(1+\sqrt q)/(1-\sqrt q)$. The charge per unit edge length scales as $d^{2/3}$. The model weights the squared relative misfit by the squared layer charge. Moving one layer toward the edge reduces that weight by $q^{4/3}$, while lowering the degree by $\gamma$ increases the squared misfit by about $\rho^{2\gamma}$. The two balance when

$$
q^{4/3}\rho^{2\gamma}\approx 1.
$$

For the dense runs with $I=23$ and $T=16$, $q$ is close to $1/4$ and $\rho$ to 3. The model gives a degree decrease of about $0.8$ per layer. The code uses $0.75$ on these meshes. It sets the widths and degrees before the solve. The model gives a design target for the layers. The full Coulomb energy also contains mutual energies between different patches.

A model with one edge shows the size of the effect. Take the density $d^{-1/3}$, fit it on each interval, and take the interval length times the integral of the squared misfit as the error of the interval. Three meshes with 182 unknowns each, the first with the 23 layers and the degrees of the runs:

| Mesh | Intervals | Smallest interval | Sum of the errors |
|:---|---:|:---|:---|
| Fixed ratio, degrees 10 to 0 | 23 | $5\cdot10^{-14}$ | $6\cdot10^{-15}$ |
| Equal charge, degrees 10 to 0 | 23 | $5\cdot10^{-3}$ | $6\cdot10^{-4}$ |
| Equal charge, degree 0 | 182 | $2\cdot10^{-4}$ | $1\cdot10^{-5}$ |

On the first mesh the charge of an interval changes by 8 orders of magnitude from the centre to the edge, and the error stays between $10^{-20}$ and $10^{-15}$. On the meshes of equal charge it is the opposite, and the interval at the edge holds almost all of the error. The reason is the count: $n$ intervals of equal charge have their nodes at $d \propto (i/n)^{3/2}$, so the smallest is $n^{-3/2}$, and $10^{-13}$ would need some $10^{8}$ intervals. For these three meshes the graded polynomial fit gives the smallest model error.

**Uniform patches.** Can the polynomials be left out? The program can do it: degree 0 on all patches, and more layers on the same $\tanh$ mesh.

| Layers | Unknowns | $\kappa_N$ | $\kappa - \kappa_N$ |
|---:|---:|:---|:---|
| 8 | 36 | 0.658542980 | $2.1\cdot10^{-3}$ |
| 16 | 136 | 0.660434935 | $2.4\cdot10^{-4}$ |
| 32 | 528 | 0.660649605 | $2.9\cdot10^{-5}$ |

Four times more unknowns divide the error by about $8.5$. This is a power law, near $M^{-1.6}$ for $M$ unknowns, and sixteen digits would need about $10^{10}$ unknowns. The error of a uniform patch is in proportion to its size divided by its distance to the edge, and only a smaller step from layer to layer can decrease it. The table uses a fixed mesh depth $T$, so adding layers brings the geometric ratio closer to one. More layers at a fixed step would only extend the mesh toward the edge, and would not help. With the polynomials, 903 unknowns give $1.5\cdot10^{-7}$.

**Exponential convergence.** Take $L$ layers and a top degree in proportion to $L$. The error has two sources. The first is the last layer, which touches the edge. No polynomial fits a power at its singular point, so this error stays, but the layer is small, $q^{L}$, and its share falls like a power of $q^{L}$. The second is the misfit on all other patches, which falls like $\rho^{-2p}$ with $p$ in proportion to $L$. Both are $e^{-cL}$ for some $c$. Now count the unknowns. The edge has about $L \cdot p/2$ functions, which is in proportion to $L^2$, and the face has one unknown for each pair of them, in proportion to $L^4$. Thus

$$
\kappa - \kappa_M \approx e^{-b\, M^{1/4}},
$$

for $M$ unknowns. A fixed degree gives only a power of $M$. In the first four rows of the dense Cholesky table, the logarithm of the error falls by $3.5$ to $4.6$ for each unit of $M^{1/4}$. This paragraph is an argument, not a proof. The references below give proofs for related geometries.

### D. Conjugate gradient in exact and floating-point arithmetic

**The product.** The two solvers use the same product. For one Gaussian it is $(1 + e^{-t^2})\,A C A + 2\,(A C s)\,s^{\mathsf T} + 2\,s\,(A C s)^{\mathsf T}$, where $C$ is the symmetric $N\times N$ matrix of the unknowns. One product for $K$ Gaussians costs about $4KN^3$ operations, and it needs only the tables: $KN^2$ numbers. There are $M = N(N+1)/2$ unknowns, so for fixed $K$ the table storage grows linearly with $M$.

**The method.** The conjugate gradient method of Hestenes and Stiefel, *Methods of conjugate gradients for solving linear systems* (1952), solves a system with a symmetric positive definite matrix, and it needs only such products. Start with no charge, $C_0 = 0$. The residual $r = m - HC$ is what the potential still lacks to 1, tested with each trial function. Divide it by the diagonal of $H$ to get $z$: this is the scaling to a unit diagonal of the Cholesky method. The first direction is $d_0 = z_0$, and each step is

$$
\small
\begin{gathered}
\alpha_k = \frac{r_k^{\mathsf T} z_k}{d_k^{\mathsf T} H d_k}, \qquad
C_{k+1} = C_k + \alpha_k d_k, \qquad
r_{k+1} = r_k - \alpha_k H d_k, \\[6pt]
d_{k+1} = z_{k+1} + \frac{r_{k+1}^{\mathsf T} z_{k+1}}{r_k^{\mathsf T} z_k}\, d_k .
\end{gathered}
$$

One step needs one product $Hd_k$ and some sums.

**The two conditions.** In exact arithmetic the method converges strictly on two conditions. *Strictly* means that the bound of each step is above the bound of the step before it, and that no bound is above $\kappa_M$, the value of the full system. The conditions are:

1. *Symmetry.* $D^{\mathsf T} H C = C^{\mathsf T} H D$ for each two trial charges $C$ and $D$.
2. *Positivity.* $C^{\mathsf T} H C > 0$ for each trial charge $C$ that is not zero.

A matrix with the two properties is named symmetric positive definite. Here the two are statements about energy. The number $6\,D^{\mathsf T} H C$ is the mutual energy of the charges $C$ and $D$, and a mutual energy does not depend on the order of the two charges. The number $6\,C^{\mathsf T} H C$ is the energy of the charge $C$, and the energy of a charge is positive. But the one-face formula in Appendix B does not have the two properties by itself. Each needs one more fact.

*Symmetry needs a symmetric $C$.* The formula for $H_{ab,cd}$ is not symmetric: its last term, $s_a A_{bc} s_d$, changes when $(a,b)$ and $(c,d)$ change places. The product $D^{\mathsf T}HC$ is the energy of $D$ on one face with $C$ on all six faces. It is one sixth of the mutual energy of the two full charges only if the charge has all the symmetries of the cube, and that needs $C_{ab} = C_{ba}$. So condition 1 is true for symmetric $C$ and $D$ only, and all charges, residuals and directions of the method must be symmetric. For 12 layers and degree 4, the two sides of condition 1 agree to 15 digits for two random symmetric matrices, and they differ by 16% for two random matrices that are not symmetric.

*Positivity needs a positive sum of Gaussians.* The program does not have $1/r$. It has a finite sum of Gaussians, and the energy in condition 2 is the energy with that sum. Each Gaussian gives a positive energy by itself. For a charge density $\rho$ with the Fourier transform $\hat\rho$,

$$
\small
\begin{gathered}
\iint \rho(x)\,\rho(y)\, e^{-t^2 |x-y|^2}\, dx\, dy \\[6pt]
= \frac{1}{8\,\pi^{3/2}\, t^3} \int |\hat\rho(k)|^2\, e^{-|k|^2/4t^2}\, dk \;>\; 0 .
\end{gathered}
$$

The weights $w_k$ are positive, so a sum of any number of Gaussians gives a positive energy. The step and the range of the sum change the value of $\kappa_M$, but they cannot break condition 2. The trial functions are independent, so a $C$ that is not zero is a charge that is not zero.

**Strict convergence.** With the two conditions the method has three properties, and the capacitance gives each of them a meaning.

*Each step increases the bound.* Each $C_k$ is a trial charge, so it has its own lower bound $\kappa_k = 6\,(2\,m^{\mathsf T}C_k - C_k^{\mathsf T}HC_k)$. One step changes it by

$$
\kappa_{k+1} - \kappa_k = 6\,\alpha_k\, r_k^{\mathsf T} z_k > 0 .
$$

By condition 1 the residual is in proportion to the gradient of the bound, so the step goes in a direction in which the bound rises. Condition 2 makes $d^{\mathsf T}Hd$ positive: it is the energy of the direction. The number $r^{\mathsf T}z$ is a sum of squares, each divided by a diagonal entry of $H$, and such an entry is an energy too. So the step size $\alpha_k$ and the gain are positive while the residual is not zero. The bounds increase at each step. They cannot oscillate, and they cannot pass $\kappa_M$.

*Each step is the best one.* $C_k$ has the smallest energy of the error among all charges that $k$ products can build from the right side. In exact arithmetic the method ends with the exact solution after $M$ steps at most.

*The error falls at least geometrically.* The energy of the error, which is the error in the discrete capacitance, is not more than $4\,\big((\sqrt c - 1)/(\sqrt c + 1)\big)^{2k}$ times its first value, where $c$ is the condition number of the scaled matrix.

These properties are known, also in this form. The value $m^{\mathsf T}H^{-1}m$ is a quadratic form of the inverse matrix. Golub and Meurant, [*Matrices, moments and quadrature II; how to compute the norm of the error in iterative methods*](https://doi.org/10.1007/BF02510247) (1997) and the book *Matrices, Moments and Quadrature with Applications* (2010), show that the conjugate gradient steps are a Gauss quadrature rule for such a form, and that this rule gives a lower bound. That is the series of gains above. They also give an upper bound, from a Gauss–Radau rule and a lower bound of the smallest eigenvalue. Here it would enclose the error of the solver from the two sides. It would be an upper bound of $\kappa_M$, the value of the system, and not of $\kappa$. I did not use it.

The condition number is small and grows slowly. I measured it from the step sizes, and for the two smallest sizes also from the full matrix, with the same result:

| Layers | Top degree | Edge functions $N$ | Unknowns | Condition number | Steps to $10^{-13}$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 2 | 19 | 190 | 231 | 105 |
| 12 | 4 | 42 | 903 | 629 | 191 |
| 16 | 6 | 73 | 2 701 | 1 080 | 269 |
| 20 | 8 | 112 | 6 328 | 1 550 | 323 |
| 23 | 10 | 182 | 16 653 | 2 110 | 356 |
| 27 | 14 | 268 | 36 046 | 2 680 | 421 |

It is about 10 to 15 times $N$, so the steps grow like $\sqrt N$, which is $M^{1/4}$. The reported runs use only diagonal preconditioning.

**Symmetry in floating point.** Condition 1 needs symmetric matrices, and rounding does not keep a matrix symmetric. The program keeps all matrices of the method symmetric in all bits, in three places.

- *The product.* For symmetric $A$ and $C$ the computed $ACA$ is not exactly symmetric. With the parameters of run A, 33 339 of the 35 778 pairs of entries $(a,b)$ and $(b,a)$ of the first product differ, by up to $8\cdot10^{-8}$ of their size. After each product the program replaces the entries $(a,b)$ and $(b,a)$ by their mean. All other operations of a step work on one entry at a time, so the charge, the residual and the direction then stay symmetric in all bits.
- *The scaling.* The method divides the entry $(a,b)$ of the residual by $P_{ab}$, the diagonal entry of $H$ for the charge $\varphi_a\varphi_b + \varphi_b\varphi_a$. The program calculates $P_{ab}$ and $P_{ba}$ with the same operations, so they are equal in all bits.
- *The residual in double-double.* The program calculates one triangle of the product and copies it to the other.

**Positivity in floating point.** Condition 2 is true for the exact tables. The program must keep it for the rounded ones.

- *The tables.* The integrals in one variable are sums of large terms that cancel. The program calculates them with 1024-bit numbers. With 2048-bit numbers the bound is the same in all 26 digits that the program prints. I tested this for 12 layers and degree 4, and for 16 layers with the top degree 14, slope 1 and the nominal edge scale $e^{-38}$ used in run A.
- *The scaling.* The diagonal entries of $H$ are the energies of the trial functions. A small patch has a large energy, and in run A the largest entry is $1.4\cdot10^{20}$ times the smallest. Double precision has 16 digits. The division by the diagonal removes this range: the condition number of the scaled matrix is 2 680 in run A. For 12 layers and degree 4, where I made the full matrix, the eigenvalues of the scaled matrix are between $0.018$ and $11.5$, far above the rounding errors.
- *The test.* The gain of a step has the sign of the energy $d^{\mathsf T}Hd$. All 674 gains of run B are positive, and all 699 gains of a second run with the parameters of run A. For 12 layers and degree 4, I also calculated the bound of each of the 191 steps of the first round directly from its charge, with the product in double-double. Each bound is above the bound before it. The rise of the first step agrees with its gain to 16 digits. The last rises, near $10^{-26}$, agree with their gains to about 3 digits: they are differences of two bounds that are equal in 25 digits.

**More digits than double precision.** The steps run in double precision. Three more facts give $\kappa$ beyond its 16 digits.

- *The last bound does not depend on the steps.* The program calculates $6\,(2\,m^{\mathsf T}C - C^{\mathsf T}HC)$ for the last charge with the product in double-double. This is a lower bound for each symmetric $C$. An error of the steps can decrease it, but cannot put it above $\kappa_M$.
- *The error of $\kappa$ is the square of the error of $C$.* The first round of steps, in double precision, brings the residual to $10^{-13}$, and that gives the discrete capacitance to $5\cdot10^{-25}$ in run A. A second round starts from the residual of the first, computed in double-double, and adds its result. Two products in double-double are all the high precision that the solver needs.
- *The bound of a step is the last bound less the gains of the later steps.* In exact arithmetic it is also $6\,m^{\mathsf T}C_k$, because $C_k^{\mathsf T} r_k = 0$. Floating point does not keep this orthogonality, so the program does not use the short formula. The sum of the gains stays correct, as Strakoš and Tichý showed in [*On error estimation in the conjugate gradient method and why it works in finite precision computations*](https://etna.ricam.oeaw.ac.at/volumes/2001-2010/vol13/abstract.php?pages=56-80) (2002). The gains are small numbers with full relative accuracy, so their sum gives the error of a step also where it is far below the rounding of $\kappa$. The figure uses this.

For 12 layers and degree 4, with the same Gaussian sum, the two solvers agree to 24 digits. For 20 layers and degree 8 they agree in all 18 digits in the dense table. A repeat of run A gave the same final value in all 23 printed digits. It took 421 and 278 steps. Its 24 GB peak is the value in the run table. The order of the parallel sums can change the rounding and the step count.

### E. Programs and estimates for finer meshes

The three programs are plain Julia with threads, without packages:

- [shells.jl](shells.jl) makes the two shell tables. The matrix is assembled over the orbits of the 48 symmetries. The values $Q_n$ are refined to 28 digits with double-double residuals, so that the extrapolation does not amplify rounding errors.
- [patches.jl](patches.jl) makes the patch table. The integrals in one variable cancel strongly and use 1024-bit numbers. The matrix $H$ and its Cholesky factor are in double precision, and the solution is refined with double-double residuals.
- [cg.jl](cg.jl) solves the same system with the conjugate gradient method. It includes `patches.jl` for the mesh and the tables, and it adds the products without the matrix, the steps in double precision and the residual in double-double.

```
julia -t auto shells.jl 512
julia -t auto patches.jl
julia -t auto cg.jl
```

Part III adds [tables3.jl](tables3.jl), a faster table program, and [ozaki.jl](ozaki.jl), the solver for the GPU. They include the programs above and change none of them. `ozaki.jl` needs the package CUDA.jl.

On a 32-thread desktop (Core i9-13900K, 64 GB) the shell tables take about 2 minutes, most of it for $n = 512$, and the six default rows of the patch table take 8 minutes. The last row of the patch table is `julia -t auto patches.jl 32 14 0.75`. It needs 19 minutes and about 30 GB. The line with `cg.jl` is run A, 16 minutes with Julia 1.13. Run B is `julia -t auto cg.jl 26 15 0.75 18`, 15 minutes.

**More digits.** What would more digits cost on this computer? The first row is run A. The other rows are estimates from scaling laws.

- Each degree gains a factor of about 10: the top degree is the number of digits minus 6.
- The share of the last layer is its size to the power $4/3$: each digit needs the mesh depth $T$ larger by $0.86$, and $1.44$ layers for each unit of $T$.
- The edge functions $N$ then grow like the square of the digits, and the unknowns like the 4th power.
- The step of the Gaussian sum decreases like 1/digits and its range grows like the digits, so the Gaussians grow like the square.
- The table time grows like the 9th power of the digits, the time of the steps like the 10th, and table storage like the 6th.

| Digits | Layers, degree | Unknowns | Gaussians | Tables | Steps | Table memory | Total time |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 (run A) | 27, 14 | 36 046 | 1 161 | 6 min | 10 min | 2 GB | 16 min |
| 25 | 32, 19 | 80 000 | 1 300 | 30 min | 30 min | 5 GB | 1 hour |
| 30 | 38, 24 | 160 000 | 1 900 | 2 h | 3 h | 15 GB | 6 hours |
| 40 | 50, 34 | 480 000 | 3 400 | 28 h | 2 days | 130 GB | 4 days |
| 50 | 62, 44 | 1 100 000 | 5 300 | 8 days | 17 days | 480 GB | 4 weeks |

The Cholesky method would need 50 GB, 200 GB, 1.9 TB and 10 TB for the matrix of these four rows.

The rows for 25 and 30 digits are possible with the program as it is: one hour, and one night. From 31 digits on, double-double is not sufficient for the last residual. The rows for 40 and 50 digits do not fit into 64 GB. They would need the tables in double precision only, half of each symmetric table, and the high precision tables made again for the last residual: about 13 GB and 48 GB. The products of `cg.jl` reach about a quarter of the speed of this processor, so the time of the steps can decrease 3 to 4 times. The time of the tables cannot decrease so easily. Forty digits are a project of days, and fifty digits are not practical with this method on one desktop. And each of these values needs a second run with a different mesh before its digits can be trusted.

### Sources

Parts I–III use the Rayleigh–Ritz method. Restrict a variational problem to a finite family of trial charges and solve for their coefficients.

- Gauss treated the minimum energy of a fixed charge in 1840. Pólya and Szegő call this charge formulation of Thomson’s principle the *principle of Gauss* and use it to estimate capacitance. [Gauss, §§30–32](https://textgridrep.org/browse/4bj80.0) and [Pólya and Szegő, *Isoperimetric Inequalities in Mathematical Physics*, §§2.8–2.9](https://books.google.com/books?id=HWc8gFW2XXgC&pg=PA55)
- A finite family with the matrix of energies is Maxwell's method of subareas, in electrical engineering the method of moments (Harrington, 1968), and with the energy as the scalar product the Galerkin boundary element method. The formula $\mathbf 1^{\mathsf T} G^{-1} \mathbf 1$ with its error identity is in Betcke, Haberl and Praetorius, [*Adaptive boundary element methods for the computation of the electrostatic capacity on complex polyhedra*](https://arxiv.org/abs/1901.08393) (2019).
- The energy of two overlapping shells is, up to a factor, the trace of the Rotne–Prager–Yamakawa tensor of hydrodynamics (Zuk, Wajnryb, Mizerski and Szymczak, 2014). There the same sum over the inverse matrix gives the hydrodynamic radius of a chain of beads.
- $G = LL^{\mathsf T}$ and $\sum z_j^2$ are Cholesky, Gram–Schmidt and Parseval.
- Patches graded in a fixed ratio toward the edges, with polynomials on them, are the *hp* boundary element method, which is known to converge exponentially for such densities. The references below give the history of the method.
- The conjugate gradient method is from Hestenes and Stiefel (1952). A solver that uses only products with the matrix is the usual way to solve a large boundary element system. That its steps give lower bounds of $m^{\mathsf T}H^{-1}m$, and how to get upper bounds, is in Golub and Meurant (1997, 2010).
- The Ozaki scheme is from Ozaki, Ogita, Oishi and Rump, [*Error-free transformations of matrix multiplication by using fast routines of matrix multiplication and its applications*](https://doi.org/10.1007/s11075-011-9478-1) (2012). Scheme II, with remainders and the Chinese remainder theorem, is from Ozaki, Uchino and Imamura, [*Ozaki Scheme II: A GEMM-oriented emulation of floating-point matrix multiplication using an integer modular technique*](https://arxiv.org/abs/2504.08009) (2025). Its form with INT8 products on GPUs is in Uchino, Ozaki and Imamura, [*High-Performance and Power-Efficient Emulation of Matrix Multiplication using INT8 Matrix Engines*](https://arxiv.org/abs/2508.03984) (2025). To replace the residual of the steps by the true residual is from van der Vorst and Ye, [*Residual replacement strategies for Krylov subspace iterative methods for the convergence of true residuals*](https://doi.org/10.1137/S1064827599353865) (2000).
- The sum of Gaussians for $1/r$ is a standard tool as well: sinc quadrature (Stenger), and Beylkin and Monzón, *Approximation by exponential sums revisited* (2010).
- The extrapolation of the outer-shell values uses the method of Richardson and Gaunt. Sidi gives the recursion for successively removing specified powers. [Richardson (1911)](https://archive.org/details/philtrans04693161), [Richardson and Gaunt (1927)](https://doi.org/10.1098/rsta.1927.0008) and [Sidi, *Practical Extrapolation Methods*, §1.3, p. 28](https://doi.org/10.1017/CBO9780511546815.003)

The Galerkin method with finite elements on a surface goes back to Nédélec and Planchard, [*Une méthode variationnelle d'éléments finis pour la résolution numérique d'un problème extérieur dans* $\mathbf R^3$](https://www.numdam.org/item/M2AN_1973__7_3_105_0/) (1973), and to Hsiao and Wendland, *A finite element method for some integral equations of the first kind* (1977). Uniform patches on the cube are older: Reitan and Higgins, *Calculation of the electrical capacitance of a cube* (1951), divided each face into 36 squares and found $0.6555$. The $hp$ idea is from Gui and Babuška, *The h, p and h-p versions of the finite element method in 1 dimension* (1986). Its exponential convergence for boundary elements was proved by Babuška, Guo and Stephan (1990) for polygons, and by Heuer, Maischak and Stephan, *Exponential convergence of the hp-version for the boundary element method on open surfaces* (1999), for surfaces in space. A modern textbook is Sauter and Schwab, [*Boundary Element Methods*](https://doi.org/10.1007/978-3-540-68093-2) (2011).

The nested order of the shell family gives explicit algebraic terms. The graded patches give a different use of the same energy principle. I found no earlier instance of this shell ordering in the literature I checked.
