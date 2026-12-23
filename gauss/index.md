---
title: Drawing with Gauss sums
date: 2026-12-23
author: Hrvoje Abraham, GPT-6.3 Astra
---

For years I had a little Christmas tradition. I sent friends and colleagues a card with a Christmas tree and, beside it, the few lines of code that drew it.

The joke was that I could give away the entire program and still leave a puzzle. You could read it from beginning to end and wonder where the tree was hiding. I left the explanation off the card. The conversations that followed were half the fun.

<figure aria-label="The original Christmas greeting, with Python turtle code beside its green tree and red ornaments.">
<a href="christmas_tree_turtle_plot_2023.webp"><img src="christmas_tree_turtle_plot_2023.webp" alt="Python code dated 18 December 2022 and the Christmas tree it draws in 122 300 steps." width="461" height="261"></a>
<figcaption>One of the cards. The Python program is dated 18 December 2022.</figcaption>
</figure>

Here is the explanation I left out. The program never tells the turtle where to put a branch or how to draw an ornament. It tells it to turn right and move one unit. With each step the turn grows by $0.105956622^\circ$. How much of the tree is in those nine decimal places?

<style>
.walk { width: min(100%, 26rem); gap: .65rem; }
.walk svg { display: block; width: 100%; max-height: 60vh; }
.walk div { display: flex; width: 100%; align-items: center; gap: .6em; color: var(--muted); font-size: .8rem; }
.walk button { font: inherit; color: var(--accent); background: transparent; border: 1px solid var(--rule); border-radius: .3em; padding: .3em; width: 4.5em; cursor: pointer; }
.walk button:hover { border-color: var(--accent); }
.walk input { accent-color: var(--accent); flex: 1; min-width: 0; cursor: pointer; }
.walk output { font-variant-numeric: tabular-nums; white-space: nowrap; }
@media print { .walk div { display: none; } }
.construction { width: min(100%, 40rem); }
.construction svg { width: min(45%, 11rem); }
.chord { width: min(100%, 32rem); }
.chord svg { width: 100%; }
@media (max-width: 430px) { main > .math { font-size: min(1em, 4.1vw); } }
@media (max-width: 380px) { main > pre { font-size: min(.84em, 3.85vw); } }
.links { width: min(100%, 34rem); }
.links svg { width: 46%; }
@media (prefers-color-scheme: light) {
  .walk svg, .links svg { --on: rgb(0, 130, 0); --accent: rgb(250, 0, 0); }
}
</style>

## What the loop draws

The turtle starts at the origin, heading $5^\circ$ above the positive real axis. Here is the part of the program that determines its path.

~~~python
t.setheading(5)
angle = 1
for _ in range(122300):
    angle += 0.105956622
    t.right(angle)
    t.forward(1)
~~~

The **heading** tells the turtle which way to move. The **turn** in `angle` tells it how far to rotate clockwise before it moves. The first turn is $1.105956622^\circ$. The second is $1.211913244^\circ$. The first turn contains one increment, the second contains two, and the $n$th contains $n$. The total rotation therefore contains $n(n+1)/2$ increments.

Let $h$ be the initial heading, $a$ the initial turn and $d$ the increment. In radians, the heading after $n$ turns is

$$
\theta_n=h-na-\frac{d}{2}n(n+1).
$$

A unit step in this direction is the complex number $e^{i\theta_n}$. The position after $N$ steps is

$$
z_N=\sum_{n=1}^{N}e^{i\theta_n}.
$$

The program draws the partial sums of a quadratic exponential sum. The order of the terms matters because we see every intermediate position.

<figure class="walk">
<svg id="tree" role="img" aria-label="A Christmas tree drawn in one path with red coils at the tips of the branches." fill="none" stroke-linecap="round" stroke-linejoin="round"></svg>
<div><button type="button" aria-label="Play or pause the tree">Replay</button><input type="range" min="0" aria-label="Step in the tree"><output></output></div>
<figcaption>The Christmas tree after 122&nbsp;300 unit steps. The initial heading is 5°, the initial turn is 1° and the increment is 0.105956622°. Green strokes join the red coils.</figcaption>
</figure>

Press **Replay** and watch the first two red dots form at the base. Near a half turn each step almost undoes the preceding step. The pen crosses the same small region many times. Near a full turn consecutive steps almost agree. The pen moves quickly from one coil to the next.

The program chooses the colour **before** it increments the turn. At step $n$ it uses $\alpha=a+(n-1)d$. The variable `c` in the program is the denominator of the green weight

$$
w(\alpha)=\frac{1}{1+10^{14}\sin^{16}\alpha}.
$$

The red and green channels are $250(1-w)$ and $130w$. Blue is zero. Green dominates the mixture near both full and half turns. Near a full turn the pen leaves a long green stroke. Near a half turn the green steps cover so little ground that later red steps cover most of them. A pen five units wide makes each coil look like a solid ornament. In dark mode I use lighter shades of red and green.

## One stroke as a Gauss sum

First isolate one passage from a half turn to the next half turn. Choose an odd positive integer $m$ and let $M=m^2$. Set $h=0$, $a=\pi-\pi/M$ and $d=2\pi/M$. The contribution $+\pi n/M$ from the initial turn cancels $-\pi n/M$ from the increment. The displacement over $M$ steps is the quadratic Gauss sum

$$
\sum_{n=1}^{m^2}\exp\!\left[-i\pi\left(n+\frac{n^2}{m^2}\right)\right]=m.
$$

<figure class="walk">
<svg id="stroke" role="img" aria-label="A path that unwinds from a coil at the left, crosses the middle and winds into a second coil at the right." fill="none" stroke-linecap="round" stroke-linejoin="round"></svg>
<div><button type="button" aria-label="Play or pause the stroke">Replay</button><input type="range" min="0" aria-label="Step in the stroke"><output></output></div>
<figcaption>One quadratic Gauss sum with m = 11. The pen travels 121 units and ends 11 units to the right. The green bend connects the two red coils.</figcaption>
</figure>

For $m=11$ the turn is exactly $2\pi$ at step 61. The pen travels 121 units, but its final displacement is only 11. Why exactly 11, and why due east?

Write $K(n)=e^{-i\pi(n+n^2/M)}$. To evaluate the sum, put $n=u+mv$ with $1\le u\le m$ and $0\le v<m$. Expansion of the square gives

$$
K(u+mv)=K(u)e^{-2\pi iuv/m}(-1)^{v(m+v)}.
$$

Since $m$ is odd, $v(m+v)$ is even. For each $u$ the sum over $v$ is a geometric series. It vanishes unless $u=m$. The $m$ surviving terms all equal $K(m)=1$. This proves the identity, including its phase.

For $m=3$, steps 1, 4 and 7 form a closed triangle. So do steps 2, 5 and 8. Steps 3, 6 and 9 point east. Grouping the steps by residue shows why the sum points east. Only the original order gives the two coils.

<figure class="chord">
<svg viewBox="0 0 480 125" role="img" aria-label="For m equal to three, two groups of three arrows close into triangles. The third group advances three units east.">
<defs>
<marker id="tip" markerWidth="7" markerHeight="7" refX="6" refY="3" orient="auto"><path d="M0 0L6 3L0 6Z" fill="context-stroke"/></marker>
</defs>
<g fill="none" stroke="var(--ink)" stroke-width="1.7" marker-end="url(#tip)">
<path d="M98,83L30.342,58.375"/>
<path d="M30.342,58.375L85.497,12.094"/>
<path d="M85.497,12.094L98,83"/>
<path d="M143,12L155.503,82.906"/>
<path d="M155.503,82.906L210.658,36.625"/>
<path d="M210.658,36.625L143,12"/>
<path d="M249,48L321,48" stroke="var(--accent)"/>
<path d="M321,48L393,48" stroke="var(--accent)"/>
<path d="M393,48L465,48" stroke="var(--accent)"/>
</g>
<g text-anchor="middle" fill="var(--ink)" font-size="17">
<text x="70" y="113">1, 4, 7</text><text x="172" y="113">2, 5, 8</text><text x="357" y="113">3, 6, 9</text>
</g>
</svg>
<figcaption>The nine steps for m = 3, grouped by index modulo three. Each arrow has unit length. Each triangle closes. Only the red arrows contribute to the sum.</figcaption>
</figure>

## From one stroke to the whole tree

In the greeting a full cycle of the turn takes $T=2\pi/d\approx3\,397.61681$ steps. This is not an integer square. To find the displacement along a branch I keep the actual $T$ and use the quadratic phase near a full turn.

The turn passes $2\pi k$ near step $(2\pi k-a)/d$. To study that passage, add $2\pi kn$ to the heading. For integer $n$ this changes no step. The new phase is stationary at $s_k=(2\pi k-a)/d-1/2$. Completing the square gives

$$
\theta_n+2\pi kn=h+\frac{\pi s_k^2}{T}-\frac{\pi(n-s_k)^2}{T}.
$$

The last term changes by $\pi$ over $\sqrt T$ steps from the centre. This is the scale on which successive steps add coherently. Set $x=(n-s_k)/\sqrt T$. The spacing in $x$ is $1/\sqrt T$. Replacing the sum through the passage by an integral gives the estimate

$$
L_k=\sqrt T\,e^{i(h+\pi s_k^2/T)}\int_{\mathbb R}e^{-i\pi x^2}\,dx.
$$

Stopping this integral at a variable upper limit traces a rotated and scaled [Cornu spiral](https://dlmf.nist.gov/7.20#ii). The full integral is $e^{-i\pi/4}$. The predicted displacement $L_k=\sqrt T\,e^{i\beta_k}$ thus has length $\sqrt T$ and direction

$$
\beta_k=h+\pi s_k^2/T-\pi/4.
$$

This approximation replaces thousands of unit steps by one straight segment. I checked it against the original walk. Near a half turn the pen moves back and forth across a coil. For each $j=0,1,\ldots$ I selected the step whose turn is nearest to $(2j+1)\pi$. Its index is

$$
c_j=\operatorname{round}\!\left(\frac{(2j+1)\pi-a}{d}\right).
$$

I used the midpoint $C_j=(z_{c_j-1}+z_{c_j})/2$ of that step as the coil centre. The first two indices are 1 689 and 5 087. The run contains 36 centres and 35 complete segments. The predicted length is $\sqrt T\approx58.28908$. I measured lengths from 58.28918 to 58.28951. The largest vector error $|C_k-C_{k-1}-L_k|$ was below $0.00056$ of a turtle step.

<figure class="links">
<svg viewBox="-125 -370 360 495" role="img" aria-label="The 35 segments of the Christmas tree. Centres 1, 14 and 27 mark the base, the top and the lower right tip.">
<defs><marker id="coil" markerWidth="4" markerHeight="4" refX="2" refY="2"><circle cx="2" cy="2" r="1.75" fill="var(--accent)"/></marker></defs>
<polyline id="centres" fill="none" stroke="var(--on)" stroke-width="3.3" marker-start="url(#coil)" marker-mid="url(#coil)" marker-end="url(#coil)"/>
<g fill="var(--ink)" font-size="24" text-anchor="middle">
<text x="22" y="106">1</text><text x="32" y="-348">14</text><text x="214" y="28">27</text>
</g>
</svg>
<svg viewBox="-175 -370 360 495" role="img" aria-label="With the increment increased by one hundred-millionth of a degree, the late branches move to the left.">
<polyline id="shifted" fill="none" stroke="var(--on)" stroke-width="3.3" marker-start="url(#coil)" marker-mid="url(#coil)" marker-end="url(#coil)"/>
</svg>
<figcaption>Green segments join the measured coil centres in time order. Red dots mark the centres. Both runs use 122&nbsp;300 steps, h = 5° and a = 1°. The increment is 0.105956622° on the left and 0.105956632° on the right. Both plots use the same scale.</figcaption>
</figure>

## What the last digits control

At the scale of the branches we have a second turtle. Its step length is about 58 units and its turn also changes by a constant. Since $s_{k+1}=s_k+T$, the predicted heading $\beta_k$ is quadratic in $k$. Measure the turn at centre $k$ counterclockwise, so $R_k=\beta_{k+1}-\beta_k$. Its change is

$$
R_{k+1}-R_k=2\pi T\pmod{2\pi}.
$$

Only the fractional part of $T$ matters here. For the greeting this change is $-137.948529^\circ$, close to $-5/13$ of a revolution. After 13 segments the turn differs from its initial value by only $6.669^\circ$ modulo a full revolution.

The program never chooses the 36 centres individually. In the approximation, the first segment and the first turn determine all the others once $T$ is fixed. In fact,

$$
\frac{R_k}{2\pi}=s_k+\frac T2\pmod 1.
$$

This follows by subtracting the two squares in $\beta_{k+1}-\beta_k$. The initial turn $a$ fixes where the sequence starts, $h$ rotates the drawing, and the step count cuts it off. With these three choices fixed, varying just $d$ changes the entire outline.

Look at the three numbered centres. The predicted turns there are $175.46^\circ$, $182.13^\circ$ and $188.80^\circ$. Each almost reverses the path. The first reversal makes the base, the second makes the top and the third makes the tip of the lower right branch.

We can also work backwards. Let $B$ be the desired change in turn, in revolutions, between successive segments. Choose $T=H+B$ for an integer $H$. Then the increment in degrees is $360/T$. With $H=3\,398$ and $B=-137.948529/360$ this gives $0.105956622^\circ$ to nine decimal places. This recovers the number in the code. It explains what the number controls, but the code alone cannot tell us how it was found.

Why keep all those digits? A change $\delta d$ in the increment changes the heading of step $n$ by

$$
\delta\theta_n=-\tfrac12 n(n+1)\,\delta d.
$$

At step 122 300 the multiplier is $7\,478\,706\,150$. Increasing $d$ by $10^{-8}$ degrees rotates the final step clockwise by $74.79^\circ$. I measured a shift of 161.05 units in the endpoint. Even rounding the original increment to eight decimal places moved the endpoint by 40.81 units. The first few coils hardly move because the error grows quadratically with the step number.

## A star that closes

For a star I want the turtle to draw one sector, then repeat it four times. After each sector the heading must rotate clockwise by $72^\circ$ and the turn must return to its initial value modulo $360^\circ$.

Let a sector contain $P$ steps. The difference between headings one sector apart is

$$
\theta_{n+P}-\theta_n=-Pa-Pdn-Pd\frac{P+1}{2}.
$$

Choose $P=6\,001$ and $d=720^\circ/P$. The turn gains two full revolutions per sector. The last two terms in the equation are whole revolutions. Taking $a=72^\circ$ leaves $-72^\circ$ because $P\equiv1\pmod5$. The initial heading $h$ rotates the whole drawing.

<figure class="walk">
<svg id="star" role="img" aria-label="Five identical sections of a star, each rotated clockwise by 72 degrees." fill="none" stroke-linecap="round" stroke-linejoin="round"></svg>
<div><button type="button" aria-label="Play or pause the star">Replay</button><input type="range" min="0" aria-label="Step in the star"><output></output></div>
<figcaption>The star after 30&nbsp;005 unit steps. The initial heading is 68°, the initial turn is 72° and the increment is 720°/6&nbsp;001. Green bends join the red coils at the tips and inner corners.</figcaption>
</figure>

Stop the slider at step 6 001. The displacement so far is one side of a regular pentagon. The five rotated displacements add to zero by the same geometric series that closed the triangles in the Gauss sum.

## A heart without a list of points

Can I draw a heart as I drew the tree? Start at the notch and follow the right side down to the tip. The pen must turn quite sharply over the lobe, then less and less as it approaches the tip. That sounds like a job for the second turtle.

Give it ten equal segments. To get from the notch around the lobe and down to the tip, I want a little more than half a revolution of clockwise turning. Take nine turns in the ratio $9:8:\ldots:1$. Their sum is 45 times the smallest turn. With $B=1/80$ of a revolution as the smallest turn, the pen turns through $202.5^\circ$ in all.

The first turn is $40.5^\circ$ clockwise, the next is $36^\circ$, and so on down to $4.5^\circ$. In the sign convention of the tree,

$$
R_k=2\pi(k-10)B,\qquad 1\le k<10.
$$

What happens at the tip? If I keep adding $4.5^\circ$ to the signed turn, it passes through zero. The path bends the other way. To complete the heart I need the same turns in reverse order. I can get them all at once by reflecting the first half in the line from the notch to the tip and tracing the reflection backwards.

<figure class="walk">
<svg id="mirror" role="img" aria-label="The turtle draws the right half of a heart from the notch to the tip, then returns along its reflection." fill="none" stroke-linecap="round" stroke-linejoin="round"></svg>
<div><button type="button" aria-label="Play or pause the reflected heart">Replay</button><input type="range" min="0" aria-label="Step in the reflected heart"><output></output></div>
<figcaption>A heart drawn without target points. For B = 1/80 and H = 1&nbsp;521 the first 15&nbsp;210 steps draw the right half. The next 15&nbsp;210 trace its reflection. Green bends connect the red coils.</figcaption>
</figure>

Here is how to translate the nine turns into the original loop. Take $T=H+B$ with integer $H$. Since $kH$ is an integer, $kT-10B$ and $(k-10)B$ differ by whole revolutions. Thus we can set $s_k+T/2=kT-10B$. Substitution in the formula for $s_k$ gives the increment and the initial turn,

$$
d=\frac{2\pi}{T},\qquad a=\pi-(\tfrac12-10B)d.
$$

I used $H=1\,521$ so that $\sqrt T\approx39$. Each side takes $10H=15\,210$ unit steps. I started with $h=0$ and rotated the drawing to put the tip directly below the notch. The rotation has no effect on the shape.

Here is the complete Python program. I first sum the steps of the right half to find the direction from the notch to the tip. Subtracting that direction from $-\pi/2$ gives the rotation $h$.

On the way back I read the step numbers in reverse order and negate each heading. Why negate it? Reflection in the vertical axis takes $\theta$ to $\pi-\theta$. Walking backwards adds another $\pi$, leaving $-\theta$ modulo a full turn.

~~~python
import turtle as t
from cmath import phase, rect
from math import pi, sin

B, H = 1/80, 1521
N = 10*H
d = 2*pi / (H + B)
a = pi - (0.5 - 10*B)*d

def heading(n):
    return -n*a - d*n*(n+1)/2

steps = range(1, N+1)
tip = 0j
for n in steps:
    tip += rect(1, heading(n))
h = -pi/2 - phase(tip)

t.setup(600, 600)
t.tracer(0)
t.hideturtle()
t.radians()
t.penup()
t.goto(0, 140)
t.pendown()
t.pensize(8)

def draw(n, sign):
    angle = a + (n-1)*d
    c = 1 + 1e14*sin(angle)**16
    r = 250*(1 - 1/c)/255
    t.pencolor(r, 130/c/255, 0)
    theta = h + heading(n)
    t.setheading(sign * theta)
    t.forward(2)

for n in steps:
    draw(n, 1)
for n in reversed(steps):
    draw(n, -1)

t.update()
t.done()
~~~

The program draws each unit step as two pixels. It stores no outline and no list of positions.

<figure class="construction">
<svg viewBox="-160 -60 320 540" role="img" aria-label="Continuing the original loop through the tip produces an open S-shaped path.">
<polyline id="continued" fill="none" stroke="var(--ink)" stroke-width="2.4" stroke-linejoin="round"/>
<text y="470" text-anchor="middle" fill="var(--ink)" font-size="23">Continue the loop</text>
</svg>
<svg viewBox="-3.6 -3.4 7.2 12.15" role="img" aria-label="Reflecting the ten predicted straight segments gives a closed heart with twenty equal sides.">
<polyline id="polygon" fill="none" stroke="var(--ink)" stroke-width=".06" stroke-linejoin="round"/>
<text y="8.525" text-anchor="middle" fill="var(--ink)" font-size=".52">Reflect at the tip</text>
</svg>
<figcaption>Left, the unchanged loop ends 372.88 units from the start after 30&nbsp;420 steps. Right, reflection gives a closed heart with 20 equal segments. Both use B = 1/80. I scaled the two views separately.</figcaption>
</figure>

Could another constant increment give the same mirror symmetry? In an exactly reflected return path the signed turns occur in reverse order. Reflection reverses their signs, and tracing the path backwards reverses them again. If the turns increase by $d$ on the outward path, they must decrease by $d$ on the return. One unchanged increment would require

$$
d\equiv-d\pmod{2\pi}.
$$

That leaves only zero or a half turn modulo a revolution. Neither gives the sequence of turns in this heart. This rules out an exact step-by-step reflection with the tree’s small constant increment. It does not rule out a drawing that merely resembles a heart.

## Any outline will do

Now suppose someone hands me a drawing. I can forget how it was made. I mark points along the line at equal intervals and join them in order. This polyline is the entire input. The points can come from a pencil sketch just as easily as from a formula.

Let $D_j=P_{j+1}-P_j$ be one of its segments. The simplest way to draw it is to multiply each step of the Gauss sum by $D_j/m$. After $r$ steps the pen is at

$$
P_j+\frac{D_j}{m}\sum_{n=1}^{r}e^{-i\pi(n+n^2/m^2)}.
$$

At $r=m^2$ the sum is $m$, so the pen lands exactly on $P_{j+1}$. If the segments have equal length, every step in the entire drawing has the same length.

Equal distances along a curve can give slightly different straight chords. The formula still works. Only the step length changes. How close is the drawing between vertices? Fix $m$ and divide the curve into pieces of diameter at most $\delta$. Each stroke starts at the first point of its piece and has total length $m|D_j|\le m\delta$. The distance between any point of the stroke and any point of the piece is therefore at most $(m+1)\delta$. On a closed parameter interval every continuous curve is uniformly continuous, so we can make $\delta$ as small as we like.

## Keeping the turn smooth

There is one difference from the Christmas card. At each vertex the simple construction resets the heading. Can we visit the same points with a fixed step length and one smooth law for the turn?

<figure class="walk">
<svg id="heart" role="img" aria-label="One continuous steered walk visits the twenty vertices of the heart without reflecting the path." fill="none" stroke-linecap="round" stroke-linejoin="round"></svg>
<div><button type="button" aria-label="Play or pause the steered heart">Replay</button><input type="range" min="0" aria-label="Step in the steered heart"><output></output></div>
<figcaption>The same 20 vertices, now with two strokes per segment and m = 39. One smooth phase directs all 60&nbsp;840 steps. Each green bend joins two red coils.</figcaption>
</figure>

I used the 20 unit segments of the heart as a test. The program now receives only the vertices. It has no instruction to reflect the path at the tip.

The trick is to use two strokes per segment. Each stroke has displacement length $b$ before steering and step length $b/m$. If $D_j=c_j e^{i\beta_j}$, choose the directions $\beta_j-\alpha_j$ and $\beta_j+\alpha_j$ so that

$$
2b\cos\alpha_j=c_j.
$$

The two sideways displacements cancel. This works for any $0<c_j<2b$. I used $b=0.54$. At $b=0.5$ the two strokes would lie on one line and a small rotation of either would move the endpoint only sideways to first order.

<figure class="chord">
<svg viewBox="-.15 -.205 1.3 .61" role="img" aria-label="The first chord rotated to the horizontal. Two dashed sides approximate the two curled strokes of the corrected path." fill="none">
<path d="M0 0H1" stroke="var(--muted)" stroke-width=".003"/>
<polyline id="triangle" stroke="var(--ink)" stroke-width=".004" stroke-dasharray=".017 .012"/>
<polyline id="detail" stroke="var(--accent)" stroke-width=".0028" stroke-linejoin="round"/>
<g fill="var(--ink)" font-size=".052" text-anchor="middle">
<text x="0" y="-.15">P₀</text><text x="1" y="-.15">P₁</text>
<text x=".5" y="-.022">c₀</text><text x=".38" y=".137">b</text><text x=".62" y=".137">b</text>
</g>
</svg>
<figcaption>The first chord, rotated and scaled to unit length. The grey line joins the two targets. The dashed sides give the initial displacements. The red line shows all 3&nbsp;042 steps after correction with m = 39.</figcaption>
</figure>

## From forty angles to one phase

Each green bend forms near the middle of a period. That is where I specify its direction. Call the 40 angles $\lambda_0,\ldots,\lambda_{39}$ in drawing order. Measure time $u$ in periods and put $L=40$. With the scaled Fejér kernel

$$
H(x)=\left(\frac{\sin\pi x}{L\sin(\pi x/L)}\right)^2
$$

I interpolate the angles by

$$
\phi(u)=\sum_{k=0}^{L-1}\lambda_k H(u-k-\tfrac12).
$$

At $u=k+1/2$ only the $k$th weight survives and its value is one. Between these midpoints the direction changes smoothly. The position is

$$
z_N=P_0+\frac{b}{m}\sum_{n=1}^N K(n)e^{i\phi(n/M)}.
$$

## Why the midpoint controls a stroke

Smoothing the phase moves the vertices. How far? To answer this, consider one period with a slowly varying weight. For a fixed $g\in C^2[0,1]$ the following estimate holds as odd $m$ tends to infinity.

$$
\frac1m\sum_{r=1}^{M}K(r)g(r/M)=g(\tfrac12)+O_g(m^{-1}).
$$

Thus the leading displacement depends only on the weight at the midpoint. The proof uses the cancellation between adjacent steps. Replace $r/M$ by $s_r=(r-1/2)/M$. The cost in the normalized sum is at most $\lVert g'\rVert_\infty/(2m)$. Subtract the constant $g(1/2)$ and define

$$
Q(s)=\frac{g(s)-g(1/2)}{1-e^{2\pi i(s-1/2)}}.
$$

The zero at $s=1/2$ is removable and $Q$ is $C^1$. The denominator at $s_r$ is exactly $1-K(r-1)/K(r)$. Thus the remaining unnormalized sum is

$$
\sum_{r=1}^{M}Q(s_r)\big[K(r)-K(r-1)\big].
$$

Summation by parts bounds its modulus by $2\lVert Q\rVert_\infty+\int_0^1|Q'(s)|\,ds$, independently of $m$. Division by $m$ proves the estimate.

Apply it in period $k$ to $g(s)=e^{i\phi(k+s)}$. The displacement is $b e^{i\lambda_k}+O(b/m)$. The same proof applies to each angle derivative of $g$. This matters because a change in one angle affects every step.

## Correcting the finite sum

I now use the actual endpoint errors to correct the 40 angles. Let $F_j(\lambda)=(z_{(2j+2)M}-z_{2jM})/b$. This is the displacement over two periods in units of $b$. Put the real and imaginary parts of all 20 displacements in a vector $F$. Do the same for the target chords $D_j/b$ to obtain $y$. To leading order each pair of angles controls only one chord. Its Jacobian at the initial angles $u=\lambda_{2j}$ and $v=\lambda_{2j+1}$ is

$$
A_j=\begin{pmatrix}-\sin u&-\sin v\\\cos u&\cos v\end{pmatrix}.
$$

The determinant $\sin 2\alpha_j$ vanishes for collinear displacements. I assemble the blocks $A_j$ into a block diagonal matrix $A$ and keep it fixed throughout the iteration,

$$
\lambda^{(r+1)}=\lambda^{(r)}-A^{-1}\big[F(\lambda^{(r)})-y\big].
$$

The midpoint estimate gives an initial residual of order $1/m$ and a Jacobian $A+O(1/m)$ at the initial angles. The derivative estimate is uniform in a fixed neighbourhood because the kernel and $L$ are fixed. On a sufficiently small ball the iteration therefore has derivative norm below $1/2$ for all sufficiently large odd $m$. The initial correction is then smaller than half the radius. The map takes the ball into itself and contracts. This proves that an exact fit exists for sufficiently large odd $m$. It gives no numerical threshold for $m$, so I checked the actual errors separately.

For $m=39$ the initial maximum chord error was $0.02225\,b$. After eight corrections I measured the distance from $z_{2jM}$ to $P_j$ at every vertex. The largest error was below $2.6\cdot10^{-12}$ in units of one segment.

How much steering does this require? Write $\phi_n=\phi(n/M)$ and let $d_n$ be the change in the unwrapped right turn from step $n$ to step $n+1$. Then

$$
d_n=\frac{2\pi}{M}-(\phi_{n+1}-2\phi_n+\phi_{n-1}).
$$

The second difference is bounded by $\lVert\phi''\rVert_\infty/M^2$. The relative change from the constant increment is therefore $O(m^{-2})$. For this heart I measured a maximum relative change of $0.222\%$.

## From a Gauss sum to the Hubbard–Stratonovich integral

Take an odd positive integer $m$ and centre the samples at $x_n=(n-m^2/2)/m$. For a source $J=q/m$ with integer $q$, the quadratic Gauss sum takes the form

$$
e^{i\pi J^2}=e^{i\pi/4}\frac1m\sum_{n=1}^{m^2}e^{-i\pi x_n^2+2\pi iJx_n}.
$$

Now write the oscillatory Hubbard–Stratonovich integral in the same units.

$$
e^{i\pi J^2}=e^{i\pi/4}\int_{\mathbb R}e^{-i\pi x^2+2\pi iJx}\,dx.
$$

Look at how little has changed. The spacing $1/m$ has become $dx$, and the sum over one period has become an integral over the real line. Even the phase $e^{i\pi/4}$ is the same. For every allowed source the two expressions agree exactly, before we take any limit in $m$.

The reason is easiest to see by completing the square.

$$
-x^2+2Jx=-(x-J)^2+J^2.
$$

In the sum, $x_n-J=x_{n-q}$. The shift permutes a full period of the quadratic weight. At zero source, $m^2\equiv1\pmod8$ gives

$$
e^{i\pi/4}e^{-i\pi x_n^2}=e^{-i\pi(n+n^2/m^2)}.
$$

This is exactly one step of the drawing. Its sum over a period is $m$. One can see this directly by grouping indices modulo $m$. Each nonzero residue gives a geometric series with sum zero, and each multiple of $m$ contributes one.

In the integral the shift is allowed for every real $J$. Define the integral by inserting $e^{-\pi\epsilon x^2}$ and taking $\epsilon\downarrow0$ after integration. The zero-source integral tends to $e^{-i\pi/4}$. This is the same phase that determines the direction of a branch.

The Euclidean form follows by rotating the integration contour through $-\pi/4$. For $g>0$ set $x=e^{-i\pi/4}\phi/\sqrt{2\pi g}$ and continue the source to $J=e^{-i\pi/4}\sqrt{g/(2\pi)}\,\mathcal O$. The Jacobian cancels the phase $e^{i\pi/4}$. This gives the single-channel **Hubbard–Stratonovich transformation**,

$$
e^{g\mathcal O^2/2}=\frac1{\sqrt{2\pi g}}\int_{\mathbb R}d\phi\,e^{-\phi^2/(2g)+\phi\mathcal O}.
$$

For a fermion bilinear $\mathcal O=\bar\psi\Gamma\psi$, the interaction on the left is quartic in the fields. At fixed auxiliary field $\phi$ the coupling on the right is bilinear. For Grassmann fields the expansion in $\mathcal O$ terminates, so we can integrate it term by term.

There is a limit to the analogy. Extend the finite sum to real $J$ and call the right side $Z_m(J)$. The samples pair under $x\mapsto-x$ except for $x_{m^2}=m/2$. This one unpaired term gives $Z_m'(0)=i\pi$. The integral is even in $J$, so its derivative vanishes there. The lattice values agree exactly, but the finite sum cannot replace the integral when we differentiate with respect to the source.

## Sources and program

I used *Drawing with Gauss sums. From a quadratic phase to a prescribed plane curve*, sections 1–2, 4–7 and 9–14, Appendix B and listings 1–4. The [original greeting](christmas_tree_turtle_plot_2023.webp) gives the Python loop and its parameters. The [drawing program](draw.js) calculates each step in the browser.

- C. F. Gauss, [*Summatio quarumdam serierum singularium*](https://www.si.edu/object/siris_sil_414192), 1811. For a modern treatment see Jorge Morales, [*Topics in Number Theory*, §9.5](https://doi.org/10.1017/9781009760508.013), Cambridge University Press, 2026.
- D. H. Lehmer, [*Incomplete Gauss sums*](https://gkfweb.math.illinois.edu/oldnew/math595/2015/jli135/Incomplete%20gauss%20sums.pdf), *Mathematika* **23** (1976), 125–135, on the behaviour of partial sums.
- L. Fejér, [*Sur les fonctions bornées et intégrables*](https://lynge.com/en/mathematics/51494-sur-les-fonctions-bornees-et-integrables/), *Comptes rendus de l’Académie des sciences* **131** (1900). See the [Encyclopedia of Mathematics](https://encyclopediaofmath.org/wiki/Fej%C3%A9r_summation_method) for the kernel and its usual normalization.
- R. L. Stratonovich, [*A method for the computation of quantum distribution functions*](https://www.mathnet.ru/eng/dan22296), *Dokl. Akad. Nauk SSSR* **115** (1957), 1097–1100. J. Hubbard, [*Calculation of Partition Functions*](https://doi.org/10.1103/PhysRevLett.3.77), *Physical Review Letters* **3** (1959), 77.
- A. Altland and B. Simons, [*Condensed Matter Field Theory*](https://assets.cambridge.org/97805217/69754/index/9780521769754_index.pdf), second edition, Cambridge University Press, 2010, pp. 197 and 244.

<script src="draw.js"></script>
