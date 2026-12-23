---
title: Artobolevski mechanisms
date: 2026-12-23
author: Hrvoje Abraham, Claude Opus 5.6
---

Ten mechanisms from Artobolevski's handbook now run in the browser. You give the input motion. Contact, friction, springs and gravity do the rest.

[![The page of mechanism 3194: a 3D model with a red cam and a yellow pin wheel, a column of sliders, and a row of dials that show contacts](page.png)](3194.html)

*The page of mechanism 3194, with cam 1 at 60 rpm. The sliders change the speed, two lengths, the clearance and the friction. Each dial shows one contact with its gap magnified. The violet parts differ from the drawing.*

## Artobolevski and his handbook

[Ivan Ivanovich Artobolevski](https://en.wikipedia.org/wiki/Ivan_Artobolevsky) (1905–1977) was a Soviet scientist. His field was the theory of machines and mechanisms. He was a member of the Academy of Sciences of the USSR. In 1969 he helped to found [IFToMM](https://en.wikipedia.org/wiki/International_Federation_for_the_Promotion_of_Mechanism_and_Machine_Science), the international federation of this field, and became its first president [[1]](#references). His books in English spell the name Artobolevsky.

From 1947 to 1952 he published a collection of 4000 mechanisms. He then revised and extended it into *Mechanisms in Modern Engineering Design*, a handbook for engineers, designers and inventors [[2]](#references). The English edition has five volumes in seven books. Its 4745 numbered entries go from a simple joint to electric relays and brakes.

A typical entry is one plate: a number, a title, a line drawing and a short caption. It tells you what moves and why. You must run the machine in your head.

## A demo of Claude Opus 5.6

The pages are a demo of what Claude Opus 5.6 can do. I gave the model scans of the plates and one demand: the mechanics must be simulated, not animated or computed in advance. The model measured the drawings, wrote the solvers, built the 3D parts, tested the results and wrote the text of the pages.

After the first five plates I asked it to turn the method into a skill: a procedure with shared code and tests, which it follows for each new plate. Now I can ask for a page in one line. On the five pages made since then, each number in the findings has a test that runs the solver of the page.

I still had to look. On one page the 3D model vanished at low clearance and zero friction, and I sent it back.

## What a page does

Each page is one HTML file. It contains the solver, the 3D model and the plots. It loads only the three.js library and a font from the network.

- **Full contact.** No joint is given as a rule. A pin lies in its hole with a small gap, meets the wall, and the wall pushes it. Sliders, cams, rollers, pawls and gear teeth work in the same way. Surfaces push with stiffness, damping and friction. They never pull.
- **Dynamics.** Each part has a mass and an inertia. The solver moves the parts in steps of 10 to 25 µs. So a link can swing past a dead point, a pawl can bounce, a wheel can slip and a cam can jam.
- **No script.** Nothing says when a ratchet wheel must step or how fast a gear must turn. The ideal motion appears in the plots, but only as a line for comparison.

In seven mechanisms the parts move in the plane of the drawing. In 1315, 1595 and 3444 each part has all six freedoms of a body in space.

You can turn the model in any direction and switch on arrows for the forces. A time slider takes you back to the moment when two parts met. Presets show the normal run and the failures.

You can also change the machine.

- **Physics.** Every page has sliders for the input speed, the clearance in the joints and the friction. On some pages you can also switch off gravity, remove a spring, let the seals of a cylinder leak, or change the grip of a wheel on paper.
- **Geometry.** In 1212, 1228 and 3194 a slider changes the length of a link. In 3194 a wrong length jams the mechanism. On other pages a button cuts a part, shortens it or takes it away.

## What the drawings leave out

Eight of the ten mechanisms did not do their work when they were simulated as drawn. The other two, 1509 and 3963, needed a small change so that no parts collide.

This is mostly not the fault of the book. A plate is a scheme. It shows the idea and leaves out stops, bearings and depth. A reader fills these gaps without a thought. A simulation cannot. Some captions also have errors: the equations of 1228 and 1315 need corrections.

For each of the eight, the model looked for a small change that makes it work. The violet parts show this change. The drawn state is one of the presets, so you can watch it fail.

## The ten mechanisms

The left half of each picture is the plate. The right half is the simulation. Click a picture to open its page.

### 1212: Artobolevsky link-gear mechanism for converting ellipses into antiversieras

This plate carries his own name. Slider 1 moves to and fro. Point *D* then draws an ellipse, and point *C* draws a curve that is called the antiversiera. As drawn, the guides and links are too short, and the mechanism makes only a part of the curve. With longer parts, *C* stays within 0.8 mm of the full curve. At 60 cycles per minute gravity wins: *D* does not pass the dead point and turns back.

[![Plate 1212 and its simulation: a link on two crossed guides draws an ellipse, and a second point draws the antiversiera](1212.gif)](1212.html)

*One cycle at 200 cycles per minute, 3.3 times slower than real. Clearance 0.05 mm, friction 0.1. [Open mechanism 1212](1212.html)*

### 1228: Link-gear mechanism for tracing cranioids

Link 1 turns the slotted link 2, and point *A* draws a cranioid. As drawn, link 2 hits axis *C* of link 1, so link 1 cannot make a full turn. A stand that holds axis *C* from the front solves this. The mechanism can draw two curves, but the equation in the caption gives only one of them. The second one needs a minus in the last term.

[![Plate 1228 and its simulation: a crank turns a slotted link, and a point on a slider draws a cranioid](1228.gif)](1228.html)

*One turn of link 1 at 20 rpm, 3 times faster than real. Clearance 0.05 mm, friction 0.1. [Open mechanism 1228](1228.html)*

### 1315: Link-gear integrator mechanism for calculating ballistic trajectories of shells

This is an analogue computer. A hand moves stylus *A* along a curve that describes the resistance of the air. Wheel 6 rolls on the paper, and its track solves the equation of motion of the shell. As drawn, the wheel starts to skid before the shell has its least speed, and the calculation fails. A handle for the second hand carries it through. For a shell fired at 55° the machine gives a range of 2333 m. The exact solution of the same equation gives 2367 m.

[![Plate 1315 and its simulation: a carriage with a slotted link and a steered wheel moves over the paper](1315.gif)](1315.html)

*The full calculation, 9.2 times faster than real. It has no cycle, so the loop jumps back to the start. Clearance 0.05 mm, joint friction 0.1, grip of the paper 0.4. [Open mechanism 1315](1315.html)*

### 1509: Offset slider-crank mechanism with a parallelogram

The caption says that two links always remain parallel. But twice in each turn all joints of the parallelogram lie on one line, and there the geometry permits two ways out. At 150 rpm inertia carries the links through. At 60 rpm gravity folds the parallelogram.

[![Plate 1509 and its simulation: a crank drives a slider, and a second link stays parallel to the connecting rod](1509.gif)](1509.html)

*One turn of the crank at 150 rpm, 2.5 times slower than real. Clearance 0.05 mm, friction 0.05. [Open mechanism 1509](1509.html)*

### 1595: Slider-crank double wobble plate mechanism

One shaft drives four pistons through two inclined plates. The plates must wobble but not turn, and nothing in the drawing stops the turn. As drawn, the shaft locks after 1.9 turns at 300 rpm, because the rods lean until they hit the pistons or the cylinders. An added arm on each plate, with a ball in a fixed slot, solves this.

[![Plate 1595 and its simulation: a shaft with two inclined plates moves four pistons](1595.gif)](1595.html)

*One turn of the shaft at 300 rpm, 5 times slower than real. Clearance 0.05 mm, friction 0.05. [Open mechanism 1595](1595.html)*

### 3194: Cam-lever pin-wheel dwell mechanism

One cam moves two followers. One drives a hook that feeds the pin wheel, the other carries a lug that holds the wheel at rest. As drawn, the hook and the lug want the wheel in two different places. The cam jams after 12° clockwise, or after 54° anticlockwise. With rod 3 shorter by 13 mm and link 8 longer by 16 mm, each turn of the cam moves the wheel by two pins.

[![Plate 3194 and its simulation: a grooved cam moves a hook and a lug, and a wheel with ten pins turns in steps](3194.gif)](3194.html)

*One turn of cam 1 at 60 rpm, in real time. Clearance 0.05 mm, friction 0.1. [Open mechanism 3194](3194.html)*

### 3342: Double-cam-ratchet intermittent motion mechanism

Cam 1 rocks a lever, a pawl on the lever moves ratchet wheel 3, and cam 4 on the wheel lifts follower 6. The caption says that the wheel rotates freely, and this is the problem. The spring of the follower presses on cam 4 and turns the wheel. At 60 rpm the wheel ran 7 teeth ahead and then only rocked. With a friction brake it moves by one tooth in each turn.

[![Plate 3342 and its simulation: a cam rocks a lever, and a pawl moves a ratchet wheel by one tooth](3342.gif)](3342.html)

*One turn of cam 1 at 60 rpm, in real time. Clearance 0.05 mm, friction 0.1. [Open mechanism 3342](3342.html)*

### 3355: Cam-ratchet mechanism of a recording system

Follower 3 carries two pawls. When cam 1 swings it, the pawls move a type wheel to the next digit. As drawn, the inner side of the follower meets a tooth, and the mechanism jams in each turn. A cut of 3 mm on that side is sufficient. Then the wheel moves by one tooth in each turn.

[![Plate 3355 and its simulation: a cam swings a follower with two pawls, and a wheel with ten teeth turns a type wheel](3355.gif)](3355.html)

*One turn of cam 1 at 60 rpm, in real time. Clearance 0.05 mm, friction 0.1. [Open mechanism 3355](3355.html)*

### 3444: Friction-gear centrifugal tachometer mechanism

Two balls on a governor keep one wheel at an almost constant speed. A roller compares this speed with the speed of the shaft, and a hand shows the result. The solver contains no centrifugal force: the balls fly out because they have inertia. As drawn, a spring pushes shaft 1 out of place in about 0.2 s. With stops and a second bearing, the instrument reads from 300 to 2400 rpm. It has no zero.

[![Plate 3444 and its simulation: a friction disk drives a ball governor, bevel gears, worms and a hand on a scale](3444.gif)](3444.html)

*One turn of shaft 1 at 1200 rpm, 20 times slower than real. With 25 pictures in one turn, some fine marks and teeth seem to turn backwards. Clearance 0.02 mm, friction 0.3 in the friction drives and 0.1 elsewhere. [Open mechanism 3444](3444.html)*

### 3963: Lever mechanism for a remote-controlled engine throttle

Lever 1 pushes oil through a pipe, and lever 3 at the other end follows. Oil can push, but it cannot pull harder than a vacuum. So only spring 8 brings lever 3 back. At 60° per second lever 3 stays within 1° of the ideal angle. At 600° per second the pressure falls to vacuum on the way back, and lever 3 trails by up to 17°.

[![Plate 3963 and its simulation: a hand lever pushes a piston, and oil moves a second lever in another housing](3963.gif)](3963.html)

*One cycle with lever 1 at 60° per second, 2.6 times faster than real. Clearance 0.05 mm, friction 0.1. [Open mechanism 3963](3963.html)*

## Limits

- The sizes come from the scans. The depth, the masses, the springs and the friction are assumptions. Each page lists its own.
- The contacts are softer than real steel, so the forces of a blow are estimates.
- The solver tests the contacts that belong to each mechanism. It does not test each part against each other part.
- The pages contain no comparison with a real machine.

## References

1. O. V. Egorova, M. Ceccarelli, IFToMM First President Ivan Ivanovich Artobolevski, *Proceedings of Higher Educational Institutions. Machine Building*, 2013, No. 8, 72–78. [doi:10.18698/0536-1044-2013-8-72-78](https://doi.org/10.18698/0536-1044-2013-8-72-78)
2. I. I. Artobolevsky, *Mechanisms in Modern Engineering Design*, translated by N. Weinstein, Mir Publishers, Moscow, 1975–1980. The plates in this post are from [volume II, part 1](https://archive.org/details/i.-i.-artobolevsky-mechanisms-in-modern-engineering-design-volume-2-part-1-mir-1979) (1212 to 1595), [volume IV](https://archive.org/details/i.-i.-artobolevsky-mechanisms-in-modern-engineering-design-volume-4-mir-1979) (3194 to 3444) and [volume V, part 1](https://archive.org/details/i.-i.-artobolevsky-mechanisms-in-modern-engineering-design-volume-5-part-1-mir-1976) (3963).
