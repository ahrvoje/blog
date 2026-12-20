---
title: Correctly rounded StringToDouble (strtod) for Mathematica
date: 2016-05-01
author: Hrvoje Abraham
source: https://www.tumblr.com/ahrvoje-blog/143701846793/correctly-rounded-stringtodouble-strtod-for
---

After having some trouble with importing double precision strings into Mathematica, as described in the previous few posts, I decided to write something myself: [StringToDouble.wl](StringToDouble.wl)

It is simple to use. Just import the package and `StringToDouble[str]` will return the correctly rounded double precision value.

[StringToDoubleExample.nb](StringToDoubleExample.nb)

```wolfram
<<StringToDouble`

StringToDouble["1.345e+18"]
```

The implementation takes great advantage of the arbitrary precision integer arithmetic Mathematica provides. Arbitrary precision generally can’t be avoided in this kind of task as the input string can be of any length, containing any number of decimal digits, so it is the only way to get the correctly rounded result.

The algorithm is based on Algorithm M from [this article](https://www.cs.uoregon.edu/Reports/TR-1990-001.pdf). This reference and many other details from [Rick Regan’s blog](https://www.exploringbinary.com/) were of great help during the process.

As string to double conversion has historically proved to be a tricky problem, and all compilers or systems have had or still have considerable problems with it (e.g. MinGW’s `atof` is heavily broken), rigorous testing was needed. For this purpose, I used a few of my tests, but also collected many cases from the most respected strtod implementation development ([David Gay’s strtod](https://www.netlib.org/fp/) available in the atof.c file), Rick Regan’s blog, the GCC test suite, and other sources. This Mathematica implementation passes them all. The complete [test collection](strtod_tests.toml) ([test notebook](StringToDouble_test.nb)) is available in [TOML](https://github.com/toml-lang/toml) format.

Using them, I was also able to [confirm](float_test.py) that Python’s `float(str)` implementation is of great quality. This was expected as it is using a modified version of David Gay’s work.

<style>
@media (max-width: 410px) { main.post > h1 { font-size: min(2.3rem, 11.5vw); overflow-wrap: anywhere; } }
</style>
