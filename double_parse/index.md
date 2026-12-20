---
title: Bug in 64-bit .NET System.Double.Parse
date: 2016-04-02
author: Hrvoje Abraham
source: https://www.tumblr.com/ahrvoje-blog/142126028848/bug-in-64-bit-net-systemdoubleparse
---

While preparing the previous post on problems with deserialization of a double precision value in Mathematica, I encountered a bug in MinGW-W64 atof, and now also another one in the 64-bit .NET `System.Double.Parse` and `Convert.ToDouble` methods (x64 mscorlib.dll v4.6.1073.0). The 32-bit versions don’t exhibit this behaviour. The case can be easily reproduced by running the following C# code for an x64 target:

[SystemDoubleParse.cs](SystemDoubleParse.cs)

```csharp
// .NET v4.6.1073.0 for x64 target on Windows 10
using System;

namespace NET_double_parse
{
    class Program
    {
        static void Main(string[] args)
        {
            Console.WriteLine("{0:G1}", System.Double.Parse("2.4703282292062325e-324")); // 0       - correct
            Console.WriteLine("{0:G1}", System.Double.Parse("2.4703282292062326e-324")); // 5E-324  - should be 0 !!!
            Console.WriteLine("{0:G1}", System.Double.Parse("2.4703282292062327e-324")); // 5E-324  - should be 0 !!!
            Console.WriteLine("{0:G1}", System.Double.Parse("2.4703282292062328e-324")); // 5E-324  - correct
            Console.ReadKey();
        }
    }
}
```

In both problematic cases the returned value is larger than the correct result $0$, as returned by other systems such as VisualC, MinGW-W64 `strtod`, Python…

[to_double.py](to_double.py)

```python
# Python 3.5.1 64-bit
print(float("2.4703282292062325e-324"))  #  0       - correct
print(float("2.4703282292062326e-324"))  #  0       - correct
print(float("2.4703282292062327e-324"))  #  0       - correct
print(float("2.4703282292062328e-324"))  #  5e-324  - correct
```

The correct answer is easy to verify as the exact value, e.g. $24703282292062327*10^{-340}$, is closer to $0$ than to the wrong value $2^{-1074}$ returned by .NET: 

$$
24703282292062327*10^{-340} - 0 < 2^{-1074} - 24703282292062327*10^{-340}
$$

For double precision literals/strings, this logic should be respected to at least 17 significant decimal digits.

<style>
@media (max-width: 410px) { main.post > h1 { font-size: min(2.3rem, 8.8vw); overflow-wrap: anywhere; } }
@media (max-width: 316px) { main.post > p .katex { font-size: 0.88em; } }
</style>
