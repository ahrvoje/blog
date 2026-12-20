---
title: String to double precision value in Mathematica
date: 2016-03-28
author: Hrvoje Abraham
source: https://www.tumblr.com/ahrvoje-blog/141858693618/string-to-double-precision-value-in-mathematica
---

It’s not only surprisingly tricky to import a valid C-style double precision literal as a Mathematica double precision value, but it is still not known how to do it correctly. One could think there are quite a few solutions available using various Mathematica APIs. The problem resulted in many forum posts (StackOverflow, StackExchange…) with many answers available, all of them containing serious drawbacks. In this post I will present a few different approaches, all of which fail for one reason or another.

Methods tested:

[StringToDouble.nb](StringToDouble.nb)

```wolfram
(* .NET import for method E *)
Needs["NETLink`"];
LoadNETType["System.Double"];

StringToDoubleA[s_] := N@ToExpression@StringReplace[s, "e" | "E" -> "*10^"]  (*FAILS*)
StringToDoubleB[s_] := N@ToExpression@StringReplace[s, "e" | "E" -> "*^"]  (*FAILS*)
StringToDoubleC[s_] := N@# &[Read[#, Number], Close@#] &@StringToStream@s  (*FAILS*)
StringToDoubleD[s_] := Internal`StringToDouble@s  (*FAILS*)
StringToDoubleE[s_] := Double`Parse@s  (*FAILS*)
StringToDoubleF[s_] := N@ImportString[s, "JSON"]  (*FAILS*)
StringToDoubleG[s_] := N@Interpreter["Number"][s]  (*FAILS*)
StringToDoubleH[s_] := N@First@ImportString[s, "List"]  (*FAILS*)
StringToDoubleI[s_] := N@ImportString[s, "CSV"][[1, 1]]  (*FAILS*)
StringToDoubleJ[s_] := N@ImportString[s, "Table"][[1, 1]]  (*FAILS*)
StringToDoubleK[s_] := First@ImportString[ExportString[N@First@ImportString[s, "List"], "Real64"], "Real64"]  (*FAILS*)
```

They were checked against the following tests:

| test ID | input string | C-style %.17g format | exact value |
| --- | --- | --- | --- |
| 1 | 1e-400 | 0 | 0 |
| 2 | 2.4703282292062326e-324 | 0 | 0 |
| 3 | 2.4703282292062327e-324 | 0 | 0 |
| 4 | 2.4703282292062328e-324 | 4.9406564584124654e-324 | 1*2^-1074 |
| 5 | 4.9406564584124654e-324 | 4.9406564584124654e-324 | 1*2^-1074 |
| 6 | 1e-320 | 9.9998886718268301e-321 | 2024*2^-1074 |
| 7 | 2.2250738585072009e-308 | 2.2250738585072009e-308 | 4503599627370495*2^-1074 |
| 8 | 2.2250738585072014e-308 | 2.2250738585072014e-308 | 4503599627370496*2^-1074 |
| 9 | 1e-25 | 1e-25 | 8711228593176025*2^-136 |
| 10 | 1e-23 | 9.9999999999999996e-24 | 6805647338418769*2^-129 |
| 11 | 1.2345678901234567890 | 1.2345678901234567 | 5559999489923579*2^-52 |
| 12 | 1.13e1 | 11.300000000000001 | 6361334473660826*2^-49 |
| 13 | 1e+19 | 1e+19 | 4882812500000000*2^11 |
| 14 | 1.9e+22 | 1.9000000000000002e+22 | 4529953002929688*2^22 |
| 15 | 2.7e22 | 2.7000000000000002e+22 | 6437301635742188*2^22 |
| 16 | 3.1e22 | 3.1000000000000002e+22 | 7390975952148438*2^22 |
| 17 | 7e22 | 7.0000000000000004e+22 | 8344650268554688*2^23 |
| 18 | 1.7976931348623158e+308 | 1.7976931348623157e+308 | 9007199254740991*2^971 |
| 19 | 1.7976931348623159e+308 | inf | $\infty$ |
| 20 | 1e+400 | inf | $\infty$ |

Example of checking method A against test 14:

[strtod_fail_example.nb](strtod_fail_example.nb)

```wolfram
(* Test 14 fails with StringToDoubleA. *)
test={"1.9e+22","4529953002929688*2^22"};
precise=SetPrecision[StringToDoubleA[test[[1]]],\[Infinity]]
exact=ToExpression[test[[2]]]

On[Assert]
Assert[precise==exact]
Off[Assert]

(* output: *)
(* 18999999999999997902848 *)
(* 19000000000000002097152 *)
(* Assert::asrtf:Assertion precise==exact failed. *)
```

Results:

| method ID | failed test IDs | comment |
| --- | --- | --- |
| A | 1, 2, 3, 4, 5, 6, 9, 10, 12, 14, 19, 20 |  |
| B | 1, 2, 3, 4, 6, 9, 10, 19, 20 |  |
| C | 1, 2, 3, 4, 5, 6, 9, 10, 13, 19, 20 | returns 0 for test 13 due to a bug in `Read[#, Number]` |
| D | 1, 2, 3, 4, 5, 6, 7, 11, 19, 20 |  |
| E | 2, 3, 19, 20 | tests 2-3 fail due to a bug in 64-bit .NET |
| F | 4, 14, 15, 16, 17, 19, 20 |  |
| G | 1, 2, 3, 4, 6, 9, 10, 12, 14, 19, 20 |  |
| H | 1, 2, 3, 4, 6, 19, 20 |  |
| I | 1, 2, 3, 4, 6, 19, 20 |  |
| J | 1, 2, 3, 4, 6, 19, 20 |  |
| K | 4, 5, 7 |  |

Most methods are close, but often the last bit is not correct, which nevertheless makes the results unusable. None of the native methods handle underflow, overflow and subnormal (denormalized) cases at all. Method D detects these cases but raises various errors. In other cases the result for literals of denormalized values tends to contain considerable error as they are deserialized using the complete 53-bit precision, regardless of the IEEE-754 double precision format limits. There is a hack to overcome these problems using ImportString/ExportString with “Real64” type argument exploited in method K.

The biggest disappointments are methods D, E, F. They should be able to import any valid double literal. In the case of F, JSON number literals really can’t end with a decimal point (RFC 4627, Section 2.4), but it also contains a bug preventing it from correctly deserializing numbers in some rather normal cases (tests 4, 14-17).

It seems there is no efficient and reliable method to load an IEEE-754 double precision literal in Mathematica and correctly reconstruct the value being serialized in a bit-precise way. To be continued…
