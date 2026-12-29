# Why two lobes?

**Prime pairs on a string** · Jeff Grannis · Working note 1.0 · 29 December 2026

The primes 41 and 43 produce two broad lobes on a loop. So do 419 and 421, with ten times as many fine ripples. What stays the same when the midpoint changes from 42 to 420?

[Mathematical note](Prime_String_Map.md) · [Three-page PDF](Prime_String_Map.pdf) · [Interactive models](index.html) · [Verification](data/checks.txt)

![Four equal-amplitude wave pairs. The pairs 41 and 43 and 419 and 421 each produce two envelope lobes. At midpoint 105, the pair 103 and 107 produces four lobes, and 101 and 109 produces eight.](Why_Two_Lobes.png)

[Full-size poster](Why_Two_Lobes.png) · [Vector artwork](Why_Two_Lobes.svg) · [Print PDF](Why_Two_Lobes.pdf)

## Two ways to explore the shapes

Use **Code → Download ZIP**, extract the archive and open [index.html](index.html) in a browser. The simulations run offline, without a server or external libraries.

1. **Atlas loop.** Select 41 and 43, then 419 and 421. Both gaps equal two. Now hold the midpoint at 105 and switch from 103 and 107 to 101 and 109. The gap doubles and so does the number of lobes. The enlarged arc always shows six carrier cycles.
2. **Pinned window.** Keep the center at 420 and play one cycle. Compare the twins alone with the full curve. Select Mode 3, then widen the window. Two former endpoints become interior bends. The share of energy in this mode falls from 67.9% to 1.1%. Excluding just the terms for 103 and 107 in the wider window brings it back to 67.1%.

The loop follows a trigonometric identity for any pair of distinct positive integer frequencies. The pinned string depends on the chosen prime sum and endpoints. These models illustrate classical waves. They provide no physical evidence for fundamental strings.

## Reproduce the results

Run from the repository root with Python 3.9 or newer. The calculations use only the standard library.

```sh
python3 Prime_String_Map.py --check --detail
python3 Prime_String_Map.py --loop 419 421
python3 Prime_String_Map.py 420 --radius 9
python3 Prime_String_Map.py 420 --radius 9 --omit 103 107
python3 Prime_String_Map.py 342
```

The [checker](Prime_String_Map.py) compares the sum of two harmonics with its factored form. It also recomputes the pinned profile from the original weighted prime sum, checks the energy by integrating the slopes, and verifies the first and third modes by piecewise integration. See the [reference output](data/checks.txt) for the bends and mode shares. Very small differences in final digits can occur across math libraries.

To regenerate the vector poster and compare it with the original, run the following in a POSIX shell.

```sh
mkdir -p rerun
python3 poster.py > rerun/Why_Two_Lobes.svg
diff -u Why_Two_Lobes.svg rerun/Why_Two_Lobes.svg
```

For PNG and print exports, use Inkscape. The distributed artwork uses DM Sans and DejaVu Serif. Font substitutions and renderer versions can change the appearance.

```sh
inkscape rerun/Why_Two_Lobes.svg --export-filename=rerun/Why_Two_Lobes.png --export-width=1600
inkscape rerun/Why_Two_Lobes.svg --export-filename=rerun/Why_Two_Lobes.pdf
```

## Context and citation

This follows [the 42 condition](https://github.com/jeffgrannis/twin-prime-centers), [Why 107?](https://github.com/jeffgrannis/rh/blob/main/notes/Why_107.md) and [Why 420?](https://github.com/jeffgrannis/twin-prime-windows). The earlier 7.25% measures the twins’ contribution to the difference between the two endpoint heights. The pinned model removes that difference before computing vibration energy.

See [CITATION.cff](CITATION.cff). The [checksums](SHA256SUMS) cover the distributed files except the checksum list itself. Verify with `sha256sum -c SHA256SUMS` or `shasum -a 256 -c SHA256SUMS`.

Computation, illustration and drafting were assisted by ChatGPT.
