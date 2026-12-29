# 24 lines in six complex dimensions, all at the same angle

The puzzle: fit 24 lines through one point so that the closest two are as far apart as possible. The same problem comes up when signals have to be told apart. Since 29 December 2026 this is the record in the public Game of Sloanes table for six complex dimensions.

An arrangement of 24 lines through the origin of **C⁶** with coherence **0.365942012542**. The [Game of Sloanes](https://github.com/gnikylime/GameofSloanes) table added it on 29 December 2026 as the entry for d = 6, n = 24, credited SGO ([pull request 35](https://github.com/gnikylime/GameofSloanes/pull/35)). Its previous entry was 0.36998252. Lower is better.

The [article](https://shivanggoria.vercel.app/24-lines/) explains the result, and has a page where you can push six lines apart by hand and check the 24 in your browser.

![Twenty four dots in a ring, every pair joined by a line](images/cover.png)

## Checking the result

```
python3 verify.py
```

It needs Python 3 and nothing else. Every number is read as an exact fraction, so there is no rounding. You should see:

```
24 lines in 6 complex dimensions, 276 pairs
largest overlap (coherence)  0.3659420125421521
smallest overlap             0.3659420125421520
276 of 276 pairs are below 0.36594202, the claim
276 of 276 pairs are below 0.36958999, best other file found
276 of 276 pairs are below 0.36998252, public table
PASS
```

To check any other file in the same format: `python3 verify.py FILE D N`.

## How it compares

| d = 6, n = 24 | Coherence |
|---|---|
| Welch bound (proven limit) | 0.36115756 |
| **This arrangement** | **0.36594201** |
| [RyanFDing/math-bounds-2026](https://github.com/RyanFDing/math-bounds-2026) | 0.36959000 |
| [Game of Sloanes, pull request 20](https://github.com/gnikylime/GameofSloanes/pull/20) | 0.36960537 |
| Game of Sloanes, previous table entry | 0.36998252 |

Compared on 27 December 2026 with the table, its pull requests 1 to 33, RyanFDing/math-bounds-2026, TheBenMeadows/packing-records, elder-plinius/V3R1T4S (its pull requests included) and loopstudioapp/science.

![All 276 overlaps, the table entry against this arrangement](images/fig-2-all-pairs.svg)

## Files

| File | What it does | Needs |
|---|---|---|
| `verify.py` | Exact check of the coherence | Python 3 |
| `data/6x24.txt` | The 24 unit vectors, in the Game of Sloanes format | |
| `data/6x24_200_digits.json` | The same vectors to about 200 digits, as [real, imaginary] pairs | |
| `search.mjs` | Finds the arrangement from random lines, usually in seconds | Node 18 |
| `closed_form.py` | Tests the suggested exact value to 200 digits | `mpmath` |
| `local_optimum.py` | Numerical test that no small move improves it | `numpy`, `scipy` |

## How the search works

`search.mjs` minimises a soft maximum of the squared overlaps with L-BFGS and sharpens it in steps. Twelve lines are free and the other twelve are their complex conjugates. With that rule it reached the arrangement 27 times in 11,085 tries. Without it, 6,830 tries got no lower than 0.369608.

![Final scores of the ordinary searches](images/fig-4-ordinary-searches.svg)

## What is proven and what isn't

- **Checked exactly:** every one of the 276 overlaps is below 0.36594202.
- **Numerical only:** all 276 overlaps are equal, to more than 200 digits.
- **Numerical only:** 1/coherence² is the real root of z³ − 16z² + 83z − 144 = 0, to more than 200 digits. There is no proof.
- **Numerical only:** it is a local optimum, up to unitary maps.
- **Open:** whether it is the best possible, and whether it was already known under another name. A literature search didn't find it, and no outside mathematician has reviewed it. If you recognise it, please open an issue.

## Credit

Shivang Goria. Assisted by AI: Claude, by Anthropic, was used for the search, the checks and the writing.

More projects: [shivanggoria.vercel.app](https://shivanggoria.vercel.app/)

Code is under the MIT licence (`LICENSE`). The files in `data/` and `images/` are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), the licence the table uses.
