# An inequality for polynomials with separated real zeros

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07625](https://hexagonmath.org/2612.07625).

In April 2012 P. Brändén, I. Krasikov and B. Shapiro conjectured an inequality for polynomials whose zeros are
real numbers with a minimum distance from each other [1]. The paper in this repository, [paper.tex](paper.tex),
proves it.

## The question

Take a polynomial p, a number x, and multiply the values of p at two points that lie at the same distance s to
the left and to the right of x:

    P(s) = p(x - s) p(x + s)

For p(x) = x^3 - 16x, which is zero at -4, 0 and 4, and for x = 2 this gives

| s | P(s) | step |
| --- | --- | --- |
| 0 | 576 | |
| 1 | 315 | down by 261 |
| 2 | 0 | down by 315 |

The second step down is at least as large as the first one. The conjecture says that this is always so if all
zeros of p are real and any two of them have a distance of 4 or more:

    p(x)^2 - p(x-1)p(x+1)  <=  p(x-1)p(x+1) - p(x-2)p(x+2)    for all real x

If the zeros are closer together, it can fail. For p(x) = x^3 - 9x with the zeros -3, 0, 3 and x = 1.5 the three
products are 102.5, 30.1 and 49.8.

In general there are three numbers l <= d and g, none of them negative, instead of 0, 1 and 1. The conjecture says
that the step from P(d) to P(d+g) goes down by at least as much as the step from P(l) to P(l+g) if the zeros have
distances of 2(l+d+g) or more.

## The answer

The conjecture is true, and the number 2(l+d+g) cannot be made smaller for any l < d and g > 0. The paper also
shows what is behind it: if the zeros of p have distances of M or more, then P is a concave function for all s
between -M/4 and M/4. In terms of p and its derivatives this means

    p(a)p''(b) + p''(a)p(b)  <=  2 p'(a)p'(b)    whenever a and b are at most M/2 apart

For a = b this is a classical inequality of Laguerre, which holds for all polynomials with only real zeros.
That distances between the zeros sharpen it was shown in another form by K. Dilcher and K. B. Stolarsky in 1991 [6].

## The idea of the proof

Up to a constant, P(s) is the product of the numbers y^2 - s^2, where y runs through the distances of the zeros
from x. If one zero is moved towards x and the others stay where they are, the inequality can only become harder to
satisfy. So one can push all zeros together until they are equally spaced. Then P is a cosine minus a constant,
times four gamma functions. If there were infinitely many zeros, only the cosine would be left, and for the cosine
both sides are equal. For finitely many zeros the inequality comes down to the fact that the quotient of two simple
infinite sums is decreasing.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about five seconds. The last line has to be
CONFIRMED. The program computes with whole numbers and fractions, so nothing is rounded. It tests the inequality for
about 120,000 polynomials, carries out the pushing of the zeros step by step, and finds polynomials that violate the
inequality if the distances are a little smaller.

    python3 second_check.py

This takes a few seconds and shares no code with the first program. It tests the formulas with the gamma function
that the end of the proof uses.

The programs only test examples. That the statement holds for all polynomials rests on the proof.

## Where the conjecture comes from

It is Conjecture 3 in the first version of the preprint [1]. The second version of 2013 and the printed article [2]
do not contain it, because the authors took out the part on inequalities of this kind. Krasikov found the first
inequalities of this kind in 2003 [3]. The printed article has three other conjectures. J. Leake and N. Ryder proved
two of them [4], and C. D. Long disproved the third one as it stands and proved a corrected form [5].

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

P being concave is a statement about its second derivative. Do the fourth, sixth, eighth, ... derivative have the
sign that they have for the cosine, for the same range of s? In a test with 20000 random polynomials (the last step of
verify.py) there was no exception. After the first version of this paper S. Senge proved that the answer is yes
([hexagon:2612.11391](https://hexagonmath.org/2612.11391v1)). The paper also asked whether equally spaced zeros give the
smallest sufficient distance for polynomials of a given degree. Z. Meng proved that they do
([hexagon:2612.09177](https://hexagonmath.org/2612.09177v1)).

## References

1. P. Brändén, I. Krasikov and B. Shapiro, [Elements of Pólya-Schur theory in finite difference
   setting](https://arxiv.org/abs/1204.2963v1), preprint, version 1, 13 April 2012.
2. P. Brändén, I. Krasikov and B. Shapiro, [Elements of Pólya-Schur theory in the finite difference
   setting](https://doi.org/10.1090/proc/13115), *Proceedings of the American Mathematical Society* 144 (2016),
   4831-4843.
3. I. Krasikov, [Discrete analogues of the Laguerre inequality](https://arxiv.org/abs/math/0204098), *Analysis and
   Applications* 1 (2003), 189-197.
4. J. Leake and N. Ryder, [Connecting the q-multiplicative convolution and the finite difference
   convolution](https://arxiv.org/abs/1712.02499), *Advances in Mathematics* 374 (2020), 107334.
5. C. D. Long, [Discrete multiplier sequences of infinite support and a finite
   counterexample](https://hexagonmath.org/abs/2612.06998), preprint, 24 December 2026.
6. K. Dilcher and K. B. Stolarsky, [Zeros of the Wronskian of a polynomial](https://doi.org/10.1016/0022-247X(91)90160-2),
   *Journal of Mathematical Analysis and Applications* 162 (1991), 430-451.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
