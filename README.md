# The degree of the origin in the nearest-predecessor tree on the integer line

**English** · [简体中文](README.zh-CN.md)

Assign independent uniform arrival times $`(T_j)_{j\in\mathbb{Z}}`$ on $`(0,1)`$ to the integers. Each vertex joins its nearest earlier vertex, choosing the vertex on the left in a distance tie. Let $`D`$ be the degree of the origin in the resulting undirected tree.

**Theorem.** There are constants $`B\gt 0`$ and $`0\lt \theta\lt \sqrt{2}-1`$ such that, as the integer $`m\to\infty`$,

```math
\mathbb{P}(D=1+m)=B(\sqrt{2}-1)^m+O(\theta^m).
\tag{1}
```

This proves the $`K=1`$ case of Huang's conjecture on the point probabilities of the degree. Equation (15) gives a limit representation for $`B`$. The model and conjecture appear in Xiaoyao Huang, *Local Limits and Structures of Nearest-Predecessor Random Graphs*, arXiv:2611.29929v1. [Definition 1.7](https://arxiv.org/html/2611.29929v1#S1.Thmtheorem7) · [Conjecture 4.11](https://arxiv.org/html/2611.29929v1#S4.Thmtheorem11)

## 1. The nearest earlier vertex on each side

Condition on $`T_0=t`$. Write $`N_0`$ for the distance to the nearest vertex on the right that arrived before $`t`$, and $`N_1`$ for the corresponding distance on the left. These distances are conditionally independent, with

```math
\mathbb{P}(N_d=n\mid T_0=t)=t(1-t)^{n-1},\qquad n\ge1.
```

The origin chooses exactly one parent. To count its children on a given side, observe that a vertex on the opposite side is farther from any new arrival than the origin is. On the chosen side, the earlier vertex at distance $`n`$ prevents every vertex beyond it from choosing the origin. It therefore suffices to examine the open gap of length $`n`$ between the origin and this earlier vertex. Both endpoints have arrived, and the interior vertices arrive in a uniformly random relative order.

Let $`P_{d,n}(z)`$ be the probability generating polynomial for the number of children contributed by this gap, with $`d=0`$ on the right and $`d=1`$ on the left. We have $`P_{d,1}=1`$. For $`n\ge2`$, the first interior arrival is at a distance $`j`$ uniform on $`\{1,\ldots,n-1\}`$. It chooses the origin when $`2j\le n`$ on the right and when $`2j\lt n`$ on the left. Once it arrives, it prevents every vertex beyond distance $`j`$ on its side from choosing the origin. The vertices inside the remaining gap of length $`j`$ still have uniform relative order. Consequently,

```math
(n-1)P_{d,n}(z)=\sum_{j=1}^{n-1}P_{d,j}(z)
 +(z-1)\sum_{1\le j\le\lfloor(n-d)/2\rfloor}P_{d,j}(z).
\tag{2}
```

Whenever the origin gains a child, the length of the remaining gap decreases by at least a factor of two. Hence $`\deg P_{d,n}\le\lfloor\log_2 n\rfloor`$. Since the coefficients are nonnegative and sum to one, the polynomials grow at most polynomially in $`n`$, uniformly on compact sets of $`z`$.

## 2. The conditional generating function

Put $`q=1-t`$. Averaging over the geometric gap length gives the conditional generating function on side $`d`$,

```math
G_d(q,z)=(1-q)\sum_{n\ge1}P_{d,n}(z)q^{n-1},\qquad 0\le q\lt 1.
```

For each such $`q`$, this function is entire in $`z`$ by the polynomial bound in Section 1. The two sides are independent conditional on $`T_0`$. Thus the generating function of the total number $`D-1`$ of children satisfies, initially for $`\lvert z\rvert\le1`$,

```math
M(z)=\mathbb{E}[z^{D-1}]=\int_0^1G_0(q,z)G_1(q,z)\,dq.
\tag{3}
```

Subtracting consecutive instances of (2) gives $`n(P_{d,n+1}-P_{d,n})=(z-1)P_{d,j}`$ when $`n=2j+d-1`$ for some $`j\ge1`$. The difference vanishes for all other $`n`$. The identity also holds at $`n=1`$ by (2) at $`n=2`$. Multiplying by $`q^{n-1}`$ and summing gives

```math
\partial_qG_d(q,z)=\frac{(z-1)q^d}{1-q^2}\,G_d(q^2,z),
\qquad G_d(0,z)=1.
\tag{4}
```

For the gap $`n=2`$, the single interior vertex is a midpoint, giving $`P_{0,2}=z`$ and $`P_{1,2}=1`$. Differentiating (4) in $`z`$ at $`z=1`$ yields a second check. The conditional mean number of children, summed over both sides, is $`\int_0^q(1+s)/(1-s^2)\,ds=-\log(1-q)=-\log t`$. Integrating over $`t`$ gives $`\mathbb{E} D=2`$.

To turn the squaring map in (4) into a translation, set

```math
L=\log 2,\quad s=e^{-x},\quad q=e^{-s},\quad
y_d(x,z)=G_d(e^{-e^{-x}},z),\quad a(z)=(z-1)/2.
```

Equation (4) becomes the delay equation on the real line

```math
y'_d(x,z)=a(z)k_d(e^{-x})y_d(x-L,z),\qquad
k_d(s)=\frac{s e^{-ds}}{\sinh s},
\tag{5}
```

where the prime denotes differentiation in $`x`$. For $`s\gt 0`$, we have $`0\lt k_d(s)\le1`$, and $`k_d(s)=1+O(s)`$ as $`s\downarrow0`$. The integration measure in (3) becomes

```math
dq=e^{-x}e^{-e^{-x}}\,dx.
\tag{6}
```

## 3. The unique critical root

As $`x\to\infty`$, the coefficient $`k_d(e^{-x})`$ tends to one. Exponential solutions of the limiting equation satisfy the characteristic equation $`\Delta_z(p)=0`$, where

```math
\Delta_z(p)=p-a(z)e^{-Lp}.
```

Write $`R=1+\sqrt{2}`$. At $`z=R`$, the exponent $`p=1/2`$ is a root. Two factors growing like $`e^{x/2}`$ would exactly offset the factor $`e^{-x}`$ in (6). To obtain an asymptotic for individual coefficients, we need to locate every root with real part at least $`1/2`$.

If $`\Re p\gt -1`$ and $`\Delta_z(p)=0`$, then

```math
1=z\int_0^{1/2}u^p\,du+\int_{1/2}^1u^p\,du.
\tag{7}
```

Indeed, the right-hand side is $`[1+(z-1)2^{-p-1}]/(1+p)`$. For $`\lvert z\rvert\le R`$ and $`\Re p\ge1/2`$, its modulus is bounded by

```math
R\int_0^{1/2}u^{1/2}\,du+\int_{1/2}^1u^{1/2}\,du=1.
```

Equality forces $`\Re p=1/2`$ and $`\lvert z\rvert=R`$. Equality in the triangle inequality also forces $`u^{i\Im p}`$ to have constant argument on $`(1/2,1)`$, so $`\Im p=0`$. Equation (7) then gives $`z=R`$.

At $`(z,p)=(R,1/2)`$, we have $`\partial_p\Delta_z(p)=1+L/2\gt 0`$. The implicit function theorem gives a simple analytic root $`\lambda(z)`$ near $`R`$, with

```math
z=1+2\lambda\,2^\lambda,\qquad
\lambda(R)=\tfrac{1}{2},\qquad
\lambda'(R)=\frac{1}{\sqrt{2}(2+\log 2)}.
\tag{8}
```

For each $`z_0`$ with $`\lvert z_0\rvert\le R`$ and $`z_0\ne R`$, choose $`0\lt c\lt 1/2`$ and a neighborhood of $`z_0`$ such that every characteristic root there has real part less than $`c`$. Near $`R`$ we can likewise choose $`0\lt c\lt 1/2`$ so that $`\lambda(z)`$ is the only root in $`\Re p\ge c`$ and $`\Re\lambda(z)\gt c`$. To justify both choices, observe that a root with $`\Re p\ge1/4`$ satisfies $`\lvert p\rvert\le\lvert a(z)\rvert 2^{-1/4}`$. For bounded $`z`$ these roots thus lie in one compact set. At fixed $`z_0`$ they are isolated, so only finitely many lie there. We can choose $`c`$ in the gap below $`1/2`$ and then shrink the neighborhood. Compactness prevents any further roots from entering the half-plane, and local uniqueness controls the simple root near $`R`$.

## 4. One-sided asymptotics and positivity

In the neighborhoods chosen in Section 3 we have, locally uniformly in $`z`$ for $`x\ge0`$,

```math
\begin{aligned}
y_d(x,z)&=O(e^{cx}) &&(z_0\ne R),\\
y_d(x,z)&=A_d(z)e^{\lambda(z)x}+O(e^{cx}) &&(z_0=R).
\end{aligned}
\tag{9}
```

Here $`A_d`$ is analytic near $`R`$ and $`A_d(R)\gt 0`$. Fix a side $`d`$ and write $`y=y_d`$ for the proof.

**Growth bound.** Take all the neighborhoods inside $`\lvert z\rvert\lt 5/2`$. Nonnegativity of the coefficients gives $`\lvert y(x,z)\rvert\le y(x,5/2)`$. By (5), $`y(x,5/2)`$ is positive and increasing. Since $`k_d\le1`$, this implies $`y'(x,5/2)\le(3/4)y(x,5/2)`$. Thus $`y(x,z)=O(e^{3x/4})`$ uniformly for $`x\ge0`$, and (5) gives the same bound for $`y'(x,z)`$. Both are uniformly bounded on $`[-L,0]`$.

**Laplace transform.** For $`x\ge0`$, write $`y'=a(z)y(x-L,z)+g`$, where

```math
g(x,z)=a(z)\bigl(k_d(e^{-x})-1\bigr)y(x-L,z).
```

The function $`k_d(s)`$ is analytic at zero, so $`k_d(e^{-x})-1`$ and its $`x`$-derivative are both $`O(e^{-x})`$. It follows that $`g`$ and $`g'`$ are $`O(e^{-x/4})`$. Taking Laplace transforms for $`\Re p\gt 3/4`$ gives

```math
\begin{aligned}
Y(p,z)&=\int_0^\infty e^{-px}y(x,z)\,dx=\frac{H(p,z)}{\Delta_z(p)},\\
H(p,z)&=y(0,z)+a(z)\int_0^L e^{-pu}y(u-L,z)\,du
             +\int_0^\infty e^{-pu}g(u,z)\,du.
\end{aligned}
\tag{10}
```

The first integral in $`H`$ contains the values on the initial interval $`[-L,0]`$. The last integral converges locally uniformly for $`\Re p\gt -1/4`$, giving joint holomorphy of $`H`$ in $`p,z`$ there. On the strip $`c\le\Re p\le2`$, integration by parts in the two integrals gives $`H=y(0,z)+O(1/\lvert\Im p\rvert)`$ as $`\lvert\Im p\rvert\to\infty`$. Since $`\Delta_z(p)=p+O(1)`$ in this strip, we have uniformly

```math
\frac{H(p,z)}{\Delta_z(p)}-\frac{y(0,z)}{p+1}
   =O(\lvert\Im p\rvert^{-2}).
\tag{11}
```

Invert the Laplace transform of $`y(x,z)-y(0,z)e^{-x}`$ on $`\Re p=2`$. For Fourier inversion, extend $`e^{-2x}(y(x,z)-y(0,z)e^{-x})`$ by zero to $`x\lt 0`$. This function is continuous and integrable, and (11) makes its Fourier transform integrable. Move the contour to $`\Re p=c`$. By (11) the horizontal integrals vanish as the height tends to infinity. The integral on the new line converges absolutely and is $`O(e^{cx})`$. On a smaller closed neighborhood of $`z_0`$, the bounded-height portion of that line stays uniformly separated from the zeros of $`\Delta_z`$.

Near $`R`$ the contour crosses just the simple root $`\lambda(z)`$, and at the other points it crosses no roots. Adding back $`y(0,z)e^{-x}`$ gives (9) with the analytic coefficient

```math
A_d(z)=\frac{H(\lambda(z),z)}{1+L\lambda(z)},
\tag{12}
```

where $`H`$ is computed for side $`d`$.

**Positivity.** Fix $`z=R`$ and choose $`b`$ with $`c\lt b\lt 1/2`$. Since $`a(R)=\tfrac{1}{2} 2^{1/2}\gt b2^b`$ and $`k_d(e^{-x})\to1`$, there is $`X`$ such that $`a(R)k_d(e^{-x})\ge b2^b`$ for $`x\ge X`$. On the compact interval $`[X-L,X]`$, the continuous function $`y(x,R)`$ is strictly positive. Choose $`\eta\gt 0`$ small enough that $`v(x)=\eta e^{bx}\le y(x,R)`$ there. For $`x\ge X`$, we have $`v'(x)\le a(R)k_d(e^{-x})v(x-L)`$. Integrating on successive intervals of length $`L`$ and applying (5) gives $`y(x,R)\ge\eta e^{bx}`$ for all $`x\ge X`$. With $`b\gt c`$, this lower bound rules out $`A_d(R)=0`$ in (9). The positive function $`e^{-x/2}y_d(x,R)`$ therefore has a strictly positive limit,

```math
A_d(R)=\lim_{x\to\infty}e^{-x/2}y_d(x,R)\gt 0.
\tag{13}
```

## 5. Mixing over the arrival time and extracting coefficients

For each finite $`x`$, $`y_d(x,z)`$ is entire in $`z`$. On $`x\le0`$, we have $`q\le e^{-1}`$, so $`y_d`$ is bounded there uniformly on compact sets of $`z`$, while the weight in (6) is integrable. For $`x\ge0`$, (9) bounds the weighted product in (3) by $`O(e^{(2c-1)x})`$ in a neighborhood of every $`z_0`$ with $`\lvert z_0\rvert\le R`$ and $`z_0\ne R`$. Since $`2c\lt 1`$, the integral extends $`M`$ holomorphically throughout the open disk and across each such boundary point.

Near $`R`$, shrink the neighborhood so that $`\Re\lambda+c\lt 1`$ and $`\Re\lambda\lt 1`$. On $`x\ge0`$, subtract $`A_0A_1 e^{(2\lambda-1)x}`$ from the weighted product $`e^{-x}e^{-e^{-x}}y_0y_1`$. By (9) and $`e^{-e^{-x}}=1+O(e^{-x})`$, the cross terms, the product of the two error terms, and the correction to the leading weight are bounded, respectively, by

```math
O(e^{(\Re\lambda+c-1)x}),\qquad
O(e^{(2c-1)x}),\qquad
O(e^{(2\Re\lambda-2)x}).
```

These bounds are uniformly integrable on a smaller neighborhood. For $`\lvert z\rvert\lt R`$, Section 3 gives $`\Re\lambda\lt 1/2`$, so we can integrate the subtracted exponential on the positive half-line. This gives the meromorphic continuation

```math
M(z)=\frac{A_0(z)A_1(z)}{1-2\lambda(z)}+J(z)
\tag{14}
```

near $`R`$, with $`J`$ holomorphic. On overlaps with the other neighborhoods, all characteristic roots have real part less than some $`c\lt 1/2`$. In particular $`\Re\lambda\lt 1/2`$, so both continuations equal the convergent integral (3).

By (8), (13), and (14), $`M`$ has a simple pole at $`R`$ with principal part $`B/(1-z/R)`$, where

```math
B=\frac{A_0(R)A_1(R)}{2R\lambda'(R)}
 =\frac{2+\log 2}{\sqrt{2}(1+\sqrt{2})}\,A_0(R)A_1(R)\gt 0.
\tag{15}
```

Since $`t=1-e^{-s}\sim s`$ as $`s\downarrow0`$, (13) equivalently reads $`A_d(R)=\lim_{t\downarrow0}t^{1/2}G_d(1-t,R)`$. Each $`G_d`$ is determined by the finite-gap recurrence (2) and its geometric average in Section 2.

After subtraction of the principal part, the remainder is holomorphic in an open neighborhood of the closed disk $`\lvert z\rvert\le R`$. By compactness it is holomorphic on a disk of radius greater than some $`r\gt R`$. Cauchy's coefficient estimate gives

```math
[z^m]M(z)=B R^{-m}+O(r^{-m}).
```

Now $`[z^m]M(z)=\mathbb{P}(D=1+m)`$ and $`R^{-1}=\sqrt{2}-1`$. Taking $`\theta=r^{-1}`$ proves (1).
