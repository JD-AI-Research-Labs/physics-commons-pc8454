# Counting initial states with several surviving peaks

Use the quantities $V,R,D,m$ in [the deterministic proof](heights.md). Throughout, random words are uniform on the strings of length $N$ with letters in $\{0,1,2,3\}$ and sum $N$. Put $\omega=\max V-\min V$. We prove
$$
   \Pr\big(\omega\le2D\ \text{or four cyclically alternating
                            high and low vertices exist}\big)=O(1/N).         \tag{5}
$$
The key is to vary the heights of two disjoint arcs separately while preserving both the total and the height residue. A single near-tie has the wrong order for (5).

## 1. Sampling and elementary estimates

Equivalently take independent letters with probabilities proportional to $1,q,q^2,q^3$, with $q>0$ chosen to give mean one, then condition on sum $N$. Such a $q$ exists by continuity, or solve $2q^3+q^2=1$. The sum conditioning costs a factor $O(\sqrt N)$ on arbitrary events, and at most a constant on events determined by up to three quarters of the letters. Indeed a sum of $n$ such letters has maximal atom $O(1/\sqrt n)$ and mass at its mean asymptotic to $1/\sqrt{2\pi n\operatorname{Var}(z_0)}$, using variance before conditioning. For completeness, the centered characteristic function has modulus strictly below one on $[-\pi,\pi]$ off zero and expansion $1-\operatorname{Var}(z_0)t^2/2+O(|t|^3)$. Fourier inversion gives the upper bound by domination by $e^{-cn t^2}$, and the asymptotic by rescaling $t$ by $1/\sqrt n$ and dominated convergence.

With a universal sufficiently small $c>0$,
$$
                          \mathbb E e^{cR^2/N}\le C.                         \tag{6}
$$
Indeed the uncentered $h$ can be taken to be partial sums of $z_i-1$ starting at zero. On the first half, before conditioning, the maximum absolute partial sum has tail $C e^{-c u^2/N}$ at height $u$ by the exponential martingale inequality for bounded independent increments. Explicitly apply the maximal inequality to the exponential of the sum or its negative, using the centered one-step bound $\mathbb E e^{t(z_i-1)}\le e^{Ct^2}$ and optimizing over $t$. Conditioning costs only a constant there. On the second half use reversed partial sums from the other end. This bounds the oscillation of $h$, proving (6).

We use an elementary small-oscillation estimate. On any fixed interval of at least $c_*N$ consecutive indices, and for $x>0$, there is an event $E(x)$ depending only on letters in this interval such that
$$
       \{\omega\le x N^{3/2}\}\subset E(x),\qquad
                   \Pr(E(x))\le C_{c_*}(x+N^{-1/2})^{24}.                    \tag{7}
$$
Choose 24 disjoint subintervals of equal length $2l+1$, with $l\asymp N$ and total length at most $N/2$. Require
$$
                     |V_{a+2l}-2V_{a+l}+V_a|\le 2xN^{3/2}
$$
on each, where $a$ is the subinterval's start. These differences only use the internal letters. Indeed each equals
$$
                  \sum_{j=1}^l(h_{a+l+j}-h_{a+j}).
$$
The coefficient of $z_{a+k}-1$ is $k-1$ for $1\le k\le l+1$. Before conditioning, pair positions $k$ and $k+\lfloor l/2\rfloor$ for $1\le k\le\lfloor l/2\rfloor$. Reveal each pair except for the order when its two letters are zero and one in some order. With probability $1-C e^{-cN}$ at least $cN$ independent fair orders remain by binomial concentration. They have identical effect size $\lfloor l/2\rfloor$ on the tested difference. Since a sum of $k$ fair bits has largest atom $O(k^{-1/2})$ by the central binomial bound, this gives probability at most $C(x+N^{-1/2})$ for each test. The tests are independent before conditioning. The constant cost to condition these subintervals gives (7).

## 2. Reducing to separated arcs

The event $\omega\le2D$ and also the possibility of alternating high and low vertices with some successive gap at most $N^{3/4}$ have combined probability $O(N^{-2})$. Outside the exceptional tail $R>N^{1/2+1/16}$ in (6), either event implies
$$
                    \omega\le 2D+R N^{3/4}\le C N^{3/2-3/16}
$$
by (1)–(2). Apply (7).

For the remaining quadruples group $R$ by $R\le K\sqrt N$ and, for $K>1$, $R>K\sqrt N/2$, using $K=1,2,4,\dots$. Group the smallest cyclic gap by
$$
              \rho N/2<\text{smallest gap}\le\rho N,\qquad
              \rho=2^{-j},\quad j\ge2,\quad \rho>N^{-1/4}.
$$
Here $\rho$ is just a scale parameter. We necessarily have
$$
             D\le C K^2N,\qquad
       \omega\le 2D+R\rho N\le C K^2\rho N^{3/2}.                    \tag{8}
$$

For each $\rho$ partition the ring into $O(1/\rho)$ intervals of length at most $\rho N/40$, using almost equal lengths. The four witnesses lie in four distinct cyclically ordered intervals $A,B,C,D'$ with gaps at least $\rho N/3$. Take the high witnesses in $A,C$ and the low ones in $B,D'$. There are at most $C_0\rho^{-4}$ choices. For one choice the two necessary near-ties are
$$
     |\max_A V-\max_C V|\le C_1K^2N,\qquad
     |\min_B V-\min_{D'} V|\le C_1K^2N.                              \tag{9}
$$
All constants here are independent of $K,\rho,N$.

## 3. Two independent variations

Choose blocks of letters just before and after each of $A$ and $B$, within the intervening gaps. Each of the four blocks has length $2b$ with $b=\lfloor\rho N/100\rfloor$. Take them disjoint, with at least two spare sites at each end between the blocks and the test intervals. In particular there is room in the shared gap between $A$ and $B$. Fix also a contiguous unused interval of length at least $N/8$ disjoint from all four blocks. This is possible since there are only four short blocks. In (7) take this unused interval and $x=C K^2\rho$ as in (8).

For each of $A$ and $B$, pair its two blocks into $b$ groups of four sites
$$
                        i,\ i+b,\ j,\ j+b
$$
with $i$ running through the first half of the preceding block and $j$ its counterpart in the following block. Unwrap the ring with the cut in a spare gap away from these constructions. Call the group active when the letters in order are either $(0,1,1,0)$ or $(1,0,0,1)$. Reveal all the other letters and which groups are active, keeping the choices within active groups hidden. These choices are independent fair bits even under the sum condition, as both alternatives have the same total. They also have identical first moments along the ring.

In fact switching from the first to the second alternative adds one to $h$ on $[i,i+b)$ and subtracts one on $[j,j+b)$, up to a common additive constant in $h$. Its centered version therefore has exactly these changes. Consequently $V$ is raised by $b$ throughout the enclosed test interval and unchanged on the other three test intervals, up to an overall constant. This is the reason for using four sites. It makes the two tests (9) depend on separate collections of fair bits, with each switch changing the relevant difference by $b$.

Divide the groups in each family deterministically into two batches of almost equal size, called 1 and 2. Except on an event of probability $C\sqrt N e^{-c b}$ each of the four batches has at least $c b$ active groups, by independent binomial concentration before conditioning. On this good event, even after revealing all choices of one batch in each family, (9) has conditional probability at most
$$
 \left(\frac{C(1+K^2N/b)}{\sqrt b}\right)^2
                              \le \frac{C K^4}{N\rho^3}.          \tag{10}
$$
Indeed each test asks for a binomial sum in an interval of length $O(K^2N/b)$. This calculation concerns the two tests at the displayed deterministic tolerances, regardless of the actual $R$.

## 4. Paying for the smallest gaps and large slopes

We justify how to keep the additional savings from (6) and (7) when applying (10). These savings allow the sum over all scales without logarithmic factors.

Denote the information revealed before either batch of choices by $\mathcal F_0$, and the information after additionally revealing batch $j$ from both families by $\mathcal F_j$ for $j=1,2$. Both the good event and $E(C K^2\rho)$ in (7) are $\mathcal F_0$-measurable. The latter is necessary by (8). Let $Y=(h_i-\bar h)_i$ and $Y_j=\mathbb E[Y\mid\mathcal F_j]$. Since $Y$ is linear in the centered letters and the two batches of choices are conditionally independent given $\mathcal F_0$,
$$
                           Y=Y_1+Y_2-Y_0 .
$$
For $K>1$ and large $N$, at least one of $\|Y_j\|_\infty$, $j=0,1,2$, must exceed $K\sqrt N/10$ on the specified $R$ range. For each $j$ the probability of this event is at most $C e^{-cK^2}$ by conditional Jensen applied to (6), since the exponential of the squared norm is convex. When $K=1$ the whole sample space can be used, increasing $C$.

For each of those at most three $\mathcal F_j$-measurable alternatives, intersect it with the event from (7). Its probability is bounded by the geometric mean of the two bounds, hence at most
$$
                          C e^{-cK^2}(K^2\rho)^{12}.
$$
Conditional on $\mathcal F_j$ we still have (10) on the good event, for $j=0$ as well by averaging. Multiplying, and summing over the interval choices, bounds the contribution at $K,\rho$ by
$$
                \frac{C}{N} K^{28} e^{-cK^2}\rho^5 .
$$
This is summable in both dyadic parameters. The bad-batch exceptions need be counted only once per interval choice and $\rho$, independent of $K$. Their total is negligible since $b\ge c N^{3/4}$. Together with §2 this proves (5).

## 5. Residue exceptions and a matching lower bound

For clarity we recall the Fourier calculation of [Kuang, §2](https://github.com/fykuang02/PC-8454/blob/v1/README.md). Let $A_N=[x^N]\,(1+x+x^2+x^3)^N$. At Fourier index $j$ write $q=N/\gcd(N,j)$ and $r=q/\gcd(q,2)$. Up to a constant phase the character sum over initial words is
$$
      [x^N]\,(1-(-x)^q)^{N/q}(1-(-x^2)^r)^{N/r}
$$
by factoring $(1+x)(1+x^2)$ and multiplying over roots of unity. For $q\ge3$ the modulus is at most $2^{N/q+N/r}\le2^N$. For $q=2$ combine the factors as $(1-x^4)^{N/2}(1+x^2)^{N/2}$ to get the same bound. Also $A_N\ge3^N/(2N+1)$ by keeping only letters $0,1,2$ and using symmetry and unimodality of their sum counts, preserved by convolution with three consecutive ones. Fourier inversion gives
$$
            \left|\Pr(M=k)-1/N\right|\le (2N+1)(2/3)^N
                     \qquad(0\le k<N).                             \tag{11}
$$
Thus the at most four residues in the first exception of [the deterministic argument](heights.md) contribute $O(1/N)$. Also $M=0$ forces $T=1$, providing a lower bound $(1-o(1))/N$ on the probability of $T<N$.
