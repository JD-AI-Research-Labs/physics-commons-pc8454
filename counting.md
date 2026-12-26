# Counting initial states with several surviving peaks

Use the quantities $V,R,D,m$ in [the deterministic proof](heights.md). Throughout, random words are uniform on the strings of length $N$ with letters in $\{0,1,2,3\}$ and sum $N$. Put $\omega=\max V-\min V$. We prove
$$
                  \Pr(2<T<N)\le C \tau(N)(\log N)^{26}/N^2,        \tag{6}
$$
where $\tau(N)$ counts divisors. We vary the heights of two disjoint arcs separately while preserving both the total and the height residue. One height condition is an exact congruence, the other a near-tie.

## 1. Sampling and elementary estimates

Equivalently take independent letters with probabilities proportional to $1,q,q^2,q^3$, with $q>0$ chosen to give mean one, then condition on sum $N$. Such a $q$ exists by continuity, or solve $2q^3+q^2=1$. The sum conditioning costs a factor $O(\sqrt N)$ on arbitrary events, and at most a constant on events determined by up to three quarters of the letters. Indeed a sum of $n$ such letters has maximal atom $O(1/\sqrt n)$ and mass at its mean asymptotic to $1/\sqrt{2\pi n\operatorname{Var}(z_0)}$, using variance before conditioning. For completeness, the centered characteristic function has modulus strictly below one on $[-\pi,\pi]$ off zero and expansion $1-\operatorname{Var}(z_0)t^2/2+O(|t|^3)$. Fourier inversion gives the upper bound by domination by $e^{-cn t^2}$, and the asymptotic by rescaling $t$ by $1/\sqrt n$ and dominated convergence.

With a universal sufficiently small $c>0$,
$$
                          \mathbb E e^{cR^2/N}\le C.                         \tag{7}
$$
Indeed the uncentered $h$ can be taken to be partial sums of $z_i-1$ starting at zero. On the first half, before conditioning, the maximum absolute partial sum has tail $C e^{-c u^2/N}$ at height $u$ by the exponential martingale inequality for bounded independent increments. Explicitly apply the maximal inequality to the exponential of the sum or its negative, using the centered one-step bound $\mathbb E e^{t(z_i-1)}\le e^{Ct^2}$ and optimizing over $t$. Conditioning costs only a constant there. On the second half use reversed partial sums from the other end. This bounds the oscillation of $h$, proving (7).

Except on an event of probability $O(N^{-3})$, we have
$$
       R\le \sqrt N\log N,\qquad
                  \omega>N^{3/2}/(\log N)^2.                       \tag{8}
$$
For the second assertion take $k=\lceil\log N\rceil$ disjoint intervals of length $2l+1$, $l=\lfloor N/(8k)\rfloor$. On every one, with left endpoint $a$, small oscillation would require
$$
      |V_{a+2l}-2V_{a+l}+V_a|\le 2N^{3/2}/(\log N)^2.
$$
This difference equals $\sum_{j=1}^l(h_{a+l+j}-h_{a+j})$ and uses only the letters in that interval. The coefficient of $z_{a+i}-1$ is $i-1$ for $1\le i\le l+1$. Before conditioning, pair positions $i$ and $i+\lfloor l/2\rfloor$ for $1\le i\le\lfloor l/2\rfloor$. Reveal each pair except for the order when its two letters are zero and one in some order. With probability at least $1-C e^{-cl}$ at least $cl$ independent fair orders remain by binomial concentration. They have identical effect size $\lfloor l/2\rfloor$ on the tested difference. A sum of $s$ fair bits has largest atom $O(s^{-1/2})$ by the central binomial bound. Thus the probability for one test is at most
$$
             C\left(1+\frac{N^{3/2}}{l(\log N)^2}\right)l^{-1/2}
                             \le C(\log N)^{-1/2}.
$$
The $k$ tests are independent before conditioning, and conditioning their combined support costs only a constant. This gives the required bound. The first assertion of (8) follows from (7).

## 2. Residue bounds

We recall the Fourier calculation of [Kuang, §2](https://github.com/fykuang02/PC-8454/blob/v1/README.md). Let $A_N=[x^N]\,(1+x+x^2+x^3)^N$. At Fourier index $j$ write $q=N/\gcd(N,j)$ and $r=q/\gcd(q,2)$. Up to a constant phase the character sum over initial words is
$$
      [x^N]\,(1-(-x)^q)^{N/q}(1-(-x^2)^r)^{N/r}
$$
by factoring $(1+x)(1+x^2)$ and multiplying over roots of unity. For $q\ge3$ the modulus is at most $2^{N/q+N/r}\le2^N$. For $q=2$ combine the factors as $(1-x^4)^{N/2}(1+x^2)^{N/2}$ to get the same bound. Also $A_N\ge3^N/(2N+1)$ by keeping only letters $0,1,2$ and using symmetry and unimodality of their sum counts, preserved by convolution with three consecutive ones. Fourier inversion gives
$$
            \left|\Pr(M=j)-1/N\right|\le (2N+1)(2/3)^N .            \tag{9}
$$
In particular $\mathbb E[\mathbf1_{\{m>0\}}/m]\le C(\log N)/N$, with the integrand taken as zero at $m=0$.

## 3. Localizing the two tests

Reflection of the original word preserves the uniform law. We may count words with $0<M=m<N/2$ and multiply by two, using the orientation in [§1 of the deterministic argument](heights.md). Work for large $N$ on (8). Each high vertex is separated from every low vertex by cyclic distance at least
$$
        (\omega-2D)/R\ \ge\ N/(2(\log N)^3).
$$
Put $b=\lfloor N/(2000(\log N)^3)\rfloor$. Partition the ring into almost equal intervals of length at most $b$. There are at most $C(\log N)^{12}$ choices of the four intervals $A,B,C',D'$ containing respectively the four witnesses of [§4](heights.md). Fix one choice. The gaps between consecutive intervals are at least $100b$. Unwrap the ring with the cut in a spare gap. Choose the parities $\varepsilon,\varepsilon'$ of the two high vertices with these lifts. Define
$$
  L_A=\max_{i\in A,\ i\equiv\varepsilon\bmod 2} G_i(0),\qquad
  L_{C'}=\max_{i\in C',\ i\equiv\varepsilon'\bmod 2}G_i(0).
$$
By the maximizing property in [§4](heights.md) the two values are the peak values. For some divisor $T$ of $N$ we therefore need
$$
 \begin{split}
         L_{C'}-L_A &\equiv mT/N\pmod m,\qquad
                |L_{C'}-L_A|\le C_0 N(\log N)^2,\\
        |\min_B V-\min_{D'} V|&\le C_0 N(\log N)^2 .              \tag{10}
 \end{split}
$$
The first bound uses $G_i(0)=V_i+\rho i$ with $0<\rho<1/2$ and lifts in one period. The second uses only that both intervals contain low vertices. For any fixed residue with $m>0$, divisor and parities, the first test permits at most $C N(\log N)^2/m$ values for the difference and the second an interval of length $C N(\log N)^2$.

## 4. Varying two arcs independently

Choose a block of $3b$ letters just before and one just after $A$, both inside the gaps. Do the same for $B$, taking all four blocks disjoint and leaving at least two spare sites at each end between blocks and test intervals. The cut may be fixed in the gap between $C'$ and $D'$. For either pair of blocks let $i,j$ be the indices just before its respective starts. Form $b$ disjoint groups of four sites
$$
                    i+k,\ i+b+2k,\ j+k,\ j+b+2k
                               \qquad(1\le k\le b).
$$
Call the group active when the letters in order are either $(0,1,1,0)$ or $(1,0,0,1)$. Reveal all other letters and which groups are active, keeping the choices within active groups hidden. These choices are independent fair bits even under the sum condition, as both alternatives have the same total. They also have identical first moments, so $M,m$ are already fixed by the revealed information.

Switching from the first to the second alternative adds one to $h$ on $[i+k,i+b+2k)$ and subtracts one on $[j+k,j+b+2k)$ while keeping its mean fixed. Consequently $G$ and $V$ are raised by $b+k$ throughout the enclosed test interval and unchanged on the other three intervals, up to common offsets. Thus the first test of (10) uses only the hidden bits of the family around $A$, the second only those around $B$. Each family acts by a sum of independent fair bits with consecutive potential weights $b+1,\dots,2b$, retaining precisely the active groups.

Here is the bound on the largest atom of either sum, conditional on the revealed information. Except on a set of probability $C e^{-c b}$ it is at most
$$
                                  C b^{-3/2}.                     \tag{11}
$$
Indeed, for the set $U$ of active indices, Fourier inversion bounds every atom by
$$
 \frac1{2\pi}\int_{-\pi}^\pi
            \exp\left(-\tfrac12\sum_{k\in U}
                          \sin^2((b+k)t/2)\right)dt
$$
since $|\cos x|\le e^{-\sin^2 x/2}$. Before the total-sum conditioning the activations are independent with a common probability $p>0$. With exponentially small exception $|U|\ge pb/2$, giving a lower bound $c b^3 t^2$ on the sine-square sum for $|t|\le1/(2b)$.

For $1/(2b)\le |t|\le\pi$ the full sum over $k=1,\ldots,b$ is at least $c b$ uniformly. For $|t|\ge4\pi/b$ use the geometric sum of exponentials, bounded in modulus by $\pi/|t|$. On the remaining interval, writing $s=b|t|\in[1/2,4\pi]$, the average converges uniformly to $\int_1^2\sin^2(xs/2)\,dx$, which has positive minimum there. By the bounded independent sum inequality, the active sum is at least $c' b$ with failure probability $C e^{-c'' b}$ at each fixed $t$. Use a mesh of width at most $b^{-2}$ including the endpoints. The derivative of the sum has magnitude at most $C b^2$, so the bound holds with changed constants simultaneously throughout the interval, still except with exponentially small probability. Conditioning costs only a constant by §1 since the group letters use at most $3N/4$ sites. Integrating the two bounds proves (11).

## 5. Summation

On the good event of (11) in both families, conditional on the revealed information with $0<M=m<N/2$, (10) has probability at most
$$
      C\,\frac{N(\log N)^2}{m}\,b^{-3/2}
           \cdot N(\log N)^2\,b^{-3/2}.
$$
For the second test, the possible shifts are integral even if the offset of the difference of minima is fractional. No independence with the value of the residue or the events (8) is required. We bound (10) **without conditioning on (8)**. Averaging the displayed bound with (9) gives $C(\log N)^{14}/N^2$ for the fixed choice of intervals, parities and divisor, plus an exponentially small error. Summing over choices, and adding the exception in (8), proves (6) with logarithmic power $26$. This gives $O_\epsilon(N^{-2+\epsilon})$ for each $\epsilon>0$, since $\tau(N)=N^{o(1)}$. Indeed for fixed $s>0$ the multiplicity factor $e+1$ for a prime power $p^e$ is at most $p^{es}$ for all sufficiently large $p$, and the remaining finitely many primes cost bounded factors.
