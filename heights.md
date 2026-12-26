# Why a period drop requires four alternating near-extrema

Take $N\ge3$ and an arbitrary initial word $z$ with letters $0,1,2,3$ and sum $N$. Use indices in $\mathbb Z$ and periodic extension throughout. Define a periodic integer lift $h$ up to an additive constant by
$$
                h_i-h_{i-1}=z_i-1,\qquad
                  \bar h=N^{-1}\sum_{i=0}^{N-1}h_i .
$$
Define the **centered primitive** $V$ and the scale $R$ by
$$
                 V_i-V_{i-1}=h_i-\bar h,\qquad
                 R=1+\max_i |h_i-\bar h|.                          \tag{1}
$$
This primitive is periodic. Its offset is arbitrary. Write
$$
    M=-\sum_{i=0}^{N-1} i(z_i-1)\pmod N,\quad 0\le M<N,\qquad
                     m=\min(M,N-M).
$$
Call a vertex high if $V_i\ge\max V-D$ and low if $V_i\le\min V+D$, where
$$
                         D=N+10R^2.                                \tag{2}
$$

We prove a necessary condition on the **initial word** for the least eventual period to satisfy $2<T<N$. We will find high and low vertices in alternating order. Moreover two high vertices must have primitive heights satisfying an exact congruence, and these heights are selected by maximization over nearby sites. The proof uses the rounded averaging dynamics of two complementary fields.

## 1. The periodic binary word

We include the argument from [Kuang, §1](https://github.com/fykuang02/PC-8454/blob/v1/README.md) to specify all assumptions. Summation gives $N\bar h\equiv M\pmod N$. Shift $h$ by an integer to make its mean closest to zero. If the mean is negative use $\widetilde h_i=-h_{-i}$, reflecting the original word since $\widetilde z_i=z_{1-i}$. This commutes with the dynamics on words and simply reflects the centered primitive, $\widetilde V_i=V_{-i-1}$ up to a constant. We may thus take $\bar h=m/N=:\rho$.

The firing bit is $f_i=\mathbf1_{\{h_i>h_{i-1}\}}$ and the update is
$$
                   h'_i=h_i-f_i+f_{i+1}.
$$
The differences give exactly the simultaneous sandpile update. The sum of $h$ is fixed, so the period is unchanged. Heights of the sandpile remain in $\{0,1,2,3\}$. In the lift,
$$
            \sum (h'_i)^2-\sum h_i^2
               =-2\sum f_i(h_i-h_{i-1})+\sum(f_i-f_{i+1})^2\le0 .
$$
The last sum is twice the number of cyclic runs of ones in $f$, and all ones is impossible. On a periodic orbit all rises must be isolated and of size one. Thus each step just swaps disjoint adjacent entries $(a,a+1)$.

The periodically visited lift has range at most one. Otherwise every maximum moves only to the left or stays, and every minimum moves only to the right or stays. No maximum can pass a minimum. Track one minimum on the line and the finitely many maxima initially lifted to its right within one period. None can travel left without bound. Yet at every step the first entry of a run of maxima moves left, a contradiction.

Thus eventually $h$ is binary with $m$ ones (identically zero if $m=0$). Each swaps to the left if there is a hole there. For $m>0$ the numbers of holes ahead of the ones in cyclic order update, with a choice of indexing, by
$$
                 g_i'=(g_i-1)_++\mathbf1_{\{g_{i-1}>0\}} .
$$
Every zero in the new list is the successor of a zero in the old list. The number of zeros is constant on a periodic orbit, even with possible cyclic relabeling. So each zero moves forward by one, and cannot encounter an entry of at least two immediately ahead. But such an entry persists until an encounter. With at least as many holes as ones this rules out zeros. The binary word therefore has isolated ones and translates left by one at every step. Its least spatial period is $T$ and divides $N$.

## 2. Two rounded averages

We now follow information **through the transient**. Choose integer $G_i(0)$ with differences $G_i(0)-G_{i-1}(0)=h_i(0)$ and hence
$G_i(0)=V_i+\rho i$ with a choice of offset. Extend the lift to all times by
$$
               G_i(t+1)=G_i(t)+f_{i+1}(t).
$$
This realizes the previous update for the differences. Because the second difference of $G$ is $z_{i+1}-1\in\{-1,0,1,2\}$, this is exactly
$$
         G_i(t+1)=\left\lceil
               \frac{G_{i-1}(t)+G_{i+1}(t)}2\right\rceil.            \tag{3}
$$
A second field
$$
              H_i(t)=\lfloor(t+i)/2\rfloor-G_i(t)
$$
obeys the **same** recurrence. Indeed the two neighboring floor terms at time $t$ sum to twice the new floor term minus one.

For every $i,t$ we have
$$
         G_i(t)\ge G_i(0),\qquad H_i(t)\ge H_i(0)-10R^2 .          \tag{4}
$$
The first bound is immediate from the firing rule. For the second, the initial $H$ has adjacent differences bounded by $R+1$. For any chosen $i$ the integer parabola
$$
                 P_{i+k}=H_i(0)-\lfloor10R^2\rfloor-k(k-1)/2,\qquad k\in\mathbb Z
$$
lies below the initial $H$ everywhere. Indeed $\sup_k((R+1)|k|-k(k-1)/2)\le(R+3/2)^2/2<\lfloor10R^2\rfloor$ for $R\ge1$. Its second difference is $-1$, so it is fixed by (3). Monotone comparison on the line proves (4).

## 3. Tracking switches

Fix one space-time parity, say $i+t$ even. On the sites of this parity at time $t$ set
$$
             w_i=G_i-G_{i-2}=h_i+h_{i-1},\qquad
                         s_i=\mathbf1_{\{w_i>0\}} .
$$
The analogous difference for $H$ is $1-w_i$, so its positive-difference bit is $1-s_i$. A peak at $i$ is a switch $s_i=1,s_{i+2}=0$. A valley is the opposite switch, hence a peak for $H$. Work on the line, using spatial period $N$ of the bits on this parity when $N$ is even and $2N$ when $N$ is odd.

Every peak one step later has a unique ancestor by the following rule. For a new peak at $i+1$, take the old site $i$ if $s_{i+2}=0$ and $i+2$ otherwise. To verify that this is a peak, (3) gives
$$
               w'_{i+1}=\lfloor w_i/2\rfloor+\lceil w_{i+2}/2\rceil .
$$
If the old two bits coincide the new bit has this same value. Thus when $s_{i+2}=0$ the new one at $i+1$ requires $s_i=1$. When $s_{i+2}=1$ the new zero at $i+3$ requires $s_{i+4}=0$. The old peak value is $\max(G_i,G_{i+2})$, at least the new peak value. Apply the same rule to the complementary bits for valleys, using the $H$ values.

These assignments preserve strict spatial order, including across periods. They move each position by one, and switches two sites apart are of opposite types and cannot be assigned the same old switch. The rules commute with translation by the spatial period of the parity list. Hence one may follow all surviving switches back to distinct, alternately typed switches in their original order.

Take $t_0$ after which the binary translation of §1 holds. From then on $w_i\in\{0,1\}$ and $w'_{i+1}=w_{i+2}$. The ancestor rule tracks **leftward** motion by one in forward time for both kinds of switch. Follow the switches at time $2t_0+N$ back to time zero. In forward time each resulting trajectory moved left at least $N$ in net displacement, since the first $t_0$ steps could move it right at most $t_0$. Thus every such trajectory from $i$ visits each integer $j\in[i-N,i]$.

Along a peak trajectory the value of $G$ cannot increase. By (4) at the visit to $j$ this implies $G_i(0)\ge G_j(0)$. Thus $V_i\ge\max V-\rho N$. For a valley use $H_i(0)\ge H_j(0)-10R^2$ and $H_j(0)=-V_j+(1/2-\rho)j+\varepsilon_j$, $-1/2\le\varepsilon_j\le0$. This gives $V_i\le\min V+N+10R^2$. The alternating ancestors are therefore high and low as in (2).

## 4. The extra constraint from a repeated block

Take **both** space-time parities and call the ancestors at time zero of all switches at time $2t_0+N$ the surviving peaks and valleys. These sets on the line are periodic with period $N$ since translating by $N$ preserves the difference bits and the ancestor rules, interchanging the two parity lists when $N$ is odd.

Suppose $2<T<N$. We have $0<m<N/2$ by §1, since at $m=N/2$ the word is alternating. Each final parity list has both bit values. Indeed each one of the isolated binary ones contributes a disjoint pair of occupied sites to $w$, one of each parity, with $2m<N$ in a spatial period. When $N$ is odd take two spatial periods to count on each parity.

**Exact transmission of peak values.** On either parity consider a surviving peak and the two neighboring surviving valleys on that list. Track this triple in forward time. At each step the peak value cannot increase by §3. Yet the maximum of $G$ on the interval between the two valleys, restricted to this parity, cannot decrease. To see this, both endpoints are local minima, and the left endpoint is strictly below the next value. The right endpoint is at most the preceding value. An interior maximizer $i$ exists, since the tracked peak lies strictly between the endpoints. Both $i-1$ and $i+1$ lie in the new closed interval on the next parity. One has new value at least $G_i(t)$, since $G_i(t+2)\ge G_i(t)$ and (3) rounds the average of these two integer values upward. This proves the assertion. At the final time only one peak lies between the two valleys and it attains the interval maximum. The two opposite monotonicities imply

* the tracked peak's value is constant throughout its trajectory,
* its starting value is the maximum of $G(0)$ between the neighboring surviving valleys on its parity list.

At a peak $i$ at time zero at least one of the two neighboring sites $i\pm1$ has the **same initial value of $G$**. In fact $h_i+h_{i-1}>0$ implies $h_i\ge0$, and $h_{i+1}+h_{i+2}\le0$ implies $h_{i+1}\le0$, since the increments of $h$ are at least $-1$. The same lower bound on $h_{i+1}-h_i$ forces $h_i=0$ or $h_{i+1}=0$.

**Two separated high vertices.** Take any final peak and the peak $T$ sites farther right, using both parity lists as necessary. The final $h$ has spatial period $T$, so the values of $G$ there differ by $\rho T=mT/N$, an integer strictly between zero and $m$. Let their ancestors be $a,c$ in this order of labeling. Exact transmission yields
$$
               G_c(0)-G_a(0)\equiv mT/N\pmod m .                   \tag{5}
$$
This holds with any lifts of $a,c$ since $G_{i+N}=G_i+m$. In particular they are distinct modulo $N$.

Each of the two arcs separating these vertices on the ring must contain a surviving valley. Otherwise take lifts joined by a valley-free interval. If the lifts have the same parity they are both maximizers between the same two neighboring surviving valleys on that list. If the parities differ, the two immediate neighbors of either peak belong to the closed interval between the other peak's neighboring surviving valleys on the other list. Indeed the arc has no surviving valley and the peaks are distinct from all valleys. The equal-value neighbor and the maximizing property give each value at most the other. In both cases equality contradicts (5).

Thus there are four distinct, cyclically ordered vertices $a,b,c,d$, respectively high, low, high, low, with (5). Furthermore on any interval around $a$ containing no low vertex, $G_a(0)$ is the maximum of $G(0)$ on its parity, and likewise at $c$. These statements use the orientation chosen in §1. The proof includes odd sizes, and also the case $T=N/2$ odd when a shift by $T$ interchanges parity lists.
