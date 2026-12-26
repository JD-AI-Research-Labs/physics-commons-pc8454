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

We prove the following deterministic implication for the least eventual period $T$. If $T<N$ then at least one of the following holds.

* $m=0$, or $N$ is even and $m\in\{N/2-1,N/2\}$.
* $\max V-\min V\le2D$.
* There are four cyclically ordered **distinct** vertices that are respectively high, low, high, low.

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

## 4. Parity and repetitions

Assume now $0<m<N/2$, $T<N$ and $\max V-\min V>2D$. In the eventual binary word the support of $w$ consists of disjoint consecutive pairs, one at the position of each one of $h$ and the following position. In particular every parity list used below has both bit values.

If $N$ is odd, $T$ is odd and $N/T\ge3$. The list in steps of two over a spatial length $2N$ is a repeated word with at least three copies, since each $T$ steps in the list give displacement $2T$. Hence there are at least three peaks and three valleys over $2N$. Their ancestors are six or more alternately typed positions. If there were no four cyclically alternating distinct high and low vertices in one period of $V$, the two kinds of vertices would be contained in two disjoint cyclic intervals. Indeed the high and low sets are disjoint, and the list after deleting vertices of neither kind would have at most two switches. Over two consecutive periods any cyclically alternating selection would thus have size at most four, a contradiction.

If $N$ is even the parity list has length $N/2$ and $m$ ones. If $T$ is even it repeats at least twice, with block length $T/2$. If $T$ is odd the list repeats $N/(2T)$ times, with block length $T$. Whenever the repetition count is at least two, there are at least two peaks and two valleys in one spatial length $N$, giving the required four ancestors.

The remaining possibility is $T=N/2$ odd. Write $d=N/2$. In the length-$d$ parity list, consecutive physical sites modulo $d$ correspond to positions differing by $(d+1)/2$ modulo $d$, the inverse of two. Its $m$ occupied positions are therefore paired at cyclic distance $(d-1)/2$ by the isolated ones of the length-$d$ word of $h$. If there is only one run of ones in this list, then $m$ is even and a middle position of that run is at distance at most $m/2$ from all other positions in the run. Its partner forces $m\ge d-1$. This gives the stated exception. Otherwise two peaks and two valleys suffice as above.
