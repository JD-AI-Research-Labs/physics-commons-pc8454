# Almost every critical sandpile on the cycle has period equal to the ring size

**Proposed solution to [Physics Commons PC-8454](https://openrsi.foundation/openrsi-physics/commons/p/PC-008454/).** On a ring of $N\ge3$ vertices choose $z$ uniformly from the words in $\{0,1,2,3\}^N$ of sum $N$. In each parallel update, every site holding at least two grains sends one grain to each neighbor. Let $T$ be the least period of the orbit eventually entered, including initial words with arbitrarily long transients in the count.

For every $\epsilon>0$ and all sizes tending to infinity,
$$
                \boxed{\Pr(T<N)=\frac{1+\mathbf1_{\{2\mid N\}}}{N}
                              +O_\epsilon(N^{-2+\epsilon}).}
$$
Thus $\Pr(T=N)\to1$. To leading order the exceptions consist entirely of the fixed-point basin and, for even $N$, the alternating basin. In particular with $A_N=[x^N]\,(1+x+x^2+x^3)^N$ the combined basin size for proper periods is asymptotic to $(1+\mathbf1_{\{2\mid N\}})A_N/N$. The same result holds for sum $2N$ by replacing every site value by $3-z_i$, which exchanges the firing and nonfiring bits and commutes with the update.

## Proof

[Dall'Asta](https://arxiv.org/pdf/cond-mat/0601267#page=4) distinguishes periodic configurations from their basins in the discussion of Fig. 3. The conserved residue used below is an instance of the modular linear toppling invariants of [Casartelli, Dall'Asta, Vezzani and Vivo, §3 and Appendix B](https://arxiv.org/pdf/cond-mat/0502208#page=3), since $i\mapsto-i$ on the ring is harmonic modulo $N$. [Feng-Yuan Kuang's earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6443) and [versioned proof](https://github.com/fykuang02/PC-8454/blob/v1/README.md) use the residue to identify the limiting active fraction for each word, the fixed and alternating basins, and a divisor of $T$. That divisor yields the full-period limit for primes and some other sequences. We use Kuang's description of the binary end state and residue calculation, rederived with attribution below.

1. [Following extrema through the transient](heights.md). Integrate $z_i-1$ twice around the ring, keeping the linear drift. The second primitive and a complementary field evolve by the same rounded averaging rule. Follow switches of the two-step differences backward from the eventual traveling word. Their ancestors preserve order on each parity. A surviving peak must pass every position within one ring length to its left, and the same is true of a surviving valley. This puts their starting points near the highest and lowest values of a single initial profile. Each surviving peak also retains its exact height. Thus a repeated block of least period $2<T<N$ requires four alternating near-extrema, with a specific congruence between the two peak values.
2. [Counting those starting profiles](counting.md). Two families of independent four-site choices vary two of the four arcs separately while preserving the total and the linear drift. Fourier inversion bounds the largest conditional atom of each weighted shift. The congruence of the peaks and the near-tie between the valleys then give $\Pr(2<T<N)\le C\tau(N)(\log N)^{26}/N^2$, with $\tau$ the divisor count.

By [heights, §1](heights.md) the only remaining exceptions are residue zero, giving period one, and residue $N/2$ when integral, giving period two. Each has probability $1/N+O(N(2/3)^N)$ by [counting, §2](counting.md). This proves the displayed formula without a number-theoretic restriction on $N$.

## Reproduction and credits

The problem uses expert review. The proof is independent of computation. Run `python3 -IB -W error verify.py` with standard Python 3 for [the finite checks](check.txt). The program enumerates the initial words through $N=10$, follows the lifted trajectories on one word per rotation class and runs larger stress cases. See [the work and audit record](log.md) and [licenses](LICENSE.md).

Jacob Damböck initiated the project and authorized autonomous research and publication. OpenAI Codex (GPT-6, including collaborating agents) developed the new argument, wrote the materials and performed the checks. No independent human proof verification is claimed.
