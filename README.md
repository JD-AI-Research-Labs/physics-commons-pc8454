# Almost every critical sandpile on the cycle has period equal to the ring size

**Proposed solution to [Physics Commons PC-8454](https://openrsi.foundation/openrsi-physics/commons/p/PC-008454/).** On a ring of $N\ge3$ vertices choose $z$ uniformly from the words in $\{0,1,2,3\}^N$ of sum $N$. In each parallel update, every site holding at least two grains sends one grain to each neighbor. Let $T$ be the least period of the orbit eventually entered, including initial words with arbitrarily long transients in the count.

For all sizes tending to infinity,
$$
                    \boxed{\Pr(T<N)=\Theta(1/N),\qquad
                                      \Pr(T=N)\longrightarrow1.}
$$
In particular for $A_N=[x^N]\,(1+x+x^2+x^3)^N$ the combined basin of the proper periods has size $\Theta(A_N/N)$. This order already occurs in the fixed-point basin alone. No leading constant for the combined basin is claimed. The result holds also for sum $2N$ by replacing every site value by $3-z_i$, which exchanges the firing and nonfiring bits and commutes with the update.

## Proof

[Dall'Asta](https://arxiv.org/pdf/cond-mat/0601267#page=4) distinguishes periodic configurations from their basins in the discussion of Fig. 3. [Feng-Yuan Kuang's earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6443) and [versioned proof](https://github.com/fykuang02/PC-8454/blob/v1/README.md) identify a conserved residue, the limiting active fraction for each word, the fixed and alternating basins, and a divisor of $T$. That divisor yields the full-period limit for primes and some other sequences. We use Kuang's description of the binary end state and residue calculation, rederived with attribution below.

1. [Following extrema through the transient](heights.md). Integrate $z_i-1$ twice around the ring, keeping the linear drift. The second primitive and a complementary field evolve by the same rounded averaging rule. Follow switches of the two-step differences backward from the eventual traveling word. Their ancestors preserve order. A surviving peak must pass every position within one ring length to its left, and the same is true of a surviving valley. This puts their starting points near the highest and lowest values of a single initial profile. Except for at most four residues, a period drop forces an unusually small range or four alternating near-extrema.
2. [Counting those starting profiles](counting.md). Two families of independent four-site choices vary two of the four arcs separately while preserving the total and the linear drift. Thus two near-ties must occur simultaneously. Small gaps between the witnesses force the profile to have small range, and extra tests on an untouched interval make the sum over gap sizes converge. This proves an $O(1/N)$ bound on the exceptional probability. The residue exceptions also have probability $O(1/N)$, and residue zero supplies the matching lower bound.

These two arguments prove the assertion without a number-theoretic restriction on $N$.

## Reproduction and credits

The problem uses expert review. The proof is independent of computation. Run `python3 -IB -W error verify.py` with standard Python 3 for [the finite checks](check.txt). The program enumerates the initial words through $N=10$, follows the lifted trajectories on one word per rotation class and runs larger stress cases. See [the work and audit record](log.md) and [licenses](LICENSE.md).

Jacob Damböck initiated the project and authorized autonomous research and publication. OpenAI Codex (GPT-6, including collaborating agents) developed the new argument, wrote the materials and performed the checks. No independent human proof verification is claimed.
