# Queries

The released files answer no queries. Each one is decoded sequentially, and none stores subtree counts or skip pointers. This page says what a query layer would do and what it would cost. That layer is not built.

## Why it is not built

With the count of Carmichael numbers (CNs) in the subtree of each node, a prime wavelet tree is an indexable dictionary in path order (Gupta, Hon, Shah and Vitter, *Theoretical Computer Science* 387, 2007). It answers select(i), member(n) and prank(n). Path order is not numeric order. So select(i) is not the i-th smallest CN, and prank(n) is not the number of CNs up to n. Nobody in number theory asks for the i-th CN in path order.

The d<sub>min</sub> and d\* trees are far from numeric order. Their paths spell a divisor of n, either d<sub>min</sub>(n) or the d\* divisor, not n itself. The full tree spells every prime of n, but in rank order, so it is not in numeric order either. Its path needs only the factors of n. And membership needs no file at all.

## Membership needs no file

The table holds every CN below 10<sup>24</sup>. So n is in the table exactly when n < 10<sup>24</sup>, n is composite, and Algorithm 1 of Shallue and Webster accepts n ([arXiv:2506.09903](https://arxiv.org/abs/2506.09903), Section 3). Algorithm 1 is always correct. It runs in polynomial time under the extended Riemann hypothesis. With random bases it runs in zero-error randomized polynomial time, unconditionally.

Our code uses Algorithm 1 only to factor CNs that are already known ([src/cnfactor.hpp](../src/cnfactor.hpp)). It factors a CN in 6.5 µs on one thread ([log](../cells/000-n-vbyte/runs/time3_cn_n_r1.txt)). It has no membership test. Non-members were not timed.

## Path order

A tree lists its CNs in pre-order. A node comes before its children, and the children come in ascending rank. This order is path order. The rank of a prime is its place in the file's rank table, most frequent prime first.

## The three queries

- **select(i).** Start at the root. If the node holds a CN and i = 1, return it. Otherwise skip the node's own CN and the counts of the earlier children, and enter the child that holds the i-th CN. At the end, n = d (d<sup>-1</sup> mod λ(d)) for the divisor d spelled by the path. No factoring is needed.
- **prank(n).** Find the path of n and walk it. Add the counts of the children passed over. member(n) is the same walk.
- **Finding the path of n.** Factor n with Algorithm 1. On the d<sub>min</sub> tree, search the divisors of n for d<sub>min</sub>(n). The build does this in about 31 µs per CN, with the factors known (the d<sub>min</sub> extraction of cell 100 in [results/cells.tsv](../results/cells.tsv) takes 9,477 s on one thread). On the d\* tree the stored divisor is a heuristic choice, so it cannot be computed from n. Try in turn each divisor d of n with n = d (d<sup>-1</sup> mod λ(d)). Exactly one of them ends at a node that holds a CN. How many such divisors a CN has was not measured.
- **One step.** Each step is a binary search among a node's children by prime rank. The root has 778,338 children in the d<sub>min</sub> tree and 780,676 in the d\* tree. The trees are at most 12 and 11 levels deep. The rank table already in each file maps a prime to its rank (7,037,363 and 6,993,373 primes).

The costs below are for the d<sub>min</sub> and d\* trees. The full tree was not measured.

## Space

The subtree counts cost 1.0752 bits per CN on the d<sub>min</sub> tree. That is 41,434,407 bytes, +6.85% on its file. On the d\* tree they cost 1.1157 bits per CN. That is 42,993,531 bytes, +7.30% on its file.

These are code lengths. They were measured by walking the d<sub>min</sub> and d\* tree files. At each node the code covers the sizes of all children but the last, which follows from the parent. Each size is a length symbol, coded at the entropy of its depth, plus the bits below its leading one. The measuring tool is not part of this release. Its logs are in [results/runs/querycost/](../results/runs/querycost/). Each log names the file it walked by its working name. Its SHA-256 matches the file's in [results/cells.tsv](../results/cells.tsv).

Not priced: pointers to skip a subtree, the in-memory child arrays and the model tables of the size code. Not measured: the time of any query.

## Why the files are sequential

One pre-order walk codes each tree ([docs/PWT2_FORMAT.md](PWT2_FORMAT.md), section 5). Its symbols sit in rANS blocks of 2<sup>20</sup> symbols, and its raw bits form one stream. No walk position and no raw-bit offset is stored at a block boundary. So a reader can only start at the root. A full decode takes 129.2 s for the d<sub>min</sub> tree and 127.4 s for the d\* tree, on one thread ([results/cells.tsv](../results/cells.tsv)).
