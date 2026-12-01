# Helly numbers for pairwise optimal transport on trees

**English** · [简体中文](README.zh-CN.md)

Given a finite family of probability distributions on a tree with positive edge lengths, can a single joint coupling attain the Wasserstein distance $W_1$ for every pair? Let $h(\Delta)$ be the smallest positive test size that answers this question on every tree of maximum degree at most $\Delta$. Each tested subfamily can use its own coupling.

| Maximum degree bound $\Delta$ | $h(\Delta)$ |
| --- | --- |
| $0$, $1$, or $2$ | $1$ |
| $3$ | $3$ |
| $4$ | $6$ |
| $5$ or more | No finite test size |

The proof reduces feasibility to the stars around individual vertices. At most four leaves give a perfect graph, and each violated clique inequality already appears in a subfamily with one distribution for each relevant pair of leaves. On five leaves, two explicit constructions give arbitrarily large infeasible families whose proper subfamilies are all feasible. The appendix proves a finite test bound when a positive dilation margin is specified.

**Full proof** · [English](proofs/tree-transport.en.md) · [简体中文](proofs/tree-transport.zh.md)

An [offline bilingual HTML edition](tree-transport.html?raw=1) opens in English and has a 中文 button. Download the file and open it in a browser.
