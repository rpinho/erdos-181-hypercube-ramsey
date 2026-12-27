# Erdős Problem #181: Explicit Lower Bound $R(Q_4, Q_4) \ge 26$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25678360.svg)](https://doi.org/10.5281/zenodo.25678360)

![Erdos #181 Social Preview](assets/social_preview.png)

## Headline Result

We establish the constructive lower bound

$$R(Q_4, Q_4) \ge 26$$

for the diagonal Ramsey number of the 4-dimensional hypercube graph $Q_4$ (16 vertices, 32 edges, 4-regular bipartite), improving by **+3** over the classical Burr-Erdős / Chvátal-Harary bipartite lower bound $3 \cdot 2^{n-1} - 1 = 23$ ($K_{15} \sqcup K_7$ in Red, $K_{15,7}$ in Blue).

This addresses the finite case $n = 4$ of **Erdős Problem #181** ([erdosproblems.com/181](https://www.erdosproblems.com/181), Burr and Erdős 1975), where Radziszowski's Dynamic Survey *Small Ramsey Numbers* (DS1, Revision #18, April 2026) lists $R(Q_3, Q_3) = 13$ (Lidický and Pfender) and no nontrivial lower bound for $Q_4$.

## Explicit Witnesses on $K_{25}$

1. **Primary Self-Complementary Circulant ($C_5[C_5]$):**
   Color the edges of $K_{25}$ on $\mathbb{Z}_{25}$ by assigning Red to the 12-regular circulant
   $$G_{25} = \mathrm{Cay}\!\left(\mathbb{Z}_{25},\ \{\pm 1, \pm 4, \pm 6, \pm 9, \pm 10, \pm 11\}\right)$$
   and Blue to its complement $\mathrm{Cay}(\mathbb{Z}_{25}, \{\pm 2, \pm 3, \pm 5, \pm 7, \pm 8, \pm 12\})$.
   - **Self-complementarity:** Multiplication by $2 \pmod{25}$ ($\phi(x) = 2x \bmod 25$) is an explicit graph isomorphism mapping Red $\leftrightarrow$ Blue.
   - **Lexicographic structure:** Grouping vertices by residue class modulo 5 shows $G_{25} \cong C_5[C_5]$ (five 5-vertex blobs arranged in a 5-cycle, with a $C_5$ inside each blob).
   - **Ramsey property:** Exhaustive subgraph search confirms **0 copies of $Q_4$** in Red, and by $\phi$ **0 copies of $Q_4$** in Blue.

2. **Maximal Blow-Up Strengthening ($C_5[K_5]$ vs $C_5[\overline{K_5}]$):**
   Even the denser 14-regular lexicographic product $C_5[K_5]$ (25 vertices, 175 edges) contains **0 copies of $Q_4$**. Since its complement $C_5[\overline{K_5}]$ (10-regular, 125 edges) is isomorphic to a spanning subgraph of $C_5[K_5]$ via the blob relabeling $b \mapsto 2b \bmod 5$, **every** 2-coloring of $K_{25}$ formed by placing arbitrary internal 5-vertex colorings inside the five blobs of $C_5$ avoids monochromatic $Q_4$.

## Sharpness and Structural Contrast

| Graph ($N$ vertices) | Regularity / Edges | Self-Complementary? | Contains $Q_4$? |
|---|---:|---:|---:|
| Classical $K_{15} \sqcup K_7$ vs $K_{15,7}$ ($N = 22$) | Irregular | No | No (proves $\ge 23$) |
| **$G_{25} = C_5[C_5]$ ($N = 25$)** | **12-reg / 150 Red, 150 Blue** | **Yes ($\phi(x)=2x \bmod 25$)** | **No (proves $\ge 26$)** |
| **$C_5[K_5]$ vs $C_5[\overline{K_5}]$ ($N = 25$)** | **14-reg / 175 Red, 125 Blue** | No | **No (proves $\ge 26$)** |
| Paley graph $P_{25}$ on $\mathbb{F}_{25}$ ($N = 25$) | 12-reg / 150 Red, 150 Blue | Yes | **Yes** (explicit 16-vertex copy verified) |
| $C_5[\overline{K}]$ with blob sizes $(6,5,5,5,5)$ ($N = 26$) | 10-11 / 135 edges | No | **Yes** (Hamming weight mod 5: layers $1,4,6,4,1$) |

Two structural points stand out:
- **Paley $P_{25}$ fails:** Even though the strongly regular Paley graph $P_{25}$ on $\mathbb{F}_{25}$ has the exact same order (25), regularity (12), and self-complementarity as $G_{25}$, it contains copies of $Q_4$.
- **Exact blob-size sharpness:** Increasing even a single blob of $C_5[\overline{K_5}]$ from 5 to 6 ($N = 26$) immediately admits $Q_4$ via the Hamming-weight-mod-5 homomorphism, whose layer sizes $\binom{4}{0}, \binom{4}{1}, \binom{4}{2}, \binom{4}{3}, \binom{4}{4} = (1, 4, 6, 4, 1)$ require a single blob of size 6.

## Independent Verification

Run the standalone zero-shared-code Python verifier (zero `assert` statements; safe under `-O`):

```bash
python3 -O VERIFY.py
```

The verifier independently constructs $G_{25}$, checks `data/witness_c5_c5_n25.json` bit-for-bit, verifies vertex-transitivity and the self-complementary isomorphism $\phi(x) = 2x \bmod 25$, exhaustively rules out any (not necessarily induced) $Q_4$ subgraph in both $G_{25}$ and $C_5[K_5]$, and verifies explicit 16-vertex $Q_4$ embeddings in $Q_4$, Paley $P_{25}$, and $C_5[\overline{K}_{(6,5,5,5,5)}]$.

## Repository Layout

- `VERIFY.py`: Standalone zero-shared-code pure-Python verifier (`ast.Assert == 0`).
- `data/witness_c5_c5_n25.json`: Full 25x25 adjacency matrix and algebraic metadata for $G_{25}$.
- `src/q4_ramsey_hunt.cpp`: C++20 bitset search program (`clang++ -O3 -std=c++20 -Wall -Wextra -Werror -march=native -pthread`).
- `assets/social_preview.png`: 1280x640 summary banner.
- `LICENSE`: CC-BY-4.0.

## Citation and AI Disclosure

Author: Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599)).
AI assistance (LLM-guided C++20 search design and independent verification scripting) was used during discovery and packaging; the core theorem $R(Q_4, Q_4) \ge 26$ and all witness checks are exhaustively verified by deterministic code (`VERIFY.py`) and independently refereed.
