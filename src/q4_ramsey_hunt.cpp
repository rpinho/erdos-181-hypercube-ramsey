#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <string>
#include <thread>
#include <vector>

// Exact bitset Q_4 subgraph detector + circulant & SA Ramsey hunter for Erdős Problem #181: R(Q_4, Q_4)!
// Q_4 has 16 vertices {0..15} indexed by 4-bit masks; edge iff popcount(x ^ y) == 1.

// Returns true iff graph `adj` (on N <= 64 vertices) contains a copy of Q_4 passing through vertex `v0`.
static bool has_Q4_through(int N, const uint64_t adj[64], int v0) {
    uint64_t N0 = adj[v0];
    int deg = __builtin_popcountll(N0);
    if (deg < 4) return false;
    int nbr[64], nn = 0;
    uint64_t m = N0;
    while (m) { nbr[nn++] = __builtin_ctzll(m); m &= m - 1; }

    uint64_t bit0 = 1ULL << v0;
    // Choose 4 distinct neighbors a < b < c < d of v0
    for (int ia = 0; ia < nn; ++ia) {
        int a = nbr[ia];
        uint64_t Na = adj[a] & ~bit0;
        for (int ib = ia + 1; ib < nn; ++ib) {
            int b = nbr[ib];
            uint64_t Cab = Na & adj[b];
            if (!Cab) continue;
            uint64_t Nb = adj[b] & ~bit0;
            for (int ic = ib + 1; ic < nn; ++ic) {
                int c = nbr[ic];
                uint64_t Cac = Na & adj[c];
                if (!Cac) continue;
                uint64_t Cbc = Nb & adj[c];
                if (!Cbc) continue;
                uint64_t Nc = adj[c] & ~bit0;
                for (int id = ic + 1; id < nn; ++id) {
                    int d = nbr[id];
                    uint64_t Cad = Na & adj[d];
                    if (!Cad) continue;
                    uint64_t Cbd = Nb & adj[d];
                    if (!Cbd) continue;
                    uint64_t Ccd = Nc & adj[d];
                    if (!Ccd) continue;

                    uint64_t used1 = bit0 | (1ULL << a) | (1ULL << b) | (1ULL << c) | (1ULL << d);
                    uint64_t m_ab = Cab & ~used1;
                    uint64_t m_ac = Cac & ~used1;
                    uint64_t m_ad = Cad & ~used1;
                    uint64_t m_bc = Cbc & ~used1;
                    uint64_t m_bd = Cbd & ~used1;
                    uint64_t m_cd = Ccd & ~used1;
                    if (!m_ab || !m_ac || !m_ad || !m_bc || !m_bd || !m_cd) continue;

                    // Assign layer-2 vertices: ab, ac, bc -> check abc; then ad, bd, cd -> check abd, acd, bcd -> abcd!
                    uint64_t mab = m_ab;
                    while (mab) {
                        int ab = __builtin_ctzll(mab); mab &= mab - 1;
                        uint64_t u_ab = used1 | (1ULL << ab);
                        uint64_t mac = m_ac & ~u_ab;
                        while (mac) {
                            int ac = __builtin_ctzll(mac); mac &= mac - 1;
                            uint64_t Nab_ac = adj[ab] & adj[ac];
                            if (!Nab_ac) continue;
                            uint64_t u_ac = u_ab | (1ULL << ac);
                            uint64_t mbc = m_bc & ~u_ac;
                            while (mbc) {
                                int bc = __builtin_ctzll(mbc); mbc &= mbc - 1;
                                uint64_t u_bc = u_ac | (1ULL << bc);
                                uint64_t m_abc = Nab_ac & adj[bc] & ~u_bc;
                                if (!m_abc) continue;

                                uint64_t mad = m_ad & ~u_bc;
                                while (mad) {
                                    int ad = __builtin_ctzll(mad); mad &= mad - 1;
                                    uint64_t Nab_ad = adj[ab] & adj[ad];
                                    uint64_t Nac_ad = adj[ac] & adj[ad];
                                    if (!Nab_ad || !Nac_ad) continue;
                                    uint64_t u_ad = u_bc | (1ULL << ad);
                                    uint64_t mbd = m_bd & ~u_ad;
                                    while (mbd) {
                                        int bd = __builtin_ctzll(mbd); mbd &= mbd - 1;
                                        uint64_t u_bd = u_ad | (1ULL << bd);
                                        uint64_t m_abd = Nab_ad & adj[bd] & ~u_bd;
                                        if (!m_abd) continue;
                                        uint64_t mcd = m_cd & ~u_bd;
                                        while (mcd) {
                                            int cd = __builtin_ctzll(mcd); mcd &= mcd - 1;
                                            uint64_t u_cd = u_bd | (1ULL << cd);
                                            uint64_t m_acd = Nac_ad & adj[cd] & ~u_cd;
                                            if (!m_acd) continue;
                                            uint64_t m_bcd = adj[bc] & adj[bd] & adj[cd] & ~u_cd;
                                            if (!m_bcd) continue;

                                            // Now pick distinct abc, abd, acd, bcd and check abcd!
                                            uint64_t ma3 = m_abc & ~u_cd;
                                            while (ma3) {
                                                int abc = __builtin_ctzll(ma3); ma3 &= ma3 - 1;
                                                uint64_t u3a = u_cd | (1ULL << abc);
                                                uint64_t mb3 = m_abd & ~u3a;
                                                while (mb3) {
                                                    int abd = __builtin_ctzll(mb3); mb3 &= mb3 - 1;
                                                    uint64_t N3ab = adj[abc] & adj[abd];
                                                    if (!N3ab) continue;
                                                    uint64_t u3b = u3a | (1ULL << abd);
                                                    uint64_t mc3 = m_acd & ~u3b;
                                                    while (mc3) {
                                                        int acd = __builtin_ctzll(mc3); mc3 &= mc3 - 1;
                                                        uint64_t N3abc = N3ab & adj[acd];
                                                        if (!N3abc) continue;
                                                        uint64_t u3c = u3b | (1ULL << acd);
                                                        uint64_t md3 = m_bcd & ~u3c;
                                                        while (md3) {
                                                            int bcd = __builtin_ctzll(md3); md3 &= md3 - 1;
                                                            uint64_t u3d = u3c | (1ULL << bcd);
                                                            if (N3abc & adj[bcd] & ~u3d) return true;
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    (void)N;
    return false;
}

static bool is_Q4_free_circulant(int N, uint64_t smask) {
    uint64_t adj[64] = {};
    uint64_t full = (N == 64) ? ~0ULL : ((1ULL << N) - 1ULL);
    for (int v = 0; v < N; ++v) {
        adj[v] = ((smask << v) | (smask >> (N - v))) & full;
    }
    // By vertex-transitivity, G has a Q_4 iff G has a Q_4 through vertex 0!
    return !has_Q4_through(N, adj, 0);
}

int main() {
    // 1. Sanity check: Q_4 itself (16 vertices) MUST have has_Q4_through == true!
    {
        uint64_t q4[64] = {};
        for (int i = 0; i < 16; ++i)
            for (int b = 0; b < 4; ++b)
                q4[i] |= (1ULL << (i ^ (1 << b)));
        std::printf("Sanity Q_4 itself: has_Q4=%d (expected 1)\n", (int)has_Q4_through(16, q4, 0));
        // Delete 1 edge from Q_4: must be Q_4-free!
        q4[0] &= ~(1ULL << 1); q4[1] &= ~(1ULL << 0);
        std::printf("Sanity Q_4 - e: has_Q4=%d (expected 0)\n", (int)has_Q4_through(16, q4, 0));
    }

    // 2. Exhaustive / randomized search over ALL circulant 2-colorings of K_N for N = 23..35!
    // In a circulant 2-coloring of K_N, there are H = N/2 distances 1..H.
    // Red has subset S of {1..H}, Blue has complement {1..H}\S!
    // For N <= 35, H <= 17 => at most 2^{16} = 65,536 circulants (up to Red/Blue swap)!!
    for (int N = 23; N <= 35; ++N) {
        int H = N / 2;
        uint64_t full_d = (1ULL << N) - 1ULL;
        full_d &= ~1ULL; // remove 0

        // Parallelize over half of the 2^H bitmasks (fix distance 1 to Red!)
        uint64_t total = 1ULL << (H - 1);
        std::atomic<uint64_t> next_m{0};
        std::atomic<bool> found{false};
        uint64_t found_red = 0;

        auto work = [&]() {
            while (!found.load(std::memory_order_relaxed)) {
                uint64_t base = next_m.fetch_add(256);
                if (base >= total) break;
                uint64_t end = std::min(total, base + 256);
                for (uint64_t m = base; m < end && !found.load(std::memory_order_relaxed); ++m) {
                    uint64_t bits = (m << 1) | 1ULL; // bit 0 = dist 1
                    uint64_t red = 0;
                    for (int d = 1; d <= H; ++d) {
                        if ((bits >> (d - 1)) & 1ULL) {
                            red |= (1ULL << d) | (1ULL << (N - d));
                        }
                    }
                    uint64_t blue = full_d ^ red;
                    int rdeg = __builtin_popcountll(red);
                    int bdeg = __builtin_popcountll(blue);
                    // Heuristic filter: balanced degrees are most likely to avoid Q_4
                    if (std::abs(rdeg - bdeg) > 6) continue;
                    if (is_Q4_free_circulant(N, red) && is_Q4_free_circulant(N, blue)) {
                        if (!found.exchange(true)) {
                            found_red = red;
                        }
                        return;
                    }
                }
            }
        };

        std::vector<std::thread> ts;
        for (int t = 0; t < 16; ++t) ts.emplace_back(work);
        for (auto& t : ts) t.join();

        if (found.load()) {
            std::printf("*** BOOM!! CIRCULANT Q_4-FREE 2-COLORING OF K_%d FOUND => R(Q_4, Q_4) >= %d!! ***\n",
                        N, N + 1);
            std::printf("    Red distances (deg=%d):", __builtin_popcountll(found_red));
            for (int d = 1; d <= H; ++d) if ((found_red >> d) & 1ULL) std::printf(" %d", d);
            std::printf("\n");
            // Save witness!
            char fn[64];
            std::snprintf(fn, sizeof(fn), "q4_circ_N%d.txt", N);
            std::ofstream out(fn);
            out << "# Circulant 2-coloring of K_" << N << " with NO monochromatic Q_4 => R(Q_4, Q_4) >= " << (N + 1) << "\n";
            out << N << "\n";
            uint64_t full = (1ULL << N) - 1ULL;
            for (int i = 0; i < N; ++i) {
                uint64_t row = ((found_red << i) | (found_red >> (N - i))) & full;
                for (int j = 0; j < N; ++j) out << ((row >> j) & 1ULL);
                out << "\n";
            }
        } else {
            std::printf("N=%d: no balanced circulant Q_4-free 2-coloring found.\n", N);
        }
        std::fflush(stdout);
    }
    return 0;
}
