#include "dynamic_kth.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <iostream>
#include <random>
#include <vector>

int bruteKth(const std::vector<int>& a, std::size_t l, std::size_t r, std::size_t k) {
    std::vector<int> tmp(a.begin() + l, a.begin() + r + 1);
    std::sort(tmp.begin(), tmp.end(), std::greater<int>());
    return tmp[k - 1];
}

int main() {
    {
        DynamicKth seq({5, 1, 3});
        assert(seq.kthLargest(0, 2, 2) == 3);
        seq.insert(1, 4);
        assert(seq.kthLargest(1, 3, 2) == 3);
        std::cout << "case1 ok\n";
    }
    {
        DynamicKth seq({});
        seq.insert(0, 7);
        assert(seq.kthLargest(0, 0, 1) == 7);
        seq.erase(0);
        seq.insert(0, -2);
        assert(seq.kthLargest(0, 0, 1) == -2);
        std::cout << "case2 ok\n";
    }

    std::mt19937 rng(20271005);
    for (int iter = 0; iter < 300; ++iter) {
        std::vector<int> truth;
        for (int i = 0; i < 200; ++i) {
            truth.push_back(static_cast<int>(rng() % 10000));
        }
        DynamicKth seq(truth);
        for (int op = 0; op < 1000; ++op) {
            const int type = static_cast<int>(rng() % 4);
            if (truth.empty()) {
                const int val = static_cast<int>(rng() % 10000);
                seq.insert(0, val);
                truth.push_back(val);
                continue;
            }
            const std::size_t pos = rng() % truth.size();
            if (type == 0) {
                const int val = static_cast<int>(rng() % 10000);
                seq.insert(pos, val);
                truth.insert(truth.begin() + pos, val);
            } else if (type == 1) {
                seq.erase(pos);
                truth.erase(truth.begin() + pos);
            } else if (type == 2) {
                const int val = static_cast<int>(rng() % 10000);
                seq.update(pos, val);
                truth[pos] = val;
            } else {
                std::size_t l = rng() % truth.size();
                std::size_t r = l + rng() % (truth.size() - l);
                std::size_t k = 1 + rng() % (r - l + 1);
                const int expect = bruteKth(truth, l, r, k);
                const int got = seq.kthLargest(l, r, k);
                if (expect != got) {
                    std::cerr << "MISMATCH iter=" << iter << " op=" << op
                              << " l=" << l << " r=" << r << " k=" << k
                              << " expect=" << expect << " got=" << got << "\n";
                    return 1;
                }
            }
        }
    }
    std::cout << "random 300 x 1000 ops ok\n";
    return 0;
}
