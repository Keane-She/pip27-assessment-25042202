#include "dynamic_kth.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace {

constexpr std::size_t kBlockSize = 700;

struct Block {
    std::vector<int> values;
    std::vector<int> sorted;

    void rebuild() { sorted = values; std::sort(sorted.begin(), sorted.end()); }
};

}  // namespace

struct DynamicKth::Impl {
    explicit Impl(const std::vector<int>& initial) {
        for (std::size_t i = 0; i < initial.size(); i += kBlockSize) {
            Block b;
            b.values.assign(initial.begin() + i,
                            initial.begin() + std::min(i + kBlockSize, initial.size()));
            b.rebuild();
            blocks.push_back(std::move(b));
        }
    }

    std::vector<Block> blocks;

    void locate(std::size_t index, std::size_t& block, std::size_t& offset) const {
        for (std::size_t i = 0; i < blocks.size(); ++i) {
            if (index < blocks[i].values.size()) {
                block = i;
                offset = index;
                return;
            }
            index -= blocks[i].values.size();
        }
        block = blocks.size();
        offset = 0;
    }

    void splitIfNeeded(std::size_t b) {
        if (blocks[b].values.size() <= 2 * kBlockSize) return;
        Block right;
        auto& left_values = blocks[b].values;
        const std::size_t mid = left_values.size() / 2;
        right.values.assign(left_values.begin() + mid, left_values.end());
        left_values.erase(left_values.begin() + mid, left_values.end());
        blocks[b].rebuild();
        right.rebuild();
        blocks.insert(blocks.begin() + b + 1, std::move(right));
    }

    void mergeIfNeeded(std::size_t b) {
        if (blocks.empty()) return;
        if (blocks[b].values.empty()) {
            blocks.erase(blocks.begin() + b);
            return;
        }
        if (blocks[b].values.size() >= kBlockSize / 2) return;
        if (b + 1 >= blocks.size()) return;
        if (blocks[b].values.size() + blocks[b + 1].values.size() > 2 * kBlockSize) return;
        auto& cur = blocks[b].values;
        const auto& nxt = blocks[b + 1].values;
        cur.insert(cur.end(), nxt.begin(), nxt.end());
        blocks.erase(blocks.begin() + b + 1);
        blocks[b].rebuild();
    }

    // Count elements >= value inside the position range [left, right].
    std::size_t countAtLeast(std::size_t left, std::size_t right, int value) const {
        std::size_t b1, o1, b2, o2;
        locate(left, b1, o1);
        locate(right, b2, o2);
        std::size_t count = 0;

        if (b1 == b2) {
            const auto& v = blocks[b1].values;
            for (std::size_t i = o1; i <= o2 && i < v.size(); ++i) {
                if (v[i] >= value) ++count;
            }
            return count;
        }

        const auto& first = blocks[b1].values;
        for (std::size_t i = o1; i < first.size(); ++i) {
            if (first[i] >= value) ++count;
        }
        for (std::size_t b = b1 + 1; b < b2 && b < blocks.size(); ++b) {
            const auto& s = blocks[b].sorted;
            count += static_cast<std::size_t>(s.end() - std::lower_bound(s.begin(), s.end(), value));
        }
        if (b2 < blocks.size()) {
            const auto& last = blocks[b2].values;
            for (std::size_t i = 0; i <= o2 && i < last.size(); ++i) {
                if (last[i] >= value) ++count;
            }
        }
        return count;
    }
};

DynamicKth::DynamicKth(const std::vector<int>& initial)
    : impl_(std::make_unique<Impl>(initial)) {}

DynamicKth::~DynamicKth() = default;

void DynamicKth::insert(std::size_t index, int value) {
    std::size_t b, off;
    impl_->locate(index, b, off);
    if (b >= impl_->blocks.size()) {
        Block nb;
        nb.values.push_back(value);
        nb.rebuild();
        impl_->blocks.push_back(std::move(nb));
        return;
    }
    auto& values = impl_->blocks[b].values;
    values.insert(values.begin() + static_cast<std::ptrdiff_t>(off), value);
    impl_->blocks[b].rebuild();
    impl_->splitIfNeeded(b);
}

void DynamicKth::erase(std::size_t index) {
    std::size_t b, off;
    impl_->locate(index, b, off);
    if (b >= impl_->blocks.size()) return;
    auto& values = impl_->blocks[b].values;
    values.erase(values.begin() + static_cast<std::ptrdiff_t>(off));
    impl_->blocks[b].rebuild();
    impl_->mergeIfNeeded(b);
}

void DynamicKth::update(std::size_t index, int value) {
    std::size_t b, off;
    impl_->locate(index, b, off);
    if (b >= impl_->blocks.size()) return;
    impl_->blocks[b].values[off] = value;
    impl_->blocks[b].rebuild();
}

int DynamicKth::kthLargest(std::size_t left, std::size_t right, std::size_t k) const {
    int low = -1000000000;
    int high = 1000000000;
    while (low < high) {
        const int mid = low + (high - low + 1) / 2;
        if (impl_->countAtLeast(left, right, mid) >= k) {
            low = mid;
        } else {
            high = mid - 1;
        }
    }
    return low;
}
