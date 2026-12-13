#include "bipartite_matching.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <queue>
#include <tuple>
#include <vector>

namespace {

using i64 = std::int64_t;
constexpr i64 kInf = std::numeric_limits<i64>::max() / 4;

struct FlowEdge {
    int to;
    int rev;
    int cap;
    i64 cost;
};

class MinCostFlow {
public:
    explicit MinCostFlow(int n) : g(n) {}

    void addEdge(int u, int v, int cap, i64 cost) {
        FlowEdge forward{v, static_cast<int>(g[v].size()), cap, cost};
        FlowEdge backward{u, static_cast<int>(g[u].size()), 0, -cost};
        g[u].push_back(forward);
        g[v].push_back(backward);
    }

    // Returns the number of units sent from s to t.
    // Stops early when the next augmenting path no longer improves the objective.
    int solve(int s, int t, int max_flow) {
        const int n = static_cast<int>(g.size());
        std::vector<i64> potential(n, kInf);
        std::vector<i64> dist(n);
        std::vector<int> prev_node(n), prev_edge(n);
        std::vector<char> in_queue(n);

        // Initial potentials with SPFA (needed because residual costs can be negative).
        potential[s] = 0;
        std::queue<int> q;
        q.push(s);
        in_queue[s] = 1;
        while (!q.empty()) {
            const int u = q.front();
            q.pop();
            in_queue[u] = 0;
            for (const auto& e : g[u]) {
                if (e.cap > 0 && potential[e.to] > potential[u] + e.cost) {
                    potential[e.to] = potential[u] + e.cost;
                    if (!in_queue[e.to]) {
                        in_queue[e.to] = 1;
                        q.push(e.to);
                    }
                }
            }
        }
        for (int v = 0; v < n; ++v) {
            if (potential[v] == kInf) potential[v] = 0;
        }

        int flow = 0;
        while (flow < max_flow) {
            std::fill(dist.begin(), dist.end(), kInf);
            std::fill(prev_node.begin(), prev_node.end(), -1);
            std::fill(prev_edge.begin(), prev_edge.end(), -1);
            dist[s] = 0;
            using P = std::pair<i64, int>;
            std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
            pq.emplace(0, s);

            while (!pq.empty()) {
                auto [d, u] = pq.top();
                pq.pop();
                if (d != dist[u]) continue;
                for (int i = 0; i < static_cast<int>(g[u].size()); ++i) {
                    const auto& e = g[u][i];
                    if (e.cap <= 0) continue;
                    const i64 nd = d + e.cost + potential[u] - potential[e.to];
                    if (nd < dist[e.to]) {
                        dist[e.to] = nd;
                        prev_node[e.to] = u;
                        prev_edge[e.to] = i;
                        pq.emplace(nd, e.to);
                    }
                }
            }

            if (dist[t] == kInf) break;

            // True cost of the shortest augmenting path.
            const i64 path_cost = dist[t] + potential[t] - potential[s];
            // The first augmentation is mandatory (non-empty matching requirement).
            // Afterwards, stop when augmenting no longer increases total weight.
            if (flow > 0 && path_cost >= 0) break;

            for (int v = 0; v < n; ++v) {
                if (dist[v] < kInf) potential[v] += dist[v];
            }

            int v = t;
            while (v != s) {
                const int u = prev_node[v];
                FlowEdge& e = g[u][prev_edge[v]];
                e.cap -= 1;
                g[v][e.rev].cap += 1;
                v = u;
            }
            ++flow;
        }
        return flow;
    }

    // Read-only access needed to inspect which original edges were used.
    int edgeCount(int u) const { return static_cast<int>(g[u].size()); }
    const FlowEdge& edge(int u, int index) const { return g[u][index]; }

private:
    std::vector<std::vector<FlowEdge>> g;
};

}  // namespace

struct BipartiteMatcher::Impl {
    Impl(std::uint32_t left_count, std::uint32_t right_count, const std::vector<Edge>& edges)
        : L(left_count), R(right_count), edges(edges) {}

    std::uint32_t L;
    std::uint32_t R;
    std::vector<Edge> edges;

    // (source node index, index of that edge inside g[source], left vertex, right vertex)
    std::vector<std::tuple<int, int, int, int>> original_edges;
};

BipartiteMatcher::BipartiteMatcher(std::uint32_t left_count, std::uint32_t right_count,
                                   const std::vector<Edge>& edges)
    : impl_(std::make_unique<Impl>(left_count, right_count, edges)) {}

BipartiteMatcher::~BipartiteMatcher() = default;

std::vector<std::int32_t> BipartiteMatcher::maximumWeightMatching() const {
    std::vector<std::int32_t> answer(impl_->L, -1);
    if (impl_->edges.empty() || impl_->L == 0 || impl_->R == 0) return answer;

    const int L = static_cast<int>(impl_->L);
    const int R = static_cast<int>(impl_->R);
    const int source = 0;
    const int left_base = 1;
    const int right_base = left_base + L;
    const int sink = right_base + R;
    const int node_count = sink + 1;

    MinCostFlow flow(node_count);
    for (int i = 0; i < L; ++i) flow.addEdge(source, left_base + i, 1, 0);
    for (int j = 0; j < R; ++j) flow.addEdge(right_base + j, sink, 1, 0);

    impl_->original_edges.clear();
    impl_->original_edges.reserve(impl_->edges.size());
    for (const auto& e : impl_->edges) {
        const int u = left_base + static_cast<int>(e.left);
        const int v = right_base + static_cast<int>(e.right);
        const int index = static_cast<int>(flow.edgeCount(u));
        flow.addEdge(u, v, 1, -static_cast<i64>(e.weight));
        impl_->original_edges.emplace_back(
            u, index, static_cast<int>(e.left), static_cast<int>(e.right));
    }

    flow.solve(source, sink, std::min(L, R));

    for (const auto& [u, index, left, right] : impl_->original_edges) {
        if (flow.edge(u, index).cap == 0) {
            answer[left] = right;
        }
    }
    return answer;
}
