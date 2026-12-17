// Kernels for the monocle2_ordercells patch (monocle::orderCells on DDRTree input).
//
// monocle2_emst_cpp computes the exact Euclidean minimum spanning tree of a point set
// with Boruvka rounds over a k-d tree. It also reports whether that tree is unique over distinct points: a component whose
// lightest outgoing edge ties with another means two minimum spanning trees exist, and
// a strict winner at every round belongs to all of them.

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace {

class DisjointSets {
public:
  explicit DisjointSets(int n) : parent_(n), rank_(n, 0) {
    std::iota(parent_.begin(), parent_.end(), 0);
  }

  int find(int x) {
    int root = x;
    while (parent_[root] != root) root = parent_[root];
    while (parent_[x] != x) {
      int next = parent_[x];
      parent_[x] = root;
      x = next;
    }
    return root;
  }

  bool unite(int a, int b) {
    int ra = find(a);
    int rb = find(b);
    if (ra == rb) return false;
    if (rank_[ra] < rank_[rb]) std::swap(ra, rb);
    parent_[rb] = ra;
    if (rank_[ra] == rank_[rb]) rank_[ra]++;
    return true;
  }

private:
  std::vector<int> parent_;
  std::vector<int> rank_;
};

const int kLeafSize = 16;
// Squared lengths this close count as a tie: dist() and the k-d tree can round apart.
const double kTieTolerance = 1e-12;

struct KdNode {
  int start;
  int end;
  int left;
  int right;
  int component;  // shared component of every point below, or -1 when mixed
};

// Boruvka candidate edge with the total order that keeps merges free of cycles.
struct BestEdge {
  double squared = std::numeric_limits<double>::infinity();
  int low = -1;
  int high = -1;
  bool tied = false;

  void offer(double value, int a, int b) {
    int lo = std::min(a, b);
    int hi = std::max(a, b);
    if (lo == low && hi == high) return;
    if (low >= 0 && std::fabs(value - squared) <= kTieTolerance * std::max(value, squared)) {
      tied = true;
    } else if (value < squared) {
      tied = false;
    }
    bool better = value != squared ? value < squared : (lo != low ? lo < low : hi < high);
    if (better) {
      squared = value;
      low = lo;
      high = hi;
    }
  }

  // The farthest squared distance that can still improve or tie this edge.
  double reach() const { return squared * (1.0 + kTieTolerance); }
};

class EuclideanMst {
public:
  EuclideanMst(const std::vector<double>& points, int n, int dims)
      : points_(points), n_(n), dims_(dims), order_(n), component_(n) {
    std::iota(order_.begin(), order_.end(), 0);
    nodes_.reserve(2 * n / kLeafSize + 8);
    build(0, n);
  }

  // Appends each tree edge as point indices and its length. Returns whether the
  // minimum spanning tree is unique.
  bool solve(std::vector<int>& from, std::vector<int>& to, std::vector<double>& length) {
    bool unique = true;
    DisjointSets sets(n_);
    int components = n_;
    while (components > 1) {
      Rcpp::checkUserInterrupt();
      for (int i = 0; i < n_; ++i) component_[i] = sets.find(i);
      label_nodes();

      std::vector<BestEdge> best(n_);
      for (int position = 0; position < n_; ++position) {
        int point = order_[position];
        search(0, point, best[component_[point]]);
      }
      for (int c = 0; c < n_; ++c) {
        if (best[c].tied) unique = false;
        if (best[c].low < 0 || !sets.unite(best[c].low, best[c].high)) continue;
        from.push_back(best[c].low);
        to.push_back(best[c].high);
        length.push_back(std::sqrt(best[c].squared));
        components--;
      }
    }
    return unique;
  }

private:
  double coordinate(int point, int dim) const { return points_[point * dims_ + dim]; }

  int build(int start, int end) {
    int id = static_cast<int>(nodes_.size());
    nodes_.push_back(KdNode{start, end, -1, -1, -1});
    boxes_.resize(boxes_.size() + 2 * dims_);

    int widest = 0;
    double widest_span = -1.0;
    for (int dim = 0; dim < dims_; ++dim) {
      double lo = coordinate(order_[start], dim);
      double hi = lo;
      for (int i = start + 1; i < end; ++i) {
        double value = coordinate(order_[i], dim);
        lo = std::min(lo, value);
        hi = std::max(hi, value);
      }
      boxes_[2 * dims_ * id + 2 * dim] = lo;
      boxes_[2 * dims_ * id + 2 * dim + 1] = hi;
      if (hi - lo > widest_span) {
        widest_span = hi - lo;
        widest = dim;
      }
    }

    if (end - start > kLeafSize) {
      int middle = start + (end - start) / 2;
      std::nth_element(order_.begin() + start, order_.begin() + middle, order_.begin() + end,
                       [&](int a, int b) { return coordinate(a, widest) < coordinate(b, widest); });
      int left = build(start, middle);
      int right = build(middle, end);
      nodes_[id].left = left;
      nodes_[id].right = right;
    }
    return id;
  }

  // Children always follow their parent, so one reverse pass labels bottom-up.
  void label_nodes() {
    for (int id = static_cast<int>(nodes_.size()) - 1; id >= 0; --id) {
      KdNode& node = nodes_[id];
      if (node.left < 0) {
        int shared = component_[order_[node.start]];
        for (int i = node.start + 1; i < node.end && shared >= 0; ++i) {
          if (component_[order_[i]] != shared) shared = -1;
        }
        node.component = shared;
      } else {
        int left = nodes_[node.left].component;
        node.component = left == nodes_[node.right].component ? left : -1;
      }
    }
  }

  double box_distance(int id, int point) const {
    double squared = 0.0;
    for (int dim = 0; dim < dims_; ++dim) {
      double value = coordinate(point, dim);
      double lo = boxes_[2 * dims_ * id + 2 * dim];
      double hi = boxes_[2 * dims_ * id + 2 * dim + 1];
      double gap = value < lo ? lo - value : (value > hi ? value - hi : 0.0);
      squared += gap * gap;
    }
    return squared;
  }

  void search(int id, int point, BestEdge& best) const {
    const KdNode& node = nodes_[id];
    if (node.component == component_[point]) return;
    if (node.left < 0) {
      for (int i = node.start; i < node.end; ++i) {
        int other = order_[i];
        if (component_[other] == component_[point]) continue;
        double squared = 0.0;
        for (int dim = 0; dim < dims_; ++dim) {
          double gap = coordinate(point, dim) - coordinate(other, dim);
          squared += gap * gap;
        }
        best.offer(squared, point, other);
      }
      return;
    }
    double near_left = box_distance(node.left, point);
    double near_right = box_distance(node.right, point);
    int first = near_left <= near_right ? node.left : node.right;
    int second = first == node.left ? node.right : node.left;
    double near_first = std::min(near_left, near_right);
    double near_second = std::max(near_left, near_right);
    if (near_first <= best.reach()) search(first, point, best);
    if (near_second <= best.reach()) search(second, point, best);
  }

  const std::vector<double>& points_;
  int n_;
  int dims_;
  std::vector<int> order_;
  std::vector<int> component_;
  std::vector<KdNode> nodes_;
  std::vector<double> boxes_;
};

}  // namespace

// Rows of `coords` are points; `from` and `to` are 1-based rows. Coincident points join
// their group's first row at zero length, and the tree over distinct points supplies
// the rest. `shortest` is the smallest nonzero pairwise distance, and infinite when
// every point coincides. `unique` says whether the tree over distinct points is the
// only minimum spanning tree.
// [[Rcpp::export]]
Rcpp::List monocle2_emst_cpp(Rcpp::NumericMatrix coords) {
  const int n = coords.nrow();
  const int dims = coords.ncol();

  std::vector<int> rows(n);
  std::iota(rows.begin(), rows.end(), 0);
  auto compare = [&](int a, int b) {
    for (int dim = 0; dim < dims; ++dim) {
      if (coords(a, dim) != coords(b, dim)) return coords(a, dim) < coords(b, dim);
    }
    return false;
  };
  std::sort(rows.begin(), rows.end(), compare);

  std::vector<double> points;
  points.reserve(static_cast<size_t>(n) * dims);
  std::vector<int> representative;
  std::vector<int> from;
  std::vector<int> to;
  std::vector<double> length;
  from.reserve(n);
  to.reserve(n);
  length.reserve(n);
  for (int i = 0; i < n; ++i) {
    if (i > 0 && !compare(rows[i - 1], rows[i])) {
      from.push_back(representative.back());
      to.push_back(rows[i]);
      length.push_back(0.0);
      continue;
    }
    for (int dim = 0; dim < dims; ++dim) points.push_back(coords(rows[i], dim));
    representative.push_back(rows[i]);
  }

  const int distinct = static_cast<int>(representative.size());
  std::vector<int> tree_from;
  std::vector<int> tree_to;
  std::vector<double> tree_length;
  bool unique = true;
  if (distinct > 1) {
    EuclideanMst tree(points, distinct, dims);
    unique = tree.solve(tree_from, tree_to, tree_length);
  }
  double shortest = std::numeric_limits<double>::infinity();
  for (size_t e = 0; e < tree_length.size(); ++e) {
    from.push_back(representative[tree_from[e]]);
    to.push_back(representative[tree_to[e]]);
    length.push_back(tree_length[e]);
    shortest = std::min(shortest, tree_length[e]);
  }

  Rcpp::IntegerVector out_from(from.begin(), from.end());
  Rcpp::IntegerVector out_to(to.begin(), to.end());
  out_from = out_from + 1;
  out_to = out_to + 1;
  return Rcpp::List::create(Rcpp::Named("from") = out_from,
                            Rcpp::Named("to") = out_to,
                            Rcpp::Named("length") = Rcpp::wrap(length),
                            Rcpp::Named("shortest") = shortest,
                            Rcpp::Named("unique") = unique);
}
