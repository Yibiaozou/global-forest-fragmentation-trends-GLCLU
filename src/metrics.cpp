// Native-grid calculations for R/measure.R. See tests/native.R.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
constexpr double step = 0.00025;   // degrees per GLCLU pixel
struct Pixel { double width, height; };

// WGS84 local parallel and meridian lengths for one angular step.
Pixel pixel(double lat) {
    const double rad = std::acos(-1.0) / 180;
    const double e2 = 0.0066943799901413165;
    double s = std::sin(lat * rad), d = 1 - e2 * s * s;
    double k = 6378137 * step * rad / std::sqrt(d);
    return {k * std::cos(lat * rad), k * (1 - e2) / d};
}

struct Edge { int x, patch, first, last; };
using EdgeRow = std::vector<Edge>;

// For a boundary pixel, only the nearest OTHER patch to its left and right
// on each candidate row can improve the minimum. Skip runs of the same ID.
// Distances use pixel centres; minimize separately in grid and local metre space.
void nearest(std::vector<EdgeRow>& rows, int np, Pixel p, double& enn, double& metres) {
    const double inf = std::numeric_limits<double>::infinity();
    const double dx2 = p.width * p.width, dy2 = p.height * p.height;
    std::vector<double> grid(np + 1, inf), local(np + 1, inf);
    for (auto& row : rows) {
        for (int i = 0, end = row.size(); i < end; ) {
            int j = i + 1;
            while (j < end && row[j].patch == row[i].patch) ++j;
            for (int k = i; k < j; ++k) {
                row[k].first = i;
                row[k].last = j - 1;
            }
            i = j;
        }
    }
    const int h = rows.size();
    for (int y = 0; y < h; ++y) {
        for (const Edge& q : rows[y]) {
            double& g = grid[q.patch];
            double& m = local[q.patch];
            // Distinct 8-connected patches must be at least two pixels apart.
            if (g == 4 && m <= 4 * std::min(dx2, dy2)) continue;
            for (int d = 0; d < h; ++d) {
                double yy = d * d;
                if (yy >= g && yy * dy2 >= m) break;
                for (int r = y - d; r <= y + d; r += std::max(1, 2 * d)) {
                    if (r < 0 || r >= h || rows[r].empty()) continue;
                    const auto& a = rows[r];
                    int n = a.size();
                    int right = std::lower_bound(a.begin(), a.end(), q.x,
                        [](const Edge& b, int x) { return b.x < x; }) - a.begin();
                    int left = right - 1;
                    if (left >= 0 && a[left].patch == q.patch) left = a[left].first - 1;
                    if (right < n && a[right].patch == q.patch) right = a[right].last + 1;
                    for (int j : {left, right}) {
                        if (j < 0 || j >= n) continue;
                        double dx = a[j].x - q.x;
                        g = std::min(g, yy + dx * dx);
                        m = std::min(m, yy * dy2 + dx * dx * dx2);
                    }
                }
            }
        }
    }
    enn = metres = 0;
    for (int k = 1; k <= np; ++k) {
        enn += std::sqrt(grid[k]) * step / np;
        metres += std::sqrt(local[k]) / np;
    }
}

// The padded border is nonforest for core and adjacency, but not counted as ED.
void window(const Rbyte* mask, int stride, int w, int h, double north,
            Rcpp::NumericMatrix& out, int i) {
    const int pitch = w + 2, total = w * h;
    std::vector<int> id((h + 2) * pitch, 0);
    int count = 0;
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            if (mask[y * stride + x]) {
                id[(y + 1) * pitch + x + 1] = -1;
                ++count;
            }
        }
    }
    if (!count) return;

    // Label each forest component once. The 8-neighbour rule is the 1 km default.
    int np = 0, largest = 0;
    double squares = 0;
    const int offsets[] = {-pitch-1, -pitch, -pitch+1, -1, 1, pitch-1, pitch, pitch+1};
    std::vector<int> todo;
    for (int a = pitch; a < (h + 1) * pitch; ++a) {
        if (id[a] != -1) continue;
        int size = 0;
        id[a] = ++np;
        todo.push_back(a);
        while (!todo.empty()) {
            int j = todo.back();
            todo.pop_back();
            ++size;
            for (int off : offsets) {
                if (id[j + off] != -1) continue;
                id[j + off] = np;
                todo.push_back(j + off);
            }
        }
        largest = std::max(largest, size);
        squares += double(size) * size;
    }

    int core = 0, like = 0, edges = 0;
    double area = 0, forest = 0, interior = 0, edge_m = 0;
    std::vector<EdgeRow> boundary(h);
    for (int y = 0; y < h; ++y) {
        Pixel p = pixel(north - (y + 0.5) * step);
        int pixels = 0, inside = 0, across = 0, down = 0;
        for (int x = 0; x < w; ++x) {
            int j = (y + 1) * pitch + x + 1;
            bool tree = id[j] != 0;
            if (x && tree != (id[j - 1] != 0)) ++across;
            if (y && tree != (id[j - pitch] != 0)) ++down;
            if (!tree) continue;
            ++pixels;
            like += (id[j - 1] != 0) + (id[j - pitch] != 0);
            if (id[j - 1] && id[j + 1] && id[j - pitch] && id[j + pitch]) {
                ++inside;
            } else if (np > 1) {
                boundary[y].push_back({x, id[j], 0, 0});
            }
        }
        core += inside;
        edges += across + down;
        double km2 = p.width * p.height / 1e6;
        area += w * km2;
        forest += pixels * km2;
        interior += inside * km2;
        edge_m += across * p.height + down * pixel(north - y * step).width;
    }

    double enn = NA_REAL, enn_m = NA_REAL;
    if (np > 1) nearest(boundary, np, pixel(north - h * step / 2), enn, enn_m);
    const int n = std::sqrt(count), rem = count - n * n;
    const int max_like = 2 * n * (n - 1) + (rem == 0 ? 0 : 2 * rem - (rem <= n ? 1 : 2));
    const double legacy_area = step * step / 10000;
    out(i, 0) = double(count) / total;
    out(i, 1) = core * legacy_area;
    out(i, 2) = 100.0 * largest / total;
    out(i, 3) = 1.0 - squares / (double(total) * total);
    out(i, 4) = edges * step / (total * legacy_area);
    out(i, 5) = np;
    out(i, 6) = count * legacy_area / np;
    out(i, 7) = max_like ? 100.0 * like / max_like : NA_REAL;
    out(i, 8) = enn;
    out(i, 9) = 50.0 * like / count;
    out(i, 10) = area;
    out(i, 11) = forest;
    out(i, 12) = interior;
    out(i, 13) = forest / np;
    out(i, 14) = edge_m / (area * 100);
    out(i, 15) = enn_m;
}
} // namespace

// [[Rcpp::export]]
Rcpp::RawVector forest_mask(Rcpp::NumericVector codes) {
    Rcpp::RawVector mask(codes.size());
    for (R_xlen_t i = 0; i < codes.size(); ++i) {
        double x = codes[i];
        if (!R_FINITE(x)) Rcpp::stop("Unexpected NoData in GLCLU input; check the tile and NA flag.");
        mask[i] = (x >= 27 && x <= 48) || (x >= 127 && x <= 148);
    }
    return mask;
}

// Input is a row-major stripe. Breaks are zero-based pixel edges, excluding the endpoint.
// [[Rcpp::export]]
Rcpp::NumericMatrix measure_grid(Rcpp::RawVector mask, Rcpp::IntegerVector xb,
                                 Rcpp::IntegerVector yb, double north) {
    const int nx = xb.size() - 1, ny = yb.size() - 1;
    if (nx < 1 || ny < 1 || xb[0] || yb[0] ||
        double(xb[nx]) * yb[ny] != mask.size()) Rcpp::stop("Invalid stripe dimensions.");
    for (int i = 0; i < nx; ++i)
        if (xb[i+1] <= xb[i] || xb[i+1] - xb[i] > 1334) Rcpp::stop("Bad column breaks.");
    for (int j = 0; j < ny; ++j)
        if (yb[j+1] <= yb[j] || yb[j+1] - yb[j] > 1334) Rcpp::stop("Bad row breaks.");
    Rcpp::NumericMatrix out(nx * ny, 16);
    Rcpp::colnames(out) = Rcpp::CharacterVector::create(
        "cover","tca","lpi","ldi","ed","np","mpa","ai","enn","pladj",
        "window_area_km2","forest_area_km2","tca_km2","mpa_km2","ed_m_ha","enn_m");
    for (int y = 0; y < ny; ++y) {
        for (int x = 0; x < nx; ++x) {
            if (x % 32 == 0) Rcpp::checkUserInterrupt();
            window(mask.begin() + yb[y] * xb[nx] + xb[x], xb[nx],
                   xb[x+1] - xb[x], yb[y+1] - yb[y], north - yb[y] * step, out, y * nx + x);
        }
    }
    return out;
}
