#include <iostream>
#include <vector>
#include <random>
#include <tuple>
#include <fstream>
#include <sstream>
#include <set>
#include <queue>
#include <algorithm>
#include <limits>
#include <Eigen/Dense>

using namespace std;
typedef Eigen::Vector3d Point;

#include "dpnn.cpp"

// ---------------------------------------------------------------------------
// Utility helpers
// ---------------------------------------------------------------------------

tuple<pair<double, double>, pair<double, double>, pair<double, double>> get_bounding_box(const vector<Point>& pts) {
    pair<double, double> bounds_x(1e9, -1e9);
    pair<double, double> bounds_y(1e9, -1e9);
    pair<double, double> bounds_z(1e9, -1e9);
    for (int i = 0; i < pts.size(); ++i) {
        bounds_x.first = min(bounds_x.first, pts[i].x());
        bounds_x.second = max(bounds_x.second, pts[i].x());
        bounds_y.first = min(bounds_y.first, pts[i].y());
        bounds_y.second = max(bounds_y.second, pts[i].y());
        bounds_z.first = min(bounds_z.first, pts[i].z());
        bounds_z.second = max(bounds_z.second, pts[i].z());
    }
    return make_tuple(bounds_x, bounds_y, bounds_z);
}

// Generate random query points inside a box enclosing (and padding) the data.
vector<Point> generateRandomPoints(int num_query_points, const vector<Point>& ps, double scale = 0.5) {
    vector<Point> query_points;
    auto bounding_box = get_bounding_box(ps);

    double len_x = get<0>(bounding_box).second - get<0>(bounding_box).first;
    double len_y = get<1>(bounding_box).second - get<1>(bounding_box).first;
    double len_z = get<2>(bounding_box).second - get<2>(bounding_box).first;

    random_device rd;
    mt19937 gen(rd());

    uniform_real_distribution<double> dis_x(get<0>(bounding_box).first - scale * len_x, get<0>(bounding_box).second + scale * len_x);
    uniform_real_distribution<double> dis_y(get<1>(bounding_box).first - scale * len_y, get<1>(bounding_box).second + scale * len_y);
    uniform_real_distribution<double> dis_z(get<2>(bounding_box).first - scale * len_z, get<2>(bounding_box).second + scale * len_z);

    query_points.reserve(num_query_points);
    for (int i = 0; i < num_query_points; ++i) {
        query_points.emplace_back(dis_x(gen), dis_y(gen), dis_z(gen));
    }

    return query_points;
}

// Read a 3D point cloud from a .xyz or .obj file.
std::vector<Point> ReadInput(const std::string& filename) {
    std::vector<Point> pts;

    std::string extension;
    size_t dot_pos = filename.find_last_of('.');
    if (dot_pos != std::string::npos) {
        extension = filename.substr(dot_pos);
        std::transform(extension.begin(), extension.end(), extension.begin(),
            [](unsigned char c) { return std::tolower(c); });
    }

    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open file -> " << filename << std::endl;
        return pts;
    }

    if (extension == ".obj") {
        std::string line;
        while (std::getline(file, line)) {
            std::stringstream ss(line);
            std::string line_type;
            ss >> line_type;
            if (line_type == "v") {
                double x, y, z;
                if (ss >> x >> y >> z) {
                    pts.push_back(Point(x, y, z));
                }
            }
        }
    }
    else {
        // Default: .xyz parsing
        double x, y, z;
        while (file >> x >> y >> z) {
            pts.push_back(Point(x, y, z));
        }
    }

    file.close();
    return pts;
}

// Brute-force ground truth: for each query, the k nearest neighbors among the
// first m[i] points (indices 0..m[i]). Used only to verify correctness.
vector<vector<int>> line_search_knn(
    const vector<Eigen::Vector3d>& points,
    const vector<Eigen::Vector3d>& query_points,
    const vector<int>& m,
    int k) {
    vector<vector<int>> result;
    result.reserve(query_points.size());

    for (int i = 0; i < query_points.size(); ++i) {
        const auto& query_point = query_points[i];
        priority_queue<pair<double, int>> pq;   // max-heap keyed by squared distance

        int search_limit = min(m[i] + 1, (int)points.size());
        for (int j = 0; j < search_limit; ++j) {
            double distance_squared = (points[j] - query_point).squaredNorm();
            if (pq.size() < k) {
                pq.push({distance_squared, j});
            } else if (distance_squared < pq.top().first) {
                pq.pop();
                pq.push({distance_squared, j});
            }
        }

        vector<int> knn_indices;
        knn_indices.reserve(pq.size());
        while (!pq.empty()) {
            knn_indices.push_back(pq.top().second);
            pq.pop();
        }
        reverse(knn_indices.begin(), knn_indices.end());
        result.push_back(knn_indices);
    }

    return result;
}

// ---------------------------------------------------------------------------
// Example 1: KNN query with our algorithm
// ---------------------------------------------------------------------------
void knn_query_example(const string& filename, const int k, int query_num = 1000, double scale = 0.5) {
    vector<Point> pts = ReadInput(filename);
    if (pts.size() < k) {
        throw std::runtime_error("Input file could not be read or contains too few points: " + filename);
    }
    std::shuffle(pts.begin(), pts.end(), std::mt19937(std::random_device{}()));

    cout << "***********************************************************" << endl;
    cout << "KNN query example" << endl;
    cout << "point number: " << pts.size() << ", k = " << k << endl;

    // Build our data structure (the paper's method).
    dpnn nnt(pts);

    auto query_points = generateRandomPoints(query_num, pts, scale);

    // Query the k nearest neighbors for each query point.
    vector<uint32_t> kpIdx(k);
    vector<double> nnt_dist_sqr(k);
    vector<vector<uint32_t>> res_ours;
    res_ours.reserve(query_points.size());
    for (const auto& p : query_points) {
        nnt.get_K_Nearest_Neighbor(p, k, &kpIdx[0], &nnt_dist_sqr[0]);
        res_ours.push_back(kpIdx);
    }

    // Brute-force ground truth (all points are considered: m = pts.size()).
    vector<int> m_vec(query_points.size(), (int)pts.size());
    vector<vector<int>> res_line_search = line_search_knn(pts, query_points, m_vec, k);

    // Show one example result.
    if (!query_points.empty()) {
        int i = 0;
        cout << "Example query result ----------------------------------" << endl;
        cout << "Ours: ";
        for (int idx : res_ours[i]) cout << idx << ":" << (pts[idx] - query_points[i]).squaredNorm() << " ";
        cout << endl;
        cout << "Brute-force: ";
        for (int idx : res_line_search[i]) cout << idx << ":" << (pts[idx] - query_points[i]).squaredNorm() << " ";
        cout << endl;
    }

    // Verify correctness against the brute-force ground truth.
    int mismatch = 0;
    for (int i = 0; i < query_points.size(); ++i) {
        std::set<uint32_t> set_ours(res_ours[i].begin(), res_ours[i].end());
        std::set<uint32_t> set_ref(res_line_search[i].begin(), res_line_search[i].end());
        if (set_ours != set_ref) mismatch++;
    }
    cout << "Mismatch (Ours vs brute-force): " << mismatch * 100.0 / query_points.size() << "%" << endl;
}

// ---------------------------------------------------------------------------
// Example 2: KNN query after deletion (prefix query)
//
// Our DAG is built incrementally, so deleting the most recently inserted
// points is equivalent to restricting the search to the first m points (a
// prefix). get_Prefix_K_Nearest_Neighbor(p, k, m, ...) returns the k nearest
// neighbors among points[0..m], i.e. the result after deleting points[m+1..n].
// ---------------------------------------------------------------------------
void knn_delete_example(const string& filename, const int k, int query_num = 1000, double scale = 0.5) {
    vector<Point> pts = ReadInput(filename);
    if (pts.size() < k) {
        throw std::runtime_error("Input file could not be read or contains too few points: " + filename);
    }
    std::shuffle(pts.begin(), pts.end(), std::mt19937(std::random_device{}()));

    cout << "***********************************************************" << endl;
    cout << "KNN query with deletion (prefix) example" << endl;
    cout << "point number: " << pts.size() << ", k = " << k << endl;

    // Build our data structure while keeping the insertion order, so that a
    // prefix [0..m] corresponds to the point set after deleting later points.
    dpnn nnt(pts, true);

    auto query_points = generateRandomPoints(query_num, pts, scale);

    // For each query pick a random number of "surviving" points m, i.e. delete
    // the points with index > m and search among the remaining prefix.
    random_device rd;
    mt19937 gen(rd());
    uniform_int_distribution<int> m_random_generate(k, pts.size() - 1);
    vector<int> m_vec;
    m_vec.reserve(query_points.size());
    for (int i = 0; i < query_points.size(); ++i) {
        m_vec.push_back(m_random_generate(gen));
    }

    // Query the k nearest neighbors among the first m points.
    vector<uint32_t> kpIdx(k);
    vector<double> nnt_dist_sqr(k);
    vector<vector<uint32_t>> res_ours;
    res_ours.reserve(query_points.size());
    for (int i = 0; i < query_points.size(); ++i) {
        nnt.get_Prefix_K_Nearest_Neighbor(query_points[i], k, m_vec[i], &kpIdx[0], &nnt_dist_sqr[0]);
        res_ours.push_back(kpIdx);
    }

    // Brute-force ground truth restricted to the same prefix.
    vector<vector<int>> res_line_search = line_search_knn(pts, query_points, m_vec, k);

    // Show one example result.
    if (!query_points.empty()) {
        int i = 0;
        cout << "Example query result (m = " << m_vec[i] << ") -------------------" << endl;
        cout << "Ours: ";
        for (int idx : res_ours[i]) cout << idx << ":" << (pts[idx] - query_points[i]).squaredNorm() << " ";
        cout << endl;
        cout << "Brute-force: ";
        for (int idx : res_line_search[i]) cout << idx << ":" << (pts[idx] - query_points[i]).squaredNorm() << " ";
        cout << endl;
    }

    // Verify correctness against the brute-force ground truth.
    int mismatch = 0;
    for (int i = 0; i < query_points.size(); ++i) {
        std::set<uint32_t> set_ours(res_ours[i].begin(), res_ours[i].end());
        std::set<uint32_t> set_ref(res_line_search[i].begin(), res_line_search[i].end());
        if (set_ours != set_ref) mismatch++;
    }
    cout << "Mismatch (Ours vs brute-force): " << mismatch * 100.0 / query_points.size() << "%" << endl;
}

int main(int argc, char* argv[]) {
    // Read the point cloud path from stdin (e.g. ../data/bunny.xyz).
    string file;
    if (argc > 1) {
        file = argv[1];
    } else {
        cin >> file;
    }

    const int k = 20;

    // Example 1: standard k nearest neighbor query.
    knn_query_example(file, k, 1000, 0.5);

    // Example 2: k nearest neighbor query after deletion (prefix query).
    knn_delete_example(file, k, 1000, 0.5);

    return 0;
}
