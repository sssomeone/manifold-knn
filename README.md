# Manifold k-NN: Accelerated k-NN Queries for Manifold Point Clouds

This repository contains the source code for our paper **[Manifold k-NN: Accelerated k-NN Queries for Manifold Point Clouds](https://doi.org/10.1145/3811271)**, published in *ACM Transactions on Graphics* (2026).

Abstract: k-nearest neighbor (k-NN) search is a fundamental primitive in geometry processing and computer graphics. While spatial partitioning structures such as kd-trees are standard, they are often manifold-blind, failing to exploit the intrinsic low-dimensional structure of points sampled from 2-manifolds. Recent advances in dynamic programming-based nearest neighbor search (DP-NNS) leverage incrementally constructed Voronoi diagrams to accelerate queries, where each site *p* maintains a list of successors that progressively refine its Voronoi cell. However, DP-NNS is restricted to single nearest neighbor (k = 1) searches, precluding their adoption in applications that require local neighborhood statistics. In this paper, we generalize the DP-NNS framework to support arbitrary k-NN queries for manifold-aligned data. Our approach is founded on the geometric observation that if *pᵢ* is the nearest neighbor of a query *q* in *P*, then the second nearest neighbor of *q* must reside either within the prefix set *P₁:ᵢ₋₁* = {*p₁*, ..., *pᵢ₋₁*} or within *pᵢ*'s successor list. By recursively extending this principle, we introduce Manifold k-NN, a recursive algorithmic scheme that significantly outperforms conventional kd-trees for manifold-aligned data. Our method achieves a 1×–10× speedup in volume-to-surface query scenarios and inherently supports dynamic prefix queries—enabling k-NN searches within any subset *P₁:ₘ* (m ≤ n) with zero overhead. Furthermore, we extend the framework to support point deletion via local Delaunay updates, providing a complete suite of dynamic operations for point set modification. Comprehensive experiments on diverse geometric datasets demonstrate the efficiency and broad applicability of our approach for modern graphics pipelines.

DOI: https://doi.org/10.1145/3811271

> **Note:** This is a preliminary release and may not be the final version. The code is still under active development and may be further adjusted and improved.

## Dependencies

This project requires the following libraries:

- **Boost**
- **Eigen3**
- **CGAL**

## CGAL Kernel Configuration

The code supports two CGAL kernel types (see `src/dpnn.cpp`):

```cpp
// typedef CGAL::Simple_cartesian<double> K;
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
```

By default, we use `Exact_predicates_inexact_constructions_kernel` for numerical robustness. For datasets without precision issues, you may switch to `Simple_cartesian<double>` for faster construction.

## Building

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## Usage

The demo program reads a point cloud path (a `.xyz` or `.obj` file) and runs two examples:

1. **k-NN query** — the standard k-nearest-neighbor query using our method.
2. **k-NN query with deletion (prefix query)** — a k-NN query restricted to the first *m* points *P₁:ₘ*, which is equivalent to deleting the later-inserted points.

Both examples verify their results against a brute-force ground truth and report the mismatch rate.

```bash
# Pass the point cloud path as an argument ...
./build/DPNN_Prefix_Knn_Static data/bunny.xyz

# ... or pipe it through stdin
echo "data/bunny.xyz" | ./build/DPNN_Prefix_Knn_Static
```

See `src/main.cpp` for the full usage examples and `src/dpnn.cpp` for the algorithm implementation.

## Citation

If you use this code in your research, please cite our paper:

```bibtex
@article{10.1145/3811271,
author = {Wang, Pengfei and Guo, Qinghao and Zhao, Haisen and Xin, Shiqing and Chen, Shuangmin and Tu, Changhe and Wang, Wenping},
title = {Manifold k-NN: Accelerated k-NN Queries for Manifold Point Clouds},
year = {2026},
issue_date = {July 2026},
publisher = {Association for Computing Machinery},
address = {New York, NY, USA},
volume = {45},
number = {4},
issn = {0730-0301},
url = {https://doi.org/10.1145/3811271},
doi = {10.1145/3811271},
journal = {ACM Trans. Graph.},
month = jul,
articleno = {49},
numpages = {12}
}
```

## License

MIT License
