# Manifold k-NN: Accelerated k-NN Queries for Manifold Point Clouds

[![SIGGRAPH 2026](https://img.shields.io/badge/SIGGRAPH-2026-blue)](https://s2026.siggraph.org/)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Official implementation of the paper:

> **Manifold k-NN: Accelerated k-NN Queries for Manifold Point Clouds**  
> Pengfei Wang, Qinghao Guo, Haisen Zhao, Shiqing Xin, Shuangmin Chen, Changhe Tu, Wenping Wang  
> *ACM Transactions on Graphics (SIGGRAPH 2026)*

## 📖 Overview

This repository will host the official C++ implementation of our SIGGRAPH 2026 paper on accelerated k-nearest neighbor (k-NN) queries for point clouds distributed on 2D manifold surfaces in 3D space.

Traditional spatial data structures such as KD-Tree and R-Tree exhibit degraded performance when handling 2D manifold point cloud data or when query points lie far from the dataset. We propose a novel dynamic programming framework based on the incremental construction of Voronoi diagrams, achieving **1–10× speedup** over state-of-the-art methods.

### Key Features

- ⚡ **Fast k-NN queries** on manifold point clouds (1–10× faster than KD-Tree / R*-Tree)
- 🎯 **Robust performance** when query points are far from the data
- 📐 Built on **incremental Voronoi/Delaunay** construction

## 🚧 Code Release

> **Code is coming soon.** We are currently cleaning up the implementation and preparing documentation. Expected release: shortly after the SIGGRAPH 2026 camera-ready deadline.

Please **⭐ star** this repository to receive updates when the code is released.

## 📄 Paper

- 📑 [Paper PDF (coming soon)](#)
- 🎬 [Project page (coming soon)](#)
- 📦 arXiv preprint: *coming soon*

## 🖼️ Citation

If you find our work useful in your research, please consider citing:

```bibtex
@article{wang2026manifoldknn,
  title   = {Manifold k-NN: Accelerated k-NN Queries for Manifold Point Clouds},
  author  = {Wang, Pengfei and Guo, Qinghao and Zhao, Haisen and Xin, Shiqing and Chen, Shuangmin and Tu, Changhe and Wang, Wenping},
  journal = {ACM Transactions on Graphics (SIGGRAPH)},
  year    = {2026},
  publisher = {ACM}
}
```

## 📬 Contact

For questions or discussions, feel free to reach out:

- **Pengfei Wang** — pengfei1998@foxmail.com
- **Shiqing Xin** (corresponding author) — xinshiqing@sdu.edu.cn
- **Changhe Tu** (corresponding author) — chtu@sdu.edu.cn

## Acknowledgments

This work was supported by the National Key R&D Program of China (2022YFB3303200), and the National Natural Science Foundation of China (U23A20312, 62272277).

## 📜 License

Code will be released under the MIT License (see [LICENSE](LICENSE) once available).
