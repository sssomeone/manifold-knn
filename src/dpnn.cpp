//
// Created by pengfei on 25-7-16.
//
#include <vector>
#include <algorithm>
#include <random>

#include <queue>
#include <map>
#include <CGAL/Triangulation_vertex_base_with_info_3.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/point_generators_3.h>
#include <CGAL/Spatial_sort_traits_adapter_3.h>
#include <CGAL/draw_triangulation_3.h>
#include <CGAL/Delaunay_triangulation_cell_base_with_circumcenter_3.h>
#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/point_generators_3.h>

#include <CGAL/Triangulation_hierarchy_3.h>
// typedef CGAL::Simple_cartesian<double> K;
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;

typedef CGAL::Delaunay_triangulation_3<K>                   DT3;
typedef CGAL::Creator_uniform_3<double, K::Point_3>          Creator;
typedef CGAL::Triangulation_vertex_base_with_info_3<int, K> Points;

typedef CGAL::Triangulation_vertex_base_with_info_3<int, K>      Vb;
typedef CGAL::Delaunay_triangulation_cell_base_with_circumcenter_3<K> Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>                            Tds;
typedef CGAL::Delaunay_triangulation_3<K, Tds>                    Delaunay;

typedef K::Point_3 Point_3;
typedef typename Delaunay::Concurrency_tag                     Concurrency_tag;

// 辅助宏，用于分支预测优化 (GCC/Clang/MSVC)
#if defined(__GNUC__) || defined(__clang__)
#define LIKELY(x) __builtin_expect(!!(x), 1)
#define UNLIKELY(x) __builtin_expect(!!(x), 0)
#define FORCE_INLINE __attribute__((always_inline)) inline
#else
#define LIKELY(x) (x)
#define UNLIKELY(x) (x)
#define FORCE_INLINE inline
#endif

// 辅助宏，用于预取 (GCC/Clang/MSVC)
#if defined(__GNUC__) || defined(__clang__)
#define PREFETCH(addr) __builtin_prefetch(addr)
#elif defined(_MSC_VER)
#include <xmmintrin.h>
#define PREFETCH(addr) _mm_prefetch((char*)(addr), _MM_HINT_T0)
#else
#define PREFETCH(addr)
#endif

using namespace std;
typedef Eigen::Vector3d Point;

using Point_with_info = std::pair<Point_3, int>;
using Accessor      = CGAL::First_of_pair_property_map<Point_with_info>;
using Sort_traits_3 = CGAL::Spatial_sort_traits_adapter_3<K, Accessor>;


class NNTResultSet
{
public:
	using DistanceType = double;
	using IndexType = uint32_t;
	using CountType = uint32_t;

private:
	IndexType* indices;
	DistanceType* dists;
	CountType     capacity;
	CountType     count;

public:
	explicit NNTResultSet(CountType capacity_)
		: indices(nullptr), dists(nullptr), capacity(capacity_), count(0)
	{
	}

	inline void init(IndexType* indices_, DistanceType* dists_)
	{
		indices = indices_;
		dists = dists_;
		count = 0;
		if (capacity)
			dists[capacity - 1] = (std::numeric_limits<DistanceType>::max)();
	}

	CountType size() const { return count; }
	bool      empty() const { return count == 0; }
	bool      full() const { return count == capacity; }

	/**
	 * Called during search to add an element matching the criteria.
	 * @return true if the search should be continued, false if the results are
	 * sufficient
	 */
	int addPoint(DistanceType dist, IndexType index)
	{
		if (dist > dists[capacity - 1])
			return -1;
		int pre_id = indices[capacity - 1];
		CountType i;
		for (i = count; i > 0; --i)
		{
			/** If defined and two points have the same distance, the one with
			 *  the lowest-index will be returned first. */
			if (dists[i - 1] > dist)
			{
				if (i < capacity)
				{
					dists[i] = dists[i - 1];
					indices[i] = indices[i - 1];
				}
			}
			else
				break;
		}
		if (i < capacity)
		{
			dists[i] = dist;
			indices[i] = index;
		}
		else {
			return -1;
		}
		if (count < capacity) {
			count++;
			return -1;
		}
		return pre_id;
	}

	DistanceType worstDist() const { return dists[capacity - 1]; }

	void sort()
	{
		// already sorted
	}
};
class dpnn {
private:
	std::vector<Point> PointList;
	std::vector<std::vector<int>>              SonList;
	std::vector<int>						   ids;
	Delaunay dt3;
	bool keepOrder = false;


public:


	dpnn(std::vector<Point>& InputPointList,bool _keepOrder=false) : PointList(InputPointList), keepOrder(_keepOrder){
		ids.resize(InputPointList.size());
		std::vector<Point_with_info> pts;
		pts.reserve(InputPointList.size());

		if (!keepOrder) {
			for (unsigned i = 0; i < InputPointList.size(); ++i){
				const auto& v = InputPointList[i];
				pts.emplace_back(Point_3(v.x(), v.y(), v.z()), i);
			}
			CGAL::spatial_sort< Delaunay::Concurrency_tag >(
					pts.begin(), pts.end(),
					Sort_traits_3()               // ← 告诉算法如何拿 Point_3
			);
			PointList.resize(pts.size());
			for(int i=0;i<InputPointList.size();++i) {
				PointList[i] = Point(CGAL::to_double(pts[i].first.x()), CGAL::to_double(pts[i].first.y()), CGAL::to_double(pts[i].first.z()));
			}
			for (int i = 0; i < ids.size(); ++i)
				ids[i] = pts[i].second;
		}
		else {
			for (int i = 0; i < ids.size(); ++i)
				ids[i] = i;
		}

		GetDelaunaySonList(PointList);

		query_equal_points.resize(PointList.size());
		construct_soaKNN();
	}



private:

	int current_visit_id=0;
	int current_visit_id_voronoi=0;

	vector<int> query_equal_points;


	static inline double sqDist(double ax, double ay, double az,
		double bx, double by, double bz) noexcept {
		return (ax - bx) * (ax - bx) + (ay - by) * (ay - by) + (az - bz) * (az - bz);
	}

public:
	public:
	vector<vector<uint32_t>>						   delaunayList;

	struct alignas(32) NodeKNN {
		double x, y, z;
		// int vis=0;
		uint32_t firstChild;      // 在 children[] 中的起始偏移
		uint32_t endChild;      // <= 65535 够用了
	};
	std::vector<NodeKNN> SOASonKNN;          // size == PointList.size()
	std::vector<uint32_t> childrenKNN;   // 扁平孩子索引池
	std::vector<int>  visited_KNN;

	void construct_soaKNN()
	{
		const std::size_t N = PointList.size();

		SOASonKNN.resize(N);                  // 一次性分配所有节点
		childrenKNN.clear();
		visited_KNN=vector<int>(N,-1);

		for (std::size_t i = 0; i < N; ++i)
		{
			auto& n = SOASonKNN[i];
			n.x = PointList[i].x();
			n.y = PointList[i].y();
			n.z = PointList[i].z();
			n.firstChild = static_cast<uint32_t>(childrenKNN.size());
			n.endChild = n.firstChild + static_cast<uint32_t>(SonList[i].size());
			childrenKNN.insert(childrenKNN.end(),
				SonList[i].begin(),
				SonList[i].end());
		}
	}


	inline void get_Prefix_K_Nearest_Neighbor(const Point& p, const int k, const int m, uint32_t* res, double* dist) {
		int pos=0;
		NNTResultSet result_set(k);
		result_set.init(res,dist);

		++current_visit_id;
		uint32_t curCellId = 0;
		const double px = p.x(), py = p.y(), pz = p.z();
		double minDis = sqDist(SOASonKNN[curCellId].x, SOASonKNN[curCellId].y, SOASonKNN[curCellId].z, px, py, pz);
		bool goNextLevel = true;
		int end = -1;
		while (goNextLevel) {
			goNextLevel = false;
			query_equal_points[pos++]=curCellId;
			end = SOASonKNN[curCellId].endChild;
			for (int i = SOASonKNN[curCellId].firstChild;i < end && childrenKNN[i]<=m;++i) {
				const double dist = sqDist(SOASonKNN[childrenKNN[i]].x, SOASonKNN[childrenKNN[i]].y, SOASonKNN[childrenKNN[i]].z, px, py, pz);
				if (dist < minDis) {
					goNextLevel = true;
					minDis = dist;
					curCellId = childrenKNN[i];
					break;
				}
			}
		}



		--pos;
		result_set.addPoint(sqDist(SOASonKNN[query_equal_points[pos]].x,SOASonKNN[query_equal_points[pos]].y,SOASonKNN[query_equal_points[pos]].z, px, py, pz),query_equal_points[pos]);
		visited_KNN[query_equal_points[pos]] = current_visit_id;
		--pos;

		int num_times=0;
		while (++num_times < min(k,m)) {
			int t = res[num_times-1];
			while (pos>=0&&query_equal_points[pos+1]>=t) {
				result_set.addPoint(sqDist(SOASonKNN[query_equal_points[pos]].x,SOASonKNN[query_equal_points[pos]].y,SOASonKNN[query_equal_points[pos]].z, px, py, pz),query_equal_points[pos]);
				visited_KNN[query_equal_points[pos]] = current_visit_id;
				--pos;
			}
			end = SOASonKNN[t].endChild;
			for (int i = SOASonKNN[t].firstChild;i < end && childrenKNN[i]<=m;++i) {
				if(visited_KNN[childrenKNN[i]]!=current_visit_id) {
					result_set.addPoint(sqDist(SOASonKNN[childrenKNN[i]].x, SOASonKNN[childrenKNN[i]].y, SOASonKNN[childrenKNN[i]].z, px, py, pz), childrenKNN[i]);
					visited_KNN[childrenKNN[i]] = current_visit_id;
				}
			}
		}
		for(int i=min(k,m);i;--i) {
			res[i-1]=ids[res[i-1]];
		}
	}


	void getKNearestNeighbors_using_delaunay(const Point& p, const int k, uint32_t* res, double* dist) {
		++current_visit_id;
		NNTResultSet result_set(k);
		result_set.init(res,dist);
		const int curCellId = getCellId(p);
		result_set.addPoint((PointList[curCellId] - p).squaredNorm(),curCellId);
		visited_KNN[curCellId] = current_visit_id;
		int num_times=0;
		while (++num_times < k) {
			int t=res[num_times-1];
			for(const uint32_t index :delaunayList[t]) {
				if(visited_KNN[index]!=current_visit_id) {
					result_set.addPoint((PointList[index]-p).squaredNorm(), index);
				}
				visited_KNN[index] = current_visit_id;
			}
		}
		for(int i=k;i;--i) {
			res[i-1]=ids[res[i-1]];
		}
	}

	int getCellId(const Point& p) {
		++current_visit_id;
		uint32_t curCellId = 0;
		const double px = p.x(), py = p.y(), pz = p.z();
		double minDis = sqDist(SOASonKNN[curCellId].x, SOASonKNN[curCellId].y, SOASonKNN[curCellId].z, px, py, pz);
		bool goNextLevel = true;
		int end = -1;
		while (goNextLevel) {
			goNextLevel = false;
			end = SOASonKNN[curCellId].endChild;
			for (int i = SOASonKNN[curCellId].firstChild;i < end;++i) {
				const double dist = sqDist(SOASonKNN[childrenKNN[i]].x, SOASonKNN[childrenKNN[i]].y, SOASonKNN[childrenKNN[i]].z, px, py, pz);
				if (dist < minDis) {
					goNextLevel = true;
					minDis = dist;
					curCellId = childrenKNN[i];
					break;
				}
			}
		}
		return curCellId;
	}


	inline void get_K_Nearest_Neighbor(const Point& p, const int k, uint32_t* res, double* dist) {
		int pos=0;
		NNTResultSet result_set(k);
		result_set.init(res,dist);

		++current_visit_id;
		uint32_t curCellId = 0;
		const double px = p.x(), py = p.y(), pz = p.z();
		double minDis = sqDist(SOASonKNN[curCellId].x, SOASonKNN[curCellId].y, SOASonKNN[curCellId].z, px, py, pz);
		bool goNextLevel = true;
		int end = -1;
		while (goNextLevel) {
			goNextLevel = false;
			query_equal_points[pos++]=curCellId;
			end = SOASonKNN[curCellId].endChild;
			for (int i = SOASonKNN[curCellId].firstChild;i < end;++i) {
				const double dist = sqDist(SOASonKNN[childrenKNN[i]].x, SOASonKNN[childrenKNN[i]].y, SOASonKNN[childrenKNN[i]].z, px, py, pz);
				if (dist < minDis) {
					goNextLevel = true;
					minDis = dist;
					curCellId = childrenKNN[i];
					break;
				}
			}
		}



		--pos;
		result_set.addPoint(sqDist(SOASonKNN[query_equal_points[pos]].x,SOASonKNN[query_equal_points[pos]].y,SOASonKNN[query_equal_points[pos]].z, px, py, pz),query_equal_points[pos]);
		visited_KNN[query_equal_points[pos]] = current_visit_id;
		--pos;

		int num_times=0;
		while (++num_times < k) {
			int t = res[num_times-1];
			while (pos>=0&&query_equal_points[pos+1]>=t) {
				result_set.addPoint(sqDist(SOASonKNN[query_equal_points[pos]].x,SOASonKNN[query_equal_points[pos]].y,SOASonKNN[query_equal_points[pos]].z, px, py, pz),query_equal_points[pos]);
				visited_KNN[query_equal_points[pos]] = current_visit_id;
				--pos;
			}
			end = SOASonKNN[t].endChild;
			for (int i = SOASonKNN[t].firstChild;i < end;++i) {
				if(visited_KNN[childrenKNN[i]]!=current_visit_id) {
					result_set.addPoint(sqDist(SOASonKNN[childrenKNN[i]].x, SOASonKNN[childrenKNN[i]].y, SOASonKNN[childrenKNN[i]].z, px, py, pz), childrenKNN[i]);
					visited_KNN[childrenKNN[i]] = current_visit_id;
				}
			}
		}
		for(int i=k;i;--i) {
			res[i-1]=ids[res[i-1]];
		}
	}

	void GetDelaunaySonList(const vector<Point>& points) {
		SonList.resize(points.size());
		vector<Delaunay::Vertex_handle> iterators;
		iterators.resize(points.size());

		for (int i = 0; i < 4; ++i) {
			auto v = dt3.insert(Delaunay::Point(points[i](0), points[i](1), points[i](2)));
			v->info() = i;
			iterators[i]=v;
		}
		SonList[0].push_back(1);
		SonList[0].push_back(2);
		SonList[0].push_back(3);
		SonList[1].push_back(2);
		SonList[1].push_back(3);
		SonList[2].push_back(3);

		vector<Delaunay::Vertex_iterator> vss;
		vss.reserve(300);


		auto GetNns = [&](const Eigen::Vector3d& p) {
			int curCellId = 0;
			double minDis = (PointList[curCellId] - p).squaredNorm();
			bool goNextLevel = true;
			while (goNextLevel) {
				goNextLevel = false;
				for (int son : SonList[curCellId]) {
					if ((PointList[son] - p).squaredNorm() < minDis) {
						goNextLevel = true;
						minDis = (PointList[son] - p).squaredNorm();
						curCellId = son;
						break;
					}
				}
			}
			return curCellId;
		};

		Delaunay::Vertex_handle pre;
		using Cell_circulator = Delaunay::Cell_circulator;
		using Cell_handle = Delaunay::Cell_handle;
		using Vertex_handle = Delaunay::Vertex_handle;
		std::vector<Cell_handle> inc_cells;
		inc_cells.reserve(16);
		int infos[4];


		double num=0;
		for (int i = 4; i < points.size(); ++i) {
			Delaunay::Vertex_handle v;
			if (keepOrder) {
				auto index = GetNns(points[i]);
				v = dt3.insert(Delaunay::Point(points[i](0), points[i](1), points[i](2)), iterators[index]);
			}
			else {
				v = dt3.insert(Delaunay::Point(points[i](0), points[i](1), points[i](2)), pre);
			}
			iterators[i] = v;
			v->info() = i;
			pre = v;
			inc_cells.clear();
			vss.clear();
			dt3.finite_adjacent_vertices(v, std::back_inserter(vss));
			num+=vss.size();
			for (auto& vv : vss) {
				if (vv->info() != -1 && (SonList[vv->info()].empty() || SonList[vv->info()].back() != i))
				{
					SonList[vv->info()].emplace_back(i);
				}
			}
		}
		cout<<"average: "<<(num+10)/points.size()<<endl;


		delaunayList.resize(PointList.size());

		int vid;
		for(auto it=dt3.finite_vertices_begin();it!=dt3.finite_vertices_end();++it) {
			vid = it->info();
			if(vid==-1)
				continue;
			vss.clear();
			dt3.finite_adjacent_vertices(it, std::back_inserter(vss));
			for (auto vv : vss) {
				if (vv->info() != -1) {
					delaunayList[vid].push_back(vv->info());
				}
			}
		}


	}
};