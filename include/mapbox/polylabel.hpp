#pragma once

#include <mapbox/geometry/point.hpp>
#include <mapbox/geometry/polygon.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <queue>
#include <vector>

namespace mapbox {

namespace detail {

constexpr std::size_t blockSize = 32;

template <class T>
struct PolygonData {
    std::vector<T> coords;
    std::vector<std::size_t> ringEnds;
    std::vector<T> blocks;
};

template <class T>
struct Cell;

template <class T>
double pointToPolygonDist(Cell<T>& cell,
                          const PolygonData<T>& data,
                          double maxD,
                          const Cell<T>* seed);

// get squared distance from a point to a segment
template <class T>
double getSegDistSq(double px, double py, T x_, T y_, T bx_, T by_) {
    double x = x_;
    double y = y_;
    double bx = bx_;
    double by = by_;
    double dx = bx - x;
    double dy = by - y;

    if (dx != 0 || dy != 0) {
        const double t = ((px - x) * dx + (py - y) * dy) / (dx * dx + dy * dy);

        if (t > 1) {
            x = bx;
            y = by;

        } else if (t > 0) {
            x += dx * t;
            y += dy * t;
        }
    }

    dx = px - x;
    dy = py - y;

    return dx * dx + dy * dy;
}

template <class T>
struct Cell {
    Cell(const geometry::point<T>& c_,
         double h_,
         const PolygonData<T>& data,
         double maxD = -std::numeric_limits<double>::infinity(),
         const Cell<T>* seed = nullptr)
        : c(c_),
          h(h_),
          d(0),
          max(0),
          nsx1(0),
          nsy1(0),
          nsx2(0),
          nsy2(0) {
        d = pointToPolygonDist(*this, data, maxD, seed);
        max = d + h * std::sqrt(2.0);
    }

    geometry::point<T> c; // cell center
    double h;             // half the cell size
    double d;             // distance from cell center to polygon
    double max;           // max distance to polygon within a cell
    T nsx1;               // nearest segment coordinates
    T nsy1;
    T nsx2;
    T nsy2;
};

template <class T>
PolygonData<T> flattenPolygon(const geometry::polygon<T>& polygon) {
    PolygonData<T> data;

    std::size_t numPoints = 0;
    for (const auto& ring : polygon) {
        numPoints += ring.size();
    }

    data.coords.reserve(numPoints * 2);
    data.ringEnds.reserve(polygon.size());

    for (const auto& ring : polygon) {
        for (const auto& point : ring) {
            data.coords.push_back(point.x);
            data.coords.push_back(point.y);
        }
        data.ringEnds.push_back(data.coords.size());
    }

    return data;
}

// precompute one bounding box per block of consecutive edges
template <class T>
void buildBlocks(PolygonData<T>& data) {
    constexpr std::size_t stride = blockSize * 2;

    std::size_t numBlocks = 0;
    std::size_t ringStart = 0;
    for (const auto ringEnd : data.ringEnds) {
        numBlocks += (ringEnd - ringStart + stride - 1) / stride;
        ringStart = ringEnd;
    }

    data.blocks.resize(numBlocks * 4);

    std::size_t g = 0;
    ringStart = 0;
    for (const auto ringEnd : data.ringEnds) {
        for (std::size_t s = ringStart; s < ringEnd; s += stride, g += 4) {
            const std::size_t end = std::min(s + stride, ringEnd);
            const std::size_t prev = s == ringStart ? ringEnd - 2 : s - 2;

            T minX = data.coords[prev];
            T minY = data.coords[prev + 1];
            T maxX = minX;
            T maxY = minY;

            for (std::size_t i = s; i < end; i += 2) {
                const T px = data.coords[i];
                const T py = data.coords[i + 1];
                if (px < minX) minX = px;
                else if (px > maxX) maxX = px;
                if (py < minY) minY = py;
                else if (py > maxY) maxY = py;
            }

            data.blocks[g] = minX;
            data.blocks[g + 1] = minY;
            data.blocks[g + 2] = maxX;
            data.blocks[g + 3] = maxY;
        }
        ringStart = ringEnd;
    }
}

// signed distance from cell center to polygon outline (negative if outside)
template <class T>
double pointToPolygonDist(Cell<T>& cell,
                          const PolygonData<T>& data,
                          double maxD,
                          const Cell<T>* seed) {
    const double x = cell.c.x;
    const double y = cell.c.y;
    bool inside = false;
    double minDistSq = std::numeric_limits<double>::infinity();
    const double thresholdSq = maxD > 0 ? maxD * maxD : -1;

    if (seed) {
        cell.nsx1 = seed->nsx1;
        cell.nsy1 = seed->nsy1;
        cell.nsx2 = seed->nsx2;
        cell.nsy2 = seed->nsy2;
        minDistSq = getSegDistSq(x, y, seed->nsx1, seed->nsy1, seed->nsx2, seed->nsy2);
        if (minDistSq <= thresholdSq) return maxD;
    }

    constexpr std::size_t stride = blockSize * 2;
    std::size_t g = 0;
    std::size_t ringStart = 0;

    for (const auto ringEnd : data.ringEnds) {
        T bx = data.coords[ringEnd - 2];
        T by = data.coords[ringEnd - 1];

        for (std::size_t s = ringStart; s < ringEnd; s += stride, g += 4) {
            const std::size_t end = std::min(s + stride, ringEnd);
            const T bminX = data.blocks[g];
            const T bminY = data.blocks[g + 1];
            const T bmaxX = data.blocks[g + 2];
            const T bmaxY = data.blocks[g + 3];

            const double dx = x < bminX ? bminX - x : x > bmaxX ? x - bmaxX : 0;
            const double dy = y < bminY ? bminY - y : y > bmaxY ? y - bmaxY : 0;
            const bool skipDist = dx * dx + dy * dy >= minDistSq;
            const bool skipCross = y < bminY || y >= bmaxY || x > bmaxX;

            if (skipDist && skipCross) {
                bx = data.coords[end - 2];
                by = data.coords[end - 1];
                continue;
            }

            for (std::size_t i = s; i < end; i += 2) {
                const T ax = data.coords[i];
                const T ay = data.coords[i + 1];

                if (!skipCross && ((ay > y) != (by > y)) &&
                    (x < (bx - ax) * (y - ay) / (by - ay) + ax)) {
                    inside = !inside;
                }

                if (!skipDist) {
                    const double distSq = getSegDistSq(x, y, ax, ay, bx, by);
                    if (distSq < minDistSq) {
                        minDistSq = distSq;
                        cell.nsx1 = ax;
                        cell.nsy1 = ay;
                        cell.nsx2 = bx;
                        cell.nsy2 = by;

                        if (minDistSq <= thresholdSq) return maxD;
                    }
                }

                bx = ax;
                by = ay;
            }
        }
        ringStart = ringEnd;
    }

    return minDistSq == 0 ? 0 : (inside ? 1 : -1) * std::sqrt(minDistSq);
}

// get polygon centroid
template <class T>
Cell<T> getCentroidCell(const PolygonData<T>& data) {
    double area = 0;
    double x = 0;
    double y = 0;
    const std::size_t end = data.ringEnds.at(0);

    for (std::size_t i = 0, j = end - 2; i < end; j = i, i += 2) {
        const T ax = data.coords[i];
        const T ay = data.coords[i + 1];
        const T bx = data.coords[j];
        const T by = data.coords[j + 1];
        const double f = ax * by - bx * ay;
        x += (ax + bx) * f;
        y += (ay + by) * f;
        area += f * 3;
    }

    if (area == 0) {
        return Cell<T>({data.coords[0], data.coords[1]}, 0, data);
    }

    Cell<T> centroid({static_cast<T>(x / area), static_cast<T>(y / area)}, 0, data);
    if (centroid.d < 0) {
        return Cell<T>({data.coords[0], data.coords[1]}, 0, data);
    }

    return centroid;
}

} // namespace detail

template <class T>
geometry::point<T> polylabel(const geometry::polygon<T>& polygon, T precision = 1, bool debug = false) {
    using namespace detail;

    const auto& outer = polygon.at(0);
    T minX = outer.at(0).x;
    T minY = outer.at(0).y;
    T maxX = minX;
    T maxY = minY;

    for (const auto& point : outer) {
        if (point.x < minX) minX = point.x;
        if (point.y < minY) minY = point.y;
        if (point.x > maxX) maxX = point.x;
        if (point.y > maxY) maxY = point.y;
    }

    const double width = maxX - minX;
    const double height = maxY - minY;
    const double cellSize = std::max(static_cast<double>(precision), std::min(width, height));

    if (cellSize == precision) {
        return {minX, minY};
    }

    auto data = flattenPolygon(polygon);
    buildBlocks(data);

    auto bestCell = getCentroidCell(data);

    const Cell<T> bboxCell({static_cast<T>(minX + width / 2), static_cast<T>(minY + height / 2)}, 0, data);
    if (bboxCell.d > bestCell.d) {
        bestCell = bboxCell;
    }

    auto compareMax = [](const Cell<T>& a, const Cell<T>& b) {
        return a.max < b.max;
    };
    using Queue = std::priority_queue<Cell<T>, std::vector<Cell<T>>, decltype(compareMax)>;
    Queue cellQueue(compareMax);

    std::size_t numProbes = 2;

    auto potentiallyQueue = [&](T x, T y, double h, const Cell<T>* seed) {
        const double threshold = bestCell.d - std::max(0.0, h * std::sqrt(2.0) - precision);
        Cell<T> cell({x, y}, h, data, threshold, seed);
        numProbes++;

        if (cell.max > bestCell.d + precision) {
            cellQueue.push(cell);
        }

        if (cell.d > bestCell.d) {
            bestCell = cell;
            if (debug) {
                std::cout << "found best " << ::round(1e4 * cell.d) / 1e4
                          << " after " << numProbes << " probes" << std::endl;
            }
        }
    };

    double h = cellSize / 2;
    for (double x = minX; x < maxX; x += cellSize) {
        for (double y = minY; y < maxY; y += cellSize) {
            potentiallyQueue(static_cast<T>(x + h), static_cast<T>(y + h), h, nullptr);
        }
    }

    while (!cellQueue.empty()) {
        const auto cell = cellQueue.top();
        cellQueue.pop();

        if (cell.max - bestCell.d <= precision) break;

        h = cell.h / 2;
        potentiallyQueue(static_cast<T>(cell.c.x - h), static_cast<T>(cell.c.y - h), h, &cell);
        potentiallyQueue(static_cast<T>(cell.c.x + h), static_cast<T>(cell.c.y - h), h, &cell);
        potentiallyQueue(static_cast<T>(cell.c.x - h), static_cast<T>(cell.c.y + h), h, &cell);
        potentiallyQueue(static_cast<T>(cell.c.x + h), static_cast<T>(cell.c.y + h), h, &cell);
    }

    if (debug) {
        std::cout << "num probes: " << numProbes << std::endl;
        std::cout << "best distance: " << bestCell.d << std::endl;
    }

    return bestCell.c;
}

} // namespace mapbox
