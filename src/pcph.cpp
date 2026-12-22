// the library interface: the engine is compiled here as it is, inside a namespace of its own
#include "pcph/pcph.hpp"

// everything the engine includes, so that its own includes below add nothing to the namespace
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <new>
#include <numeric>
#include <optional>
#include <queue>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#define HOMOLOGY_NO_MAIN

namespace pcph::engine
{
namespace
{
// hides std::cout from the engine, whose progress lines belong to the command line; one for each thread, as even
// a stream without a buffer changes its state
thread_local std::ostream cout(nullptr);

#include "homology.cpp"
}
}

namespace pcph
{

static engine::Options convert(const Options &options)
{
    // the engine sizes its tables by max_dim + 1, as the command line's check says
    if (options.max_dim < 0 || options.max_dim == std::numeric_limits<int>::max())
    {
        throw std::invalid_argument("invalid maxdim");
    }
    if (options.threshold && (std::isnan(*options.threshold) || *options.threshold < 0))
    {
        throw std::invalid_argument("invalid threshold");
    }
    if (options.memory_budget && *options.memory_budget == 0)
    {
        throw std::invalid_argument("invalid memory");
    }

    engine::Options converted;
    converted.max_dim = options.max_dim;
    converted.threshold = options.threshold;
    converted.memory_budget = options.memory_budget;
    return converted;
}

// the engine rounds a number of vertices up to whole words of 64 bits in int
static void checkSize(std::size_t n)
{
    if (n > static_cast<std::size_t>(std::numeric_limits<int>::max()) - 64)
    {
        throw std::length_error("too many vertices");
    }
}

static void checkDistance(double distance)
{
    if (!std::isfinite(distance) || distance < 0)
    {
        throw std::invalid_argument("invalid distance");
    }
}

static std::vector<Interval> convert(const std::vector<engine::Interval> &intervals)
{
    std::vector<Interval> converted;
    for (const engine::Interval &interval : intervals)
    {
        if (interval.birth < interval.death)
        {
            converted.push_back({interval.dimension, interval.birth, interval.death});
        }
    }
    std::sort(converted.begin(), converted.end(), [](const Interval &a, const Interval &b)
              {
                  return std::tie(a.dimension, a.birth, a.death) < std::tie(b.dimension, b.birth, b.death);
              });
    return converted;
}

std::vector<Interval> fromPoints(const std::vector<std::vector<double>> &points, const Options &options)
{
    engine::Options converted = convert(options);
    if (points.empty())
    {
        throw std::invalid_argument("no points");
    }
    checkSize(points.size());

    std::vector<engine::Point> cloud;
    cloud.reserve(points.size());
    for (const std::vector<double> &point : points)
    {
        if (point.empty() || point.size() != points.front().size())
        {
            throw std::invalid_argument("dimension mismatch");
        }
        for (double coordinate : point)
        {
            if (!std::isfinite(coordinate))
            {
                throw std::invalid_argument("invalid number");
            }
        }
        cloud.emplace_back(point);
    }

    double threshold;
    double time = 0.0;
    // the same choice as the command line: h0 alone goes through the matrix
    if (converted.max_dim == 0)
    {
        return convert(engine::Coboundary::reduction(engine::DistanceMatrix::fromPoints(cloud), converted,
                                                     threshold, time));
    }
    return convert(engine::Coboundary::reduction(cloud, converted, threshold, time));
}

std::vector<Interval> fromDistances(const std::vector<double> &lowerTriangle, const Options &options)
{
    engine::Options converted = convert(options);
    std::size_t row = 0;
    std::size_t entries = 0;
    while (entries < lowerTriangle.size())
    {
        row++;
        entries += row;
    }
    if (entries != lowerTriangle.size())
    {
        throw std::invalid_argument("expected a lower triangular distance matrix");
    }
    checkSize(row + 1);

    engine::DistanceMatrix matrix(static_cast<int>(row) + 1);
    std::size_t next = 0;
    for (int i = 1; i < matrix.size(); i++)
    {
        for (int j = 0; j < i; j++)
        {
            checkDistance(lowerTriangle[next]);
            matrix.set(i, j, lowerTriangle[next++]);
        }
    }

    double threshold;
    double time = 0.0;
    return convert(engine::Coboundary::reduction(std::move(matrix), converted, threshold, time));
}

std::vector<Interval> fromEdges(int numberOfVertices, const std::vector<Edge> &edges, const Options &options)
{
    engine::Options converted = convert(options);
    if (numberOfVertices < 0)
    {
        throw std::invalid_argument("invalid vertex count");
    }
    checkSize(static_cast<std::size_t>(numberOfVertices));

    std::vector<engine::Edge> graph;
    graph.reserve(edges.size());
    for (const Edge &edge : edges)
    {
        if (edge.u < 0 || edge.v < 0 || edge.u == edge.v || std::max(edge.u, edge.v) >= numberOfVertices)
        {
            throw std::invalid_argument("invalid edge");
        }
        checkDistance(edge.length);
        graph.emplace_back(edge.u, edge.v, edge.length);
    }

    double threshold;
    double time = 0.0;
    return convert(engine::Coboundary::reduction(numberOfVertices, std::move(graph), converted, threshold, time));
}

}
