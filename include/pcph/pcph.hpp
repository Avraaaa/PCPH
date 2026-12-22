#pragma once

#include <cstddef>
#include <optional>
#include <vector>

// persistent homology of vietoris-rips filtrations over z/2
// experimental: names and signatures may change before v0.2.0
namespace pcph
{

class Interval
{
public:
    int dimension;
    double birth;
    // infinity for a class that never dies up to the threshold
    double death;
};

class Edge
{
public:
    int u;
    int v;
    double length;
};

class Options
{
public:
    // the largest homology degree to compute
    int max_dim = 1;
    // the largest edge length; unset takes the enclosing radius, past which no bar starts or ends, or for
    // fromEdges every edge given
    std::optional<double> threshold;
    // bytes the edges of a streamed h1 pass are sized by, a target and not a hard limit
    std::optional<std::size_t> memory_budget;
};

// bars of positive length, ordered by degree, birth and death
// each function throws invalid_argument on bad input, length_error or overflow_error on input too large for
// the simplex indices, and bad_alloc when memory runs out; calls from several threads do not affect each other

// one row of coordinates a point, all of the same size, with euclidean distances
// squares of differences are taken in double: a difference below about 1e-150 loses digits or counts as zero, and
// one past about 1e150 is refused
std::vector<Interval> fromPoints(const std::vector<std::vector<double>> &points, const Options &options = {});

// the lower triangle of a distance matrix, row by row, without the diagonal; one vertex if empty
std::vector<Interval> fromDistances(const std::vector<double> &lowerTriangle, const Options &options = {});

// a weighted graph and its flag complex; pairs not listed are never joined, and of a pair listed twice the
// shorter length counts
std::vector<Interval> fromEdges(int numberOfVertices, const std::vector<Edge> &edges, const Options &options = {});

}
