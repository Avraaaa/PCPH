// the public interface against bars worked out by hand, a plain reduction, and itself across its three inputs
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include "pcph/pcph.hpp"

using namespace std;

using Bars = vector<tuple<int, double, double>>;

static const double INFINITE = numeric_limits<double>::infinity();
static int failures = 0;

static void check(const string &name, bool passed)
{
    if (!passed)
    {
        cout << "FAILED " << name << endl;
        failures++;
    }
}

static Bars getBars(const vector<pcph::Interval> &intervals)
{
    Bars bars;
    for (const pcph::Interval &interval : intervals)
    {
        bars.emplace_back(interval.dimension, interval.birth, interval.death);
    }
    return bars;
}

template <class Error, class Call>
static void refuse(const string &name, Call call)
{
    try
    {
        call();
    }
    catch (const Error &)
    {
        return;
    }
    catch (const exception &error)
    {
        cout << error.what() << ": ";
    }
    check(name, false);
}

// every simplex up to maxDim + 1 in filtration order, reduced column by column; a pair at infinity is no edge
static Bars reducePlainly(int n, const vector<double> &lower, int maxDim, double threshold)
{
    vector<tuple<double, int, vector<int>>> simplices;
    for (int mask = 1; mask < (1 << n); mask++)
    {
        vector<int> vertices;
        for (int v = 0; v < n; v++)
        {
            if (mask >> v & 1)
            {
                vertices.push_back(v);
            }
        }
        if (static_cast<int>(vertices.size()) > maxDim + 2)
        {
            continue;
        }
        double value = 0.0;
        for (int j : vertices)
        {
            for (int i : vertices)
            {
                if (i < j)
                {
                    value = max(value, lower[j * (j - 1) / 2 + i]);
                }
            }
        }
        if (value <= threshold && value < INFINITE)
        {
            simplices.emplace_back(value, static_cast<int>(vertices.size()) - 1, vertices);
        }
    }
    sort(simplices.begin(), simplices.end());

    vector<set<int>> columns(simplices.size());
    vector<int> owner(simplices.size(), -1);
    vector<char> paired(simplices.size(), 0);
    Bars bars;
    for (int k = 0; k < static_cast<int>(simplices.size()); k++)
    {
        const auto &[value, dimension, vertices] = simplices[k];
        for (size_t drop = 0; dimension > 0 && drop < vertices.size(); drop++)
        {
            vector<int> face = vertices;
            face.erase(face.begin() + drop);
            for (int f = 0; f < k; f++)
            {
                if (get<2>(simplices[f]) == face)
                {
                    columns[k].insert(f);
                }
            }
        }
        while (!columns[k].empty() && owner[*columns[k].rbegin()] != -1)
        {
            for (int row : columns[owner[*columns[k].rbegin()]])
            {
                if (!columns[k].erase(row))
                {
                    columns[k].insert(row);
                }
            }
        }
        if (!columns[k].empty())
        {
            int birth = *columns[k].rbegin();
            owner[birth] = k;
            paired[birth] = paired[k] = 1;
            if (get<0>(simplices[birth]) < value)
            {
                bars.emplace_back(dimension - 1, get<0>(simplices[birth]), value);
            }
        }
    }
    for (size_t k = 0; k < simplices.size(); k++)
    {
        if (!paired[k] && get<1>(simplices[k]) <= maxDim)
        {
            bars.emplace_back(get<1>(simplices[k]), get<0>(simplices[k]), INFINITE);
        }
    }
    sort(bars.begin(), bars.end());
    return bars;
}

int main()
{
    const double diagonal = sqrt(2.0);
    const Bars square = {{0, 0, 1}, {0, 0, 1}, {0, 0, 1}, {0, 0, INFINITE}, {1, 1, diagonal}};
    const vector<vector<double>> corners = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    const vector<double> lower = {1, diagonal, 1, 1, diagonal, 1};
    const vector<pcph::Edge> graph = {{0, 1, 1}, {1, 2, 1}, {2, 3, 1}, {3, 0, 1}, {0, 2, diagonal}, {3, 1, diagonal}};
    check("points", getBars(pcph::fromPoints(corners)) == square);
    check("distances", getBars(pcph::fromDistances(lower)) == square);
    check("edges", getBars(pcph::fromEdges(4, graph)) == square);

    pcph::Options options;
    options.threshold = 1.0;
    const Bars open = {{0, 0, 1}, {0, 0, 1}, {0, 0, 1}, {0, 0, INFINITE}, {1, 1, INFINITE}};
    check("threshold at an edge", getBars(pcph::fromPoints(corners, options)) == open);
    options.threshold = nextafter(1.0, 0.0);
    check("threshold below an edge", getBars(pcph::fromPoints(corners, options)) == Bars(4, {0, 0, INFINITE}));
    options = {};
    options.memory_budget = size_t(1) << 20;
    check("memory budget", getBars(pcph::fromPoints(corners, options)) == square);
    options = {};
    options.max_dim = 0;
    check("degree 0", getBars(pcph::fromPoints(corners, options)) == Bars(square.begin(), square.begin() + 4));

    const Bars point = {{0, 0, INFINITE}};
    check("one point", getBars(pcph::fromPoints({{2.5}})) == point);
    check("copies", getBars(pcph::fromPoints(vector<vector<double>>(5, {1, 1}))) == point);
    check("an empty triangle is one vertex", getBars(pcph::fromDistances({})) == point);
    check("vertices without an edge", getBars(pcph::fromEdges(3, {})) == Bars(3, {0, 0, INFINITE}));
    check("a pair listed twice", getBars(pcph::fromEdges(2, {{0, 1, 3}, {1, 0, 2}})) ==
                                     Bars({{0, 0, 2}, {0, 0, INFINITE}}));

    check("a small scale", getBars(pcph::fromPoints({{0}, {2e-154}})) == Bars({{0, 0, 2e-154}, {0, 0, INFINITE}}));
    check("a large scale", getBars(pcph::fromPoints({{0}, {1.3e154}})) == Bars({{0, 0, 1.3e154}, {0, 0, INFINITE}}));

    const double nan = numeric_limits<double>::quiet_NaN();
    for (int maxDim : {0, 1, 2})
    {
        refuse<invalid_argument>("a squared length past the largest double", [&]
                          {
                              pcph::Options wide;
                              wide.max_dim = maxDim;
                              pcph::fromPoints({{0}, {1.4e154}}, wide);
                          });
    }
    refuse<length_error>("too many vertices", [] { pcph::fromEdges(numeric_limits<int>::max(), {}); });
    refuse<invalid_argument>("no points", [] { pcph::fromPoints({}); });
    refuse<invalid_argument>("points without coordinates", [] { pcph::fromPoints({{}, {}}); });
    refuse<invalid_argument>("rows of two sizes", [] { pcph::fromPoints({{0, 0}, {1}}); });
    refuse<invalid_argument>("a coordinate that is no number", [&] { pcph::fromPoints({{0}, {nan}}); });
    refuse<invalid_argument>("not a triangle", [] { pcph::fromDistances({1, 2}); });
    refuse<invalid_argument>("a negative distance", [] { pcph::fromDistances({-1}); });
    refuse<invalid_argument>("an infinite distance", [] { pcph::fromDistances({INFINITE}); });
    refuse<invalid_argument>("a loop", [] { pcph::fromEdges(2, {{1, 1, 1}}); });
    refuse<invalid_argument>("a vertex out of range", [] { pcph::fromEdges(2, {{0, 2, 1}}); });
    refuse<invalid_argument>("a negative vertex", [] { pcph::fromEdges(2, {{-1, 1, 1}}); });
    refuse<invalid_argument>("a negative vertex count", [] { pcph::fromEdges(-1, {}); });
    for (int maxDim : {-1, numeric_limits<int>::max()})
    {
        refuse<invalid_argument>("an invalid degree", [&]
                                 {
                                     pcph::Options wrong;
                                     wrong.max_dim = maxDim;
                                     pcph::fromPoints(corners, wrong);
                                 });
    }
    for (double threshold : {-1.0, nan})
    {
        refuse<invalid_argument>("an invalid threshold", [&]
                                 {
                                     pcph::Options wrong;
                                     wrong.threshold = threshold;
                                     pcph::fromDistances(lower, wrong);
                                 });
    }

    // the engine's progress lines must not reach the console of a program that links the library
    streambuf *console = cout.rdbuf();
    ostringstream caught;
    cout.rdbuf(caught.rdbuf());
    pcph::fromPoints(corners);
    cout.rdbuf(console);
    check("silence", caught.str().empty());

    // small matrices of few lengths, so with many ties, in degrees up to 4
    for (unsigned seed = 1; seed <= 200; seed++)
    {
        mt19937 random(seed);
        int n = 2 + static_cast<int>(random() % 7);
        options = {};
        options.max_dim = static_cast<int>(random() % 5);
        if (random() % 3 == 0)
        {
            options.threshold = static_cast<double>(random() % 6);
        }
        vector<double> distances;
        vector<pcph::Edge> edges;
        for (int j = 1; j < n; j++)
        {
            for (int i = 0; i < j; i++)
            {
                distances.push_back(static_cast<double>(random() % 6));
                edges.push_back({i, j, distances.back()});
            }
        }
        Bars expected = reducePlainly(n, distances, options.max_dim, options.threshold.value_or(INFINITE));
        check("matrix, seed " + to_string(seed), getBars(pcph::fromDistances(distances, options)) == expected);
        check("graph, seed " + to_string(seed), getBars(pcph::fromEdges(n, edges, options)) == expected);

        // the same graph with about a third of its pairs never joined
        vector<pcph::Edge> some;
        vector<double> joined = distances;
        for (size_t k = 0; k < edges.size(); k++)
        {
            if (random() % 3)
            {
                some.push_back(edges[k]);
            }
            else
            {
                joined[k] = INFINITE;
            }
        }
        expected = reducePlainly(n, joined, options.max_dim, options.threshold.value_or(INFINITE));
        check("sparse graph, seed " + to_string(seed), getBars(pcph::fromEdges(n, some, options)) == expected);

        // points on a small grid of whole numbers, whose squared lengths are exact
        int d = 1 + static_cast<int>(random() % 3);
        vector<vector<double>> points(n, vector<double>(d));
        for (vector<double> &point : points)
        {
            for (double &coordinate : point)
            {
                coordinate = static_cast<double>(random() % 4);
            }
        }
        vector<double> lengths;
        for (int j = 1; j < n; j++)
        {
            for (int i = 0; i < j; i++)
            {
                double sum = 0.0;
                for (int k = 0; k < d; k++)
                {
                    sum += (points[i][k] - points[j][k]) * (points[i][k] - points[j][k]);
                }
                lengths.push_back(sqrt(sum));
            }
        }
        expected = reducePlainly(n, lengths, options.max_dim, options.threshold.value_or(INFINITE));
        check("points, seed " + to_string(seed), getBars(pcph::fromPoints(points, options)) == expected);
    }

    // several calls at once
    vector<vector<double>> cloud;
    mt19937 random(1);
    for (int i = 0; i < 200; i++)
    {
        cloud.push_back({static_cast<double>(random() % 1000), static_cast<double>(random() % 1000)});
    }
    const Bars alone = getBars(pcph::fromPoints(cloud));
    vector<char> equal(4, 0);
    vector<thread> threads;
    for (size_t t = 0; t < equal.size(); t++)
    {
        threads.emplace_back([&, t]
                             {
                                 bool good = true;
                                 for (int k = 0; k < 20; k++)
                                 {
                                     good = good && getBars(pcph::fromPoints(cloud)) == alone;
                                 }
                                 equal[t] = good;
                             });
    }
    for (thread &worker : threads)
    {
        worker.join();
    }
    check("calls from several threads", equal == vector<char>(equal.size(), 1));
    cout << "library: " << failures << " failures" << endl;
    return failures ? 1 : 0;
}
