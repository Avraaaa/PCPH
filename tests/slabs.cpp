// the h1 slabs against a plain sort: for every cap, the slabs joined must be exactly the edges in
// (value, key) order, and none may hold more than the cap
// build: bench/build.py (checked build, -DHOMOLOGY_NO_MAIN); run by tests/differential.py
#define HOMOLOGY_NO_MAIN
#include "../src/homology.cpp"

#include <random>

template <class Distances>
static vector<pair<double, int64_t>> getExpected(const Distances &distances, double threshold)
{
    vector<pair<double, int64_t>> edges;
    vector<double> buffer;
    for (int i = 0; i < distances.size(); i++)
    {
        const double *row = distances.getRow(i, buffer);
        for (int j = 0; j < i; j++)
        {
            if (row[j] <= threshold)
            {
                edges.emplace_back(row[j], Edge::getKey(j, i));
            }
        }
    }
    // -0.0 and 0.0 are one length, so the order compares values, not their bit patterns
    stable_sort(edges.begin(), edges.end(), [](const pair<double, int64_t> &a, const pair<double, int64_t> &b)
                {
                    return a.first < b.first || (a.first == b.first && a.second < b.second);
                });
    return edges;
}

template <class Distances>
static int check(const Distances &distances, double threshold, const string &name)
{
    vector<pair<double, int64_t>> expected = getExpected(distances, threshold);
    EdgeHistogram histogram = Persistence::countEdges(distances, threshold);
    if (histogram.count != expected.size())
    {
        cout << name << ": counted " << histogram.count << " edges, expected " << expected.size() << endl;
        return 1;
    }
    for (size_t cap = 1; cap <= expected.size() + 1; cap++)
    {
        vector<pair<double, int64_t>> joined;
        size_t largest = 0;
        Persistence::fillEdges(distances, threshold, histogram, cap, [&](vector<pair<double, int64_t>> &slab)
                               {
                                   largest = max(largest, slab.size());
                                   joined.insert(joined.end(), slab.begin(), slab.end());
                               });
        bool same = joined.size() == expected.size();
        for (size_t k = 0; same && k < joined.size(); k++)
        {
            same = joined[k].first == expected[k].first && joined[k].second == expected[k].second;
        }
        if (!same || largest > cap)
        {
            cout << name << ", cap " << cap << ": " << (same ? "a slab over the cap" : "wrong edges") << endl;
            return 1;
        }
    }
    return 0;
}

int main()
{
    mt19937_64 random(1);
    // few distinct lengths, signed zero and a subnormal, so runs of equal lengths cross every cap
    const vector<double> lengths = {0.0, -0.0, 4.9e-324, 1.0, 1.0, 2.0, 3.0, 1e300};
    const vector<double> thresholds = {numeric_limits<double>::infinity(), 0.0, -0.0, 1.0, 2.5, 1e308};
    int failures = 0;
    int cases = 0;
    for (int round = 0; round < 300 && failures < 5; round++)
    {
        int n = 2 + static_cast<int>(random() % 30);
        double threshold = thresholds[random() % thresholds.size()];
        DistanceMatrix matrix(n);
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                matrix.set(i, j, lengths[random() % lengths.size()]);
            }
        }
        failures += check(matrix, threshold, "matrix, round " + to_string(round));
        // points on a small grid: many coincident, and the squared lengths take the key path
        int span = 1 + static_cast<int>(random() % 3);
        vector<Point> points;
        for (int i = 0; i < n; i++)
        {
            points.emplace_back(vector<double>{static_cast<double>(random() % (span + 1)),
                                               static_cast<double>(random() % (span + 1))});
        }
        failures += check(PointDistances(points), threshold, "points, round " + to_string(round));
        cases += 2;
    }
    cout << cases << " slab cases, " << failures << " failures" << endl;
    return failures ? 1 : 0;
}
