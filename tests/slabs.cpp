// the h1 slabs against a plain sort: for every cap, the slabs joined must be exactly the edges in
// (value, key) order, and none may hold more than the cap
// build: bench/build.py (checked build, -DHOMOLOGY_NO_MAIN); run by tests/differential.py
#define HOMOLOGY_NO_MAIN
#include "../src/homology.cpp"

#include <numbers>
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

// expected must hold the edges of distances up to the threshold
template <class Record = pair<double, int64_t>, class Distances>
static int check(const Distances &distances, double threshold, const string &name,
                 const vector<pair<double, int64_t>> &expected)
{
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
        Persistence::fillEdges<Record>(distances, threshold, histogram, cap, [&](auto &slab)
                                       {
                                           largest = max(largest, slab.size());
                                           for (const Record &record : slab)
                                           {
                                               joined.push_back(Edge::unpack(record));
                                           }
                                           return true;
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

template <class Distances>
static int check(const Distances &distances, double threshold, const string &name)
{
    return check(distances, threshold, name, getExpected(distances, threshold));
}

// edges of 8 bytes (math.md M64): the slabs of a float32 matrix against those of the same lengths as doubles, the order
// of the words at the ends of both ranges, and the sort of a bucket of words
static int checkPacked(mt19937_64 &random)
{
    int failures = 0;
    const vector<float> lengths = {0.0f, -0.0f, 1.0f, nextafter(1.0f, 2.0f), 1.5f, numeric_limits<float>::denorm_min(), numeric_limits<float>::max()};
    for (int round = 0; round < 120 && failures < 5; round++)
    {
        int n = 2 + static_cast<int>(random() % 14);
        DistanceMatrix matrix(n);
        string bytes;
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                // the largest float crowds every other length into one bucket, which the plan has to split
                float length = random() % 2 ? lengths[random() % (round % 4 ? 6 : 7)] : static_cast<float>(random() % 1000) / 999;
                matrix.set(i, j, length);
                bytes.append(reinterpret_cast<const char *>(&length), sizeof(length));
            }
        }
        istringstream file(bytes);
        DistanceMatrix floats = DistanceMatrix::loadFromBinary(file);
        double threshold = round % 3 ? numeric_limits<double>::max() : matrix.get(1, 0);
        failures += check<uint64_t>(floats, threshold, "packed, round " + to_string(round), getExpected(matrix, threshold));
    }
    const vector<int> vertices = {0, 1, 2, 255, 256, 32767, 32768, 65534, 65535};
    vector<pair<pair<double, int64_t>, uint64_t>> edges;
    for (float length : lengths)
    {
        for (int v : vertices)
        {
            for (int u : vertices)
            {
                if (u < v)
                {
                    uint64_t record;
                    Edge::pack(length, u, v, record);
                    edges.push_back({{length, Edge::getIndex(u, v)}, record});
                    if (Edge::unpack(record) != pair<double, int64_t>(length, Edge::getKey(u, v)))
                    {
                        failures++;
                    }
                }
            }
        }
    }
    for (const auto &a : edges)
    {
        for (const auto &b : edges)
        {
            failures += (a.first < b.first) != (a.second < b.second);
        }
    }
    vector<size_t> counts;
    vector<uint64_t> spare;
    for (int round = 0; round < 300; round++)
    {
        size_t size = random() % (round % 3 ? 3000 : 70);
        // words of all sizes: far apart, a few apart, with one far from a crowd, and equal
        int bits = static_cast<int>(random() % 64);
        vector<uint64_t> bucket(size);
        for (uint64_t &word : bucket)
        {
            word = random() >> bits;
        }
        if (round % 5 == 0 && size > 0)
        {
            bucket[0] = ~uint64_t(0);
        }
        vector<uint64_t> expected = bucket;
        sort(expected.begin(), expected.end());
        Persistence::sortBucket(bucket.data(), bucket.data() + size, counts, spare);
        failures += bucket != expected;
    }
    // one length, more edges than the spare buffer takes: in order, then with two of them exchanged
    vector<uint64_t> equal(Persistence::SORT_SPARE_EDGES + 5);
    iota(equal.begin(), equal.end(), uint64_t(0x3f800000) << 32);
    for (int round = 0; round < 2; round++)
    {
        vector<uint64_t> bucket = equal;
        if (round == 1)
        {
            swap(bucket[7], bucket[equal.size() - 3]);
        }
        Persistence::sortBucket(bucket.data(), bucket.data() + bucket.size(), counts, spare);
        failures += bucket != equal;
    }
    return failures;
}

// sortBucket against a plain sort on shuffled input: a spatial generator need not visit pairs in key order,
// so ties, signed zeros and every size branch (insertion sort, equal lengths, counting sort) must still come
// out in (value, key) order
static int checkSortBucket(mt19937_64 &random)
{
    const vector<double> lengths = {0.0, -0.0, 1.0, 1.0, 1.5, 2.0, 2.0, 3.0};
    const vector<size_t> sizes = {0, 1, 2, 31, 32, 33, 100, 1000, 5000};
    vector<size_t> counts;
    vector<pair<double, int64_t>> spare;
    int failures = 0;
    for (int round = 0; round < 200 && failures < 5; round++)
    {
        size_t size = sizes[random() % sizes.size()];
        // one length for the whole bucket in some rounds, so the equal-length path runs
        bool equal = random() % 3 == 0;
        // a narrow spread of lengths in others, so the counting sort's parts hold more than 32
        bool narrow = random() % 2 == 0;
        vector<pair<double, int64_t>> bucket(size);
        for (size_t k = 0; k < size; k++)
        {
            double length = equal ? (random() % 2 ? 0.0 : -0.0)
                                  : (narrow ? lengths[random() % 3] : lengths[random() % lengths.size()] +
                                                                          static_cast<double>(random() % 64) / 64);
            bucket[k] = {length, static_cast<int64_t>(k)};
        }
        shuffle(bucket.begin(), bucket.end(), random);
        vector<pair<double, int64_t>> expected = bucket;
        sort(expected.begin(), expected.end());
        Persistence::sortBucket(bucket.data(), bucket.data() + size, counts, spare);
        bool same = true;
        for (size_t k = 0; same && k < size; k++)
        {
            same = bucket[k].first == expected[k].first && bucket[k].second == expected[k].second;
        }
        if (!same)
        {
            cout << "sortBucket, round " << round << ", size " << size << ": wrong order" << endl;
            failures++;
        }
    }
    return failures;
}

// the grid against a scan of every row: the same pairs with the same keys, for ranges cut at keys that occur,
// so ties sit on both ends; small lattices make many coincident points, the wide values make subnormal and
// rounded differences, and one to three coordinates cover the axes the grid leaves out
static int checkGrid(mt19937_64 &random)
{
    int failures = 0;
    vector<double> buffer;
    for (int round = 0; round < 300 && failures < 5; round++)
    {
        int n = 2 + static_cast<int>(random() % 300);
        size_t dimension = 1 + random() % 3;
        int kind = static_cast<int>(random() % 5);
        vector<Point> points;
        for (int i = 0; i < n; i++)
        {
            vector<double> coords;
            for (size_t k = 0; k < dimension; k++)
            {
                // kinds 3 and 4 give each axis its own scale: a subnormal extent beside a huge one, and a
                // flat cloud whose last axis is far narrower than a cell
                double value = kind == 0   ? static_cast<double>(random() % 4)
                               : kind == 1 ? static_cast<double>(random() % 1000) / 997.0
                               : kind == 2 ? ldexp(static_cast<double>(random() % 1024) - 512.0,
                                                   -1060 + static_cast<int>(random() % 3) * 1000)
                               : kind == 3 ? ldexp(static_cast<double>(random() % 1024), k == 0 ? -1074 : 490)
                                           : static_cast<double>(random() % 1000) / 997.0 * (k == 2 ? 1e-12 : 1.0);
                coords.push_back(value);
            }
            points.emplace_back(coords);
        }
        PointDistances distances(points);
        vector<double> all;
        for (int i = 0; i < n; i++)
        {
            const double *row = distances.getKeyRow(i, buffer);
            all.insert(all.end(), row, row + i);
        }
        // cells of one point, of two, and of the default size
        PointGrid grid(distances, round % 3 == 0 ? 1 : (round % 3 == 1 ? 2 : PointGrid::CELL_POINTS));
        for (int range = 0; range < 8; range++)
        {
            double low = all[random() % all.size()];
            double high = all[random() % all.size()];
            if (range == 0)
            {
                low = 0.0;
                high = numeric_limits<double>::infinity();
            }
            vector<tuple<double, int, int>> expected;
            for (int i = 0; i < n; i++)
            {
                const double *row = distances.getKeyRow(i, buffer);
                for (int j = 0; j < i; j++)
                {
                    if (row[j] >= low && row[j] <= high)
                    {
                        expected.emplace_back(row[j], i, j);
                    }
                }
            }
            vector<tuple<double, int, int>> found;
            grid.forEachPair(low, high, [&](double key, int i, int j)
                             {
                                 found.emplace_back(key, i, j);
                             });
            sort(expected.begin(), expected.end());
            sort(found.begin(), found.end());
            if (found != expected)
            {
                cout << "grid, round " << round << ", " << n << " points of dimension " << dimension << ": "
                     << found.size() << " pairs, expected " << expected.size() << endl;
                failures++;
                break;
            }
        }
    }
    return failures;
}

// the certified end of the h1 pass: every pair longer than the cutoff, up to the threshold, must have a third
// point strictly shorter to both its ends, in the lengths the engine computes
static int checkCutoff(mt19937_64 &random, int &fired)
{
    int failures = 0;
    vector<double> buffer;
    for (int round = 0; round < 300 && failures < 5; round++)
    {
        int n = 2 + static_cast<int>(random() % 200);
        size_t dimension = 1 + random() % 3;
        int kind = static_cast<int>(random() % 7);
        vector<Point> points;
        for (int i = 0; i < n; i++)
        {
            vector<double> coords;
            for (size_t k = 0; k < dimension; k++)
            {
                // ties and coincident points, a uniform cloud, subnormal and tiny scales, a subnormal extent beside a
                // huge one, a flat cloud, a far offset with a small spread, and two clusters far apart
                double uniform = static_cast<double>(random() % 1000) / 997.0;
                double value = kind == 0   ? static_cast<double>(random() % 4)
                               : kind == 1 ? uniform
                               : kind == 2 ? ldexp(static_cast<double>(random() % 1024) - 512.0,
                                                   -1060 + static_cast<int>(random() % 2) * 1000)
                               : kind == 3 ? ldexp(static_cast<double>(random() % 1024), k == 0 ? -1074 : 490)
                               : kind == 4 ? uniform * (k == 2 ? 1e-12 : 1.0)
                               : kind == 5 ? 1e6 + uniform * 1e-3
                                           : uniform + (i % 2) * 50.0;
                coords.push_back(value);
            }
            points.emplace_back(coords);
        }
        PointDistances distances(points);
        vector<vector<double>> lengths(n);
        for (int i = 0; i < n; i++)
        {
            const double *row = distances.getRow(i, buffer);
            lengths[i].assign(row, row + i);
        }
        auto length = [&](int i, int j)
        {
            return i > j ? lengths[i][j] : lengths[j][i];
        };
        double threshold = round % 3 == 0 ? numeric_limits<double>::infinity()
                           : round % 3 == 1 ? distances.getRadius()
                                            : length(1, 0) * 2;
        PointGrid grid(distances, round % 3 == 0 ? 1 : (round % 3 == 1 ? 2 : PointGrid::CELL_POINTS));
        double cutoff = grid.getCutoff(threshold);
        fired += cutoff < threshold;
        for (int i = 0; i < n && failures == 0; i++)
        {
            for (int j = 0; j < i; j++)
            {
                double value = lengths[i][j];
                if (!(value > cutoff && value <= threshold))
                {
                    continue;
                }
                bool witnessed = false;
                for (int w = 0; w < n && !witnessed; w++)
                {
                    witnessed = w != i && w != j && length(i, w) < value && length(j, w) < value;
                }
                if (!witnessed)
                {
                    cout << "cutoff, round " << round << ", kind " << kind << ", " << n << " points of dimension "
                         << dimension << ": pair (" << i << ", " << j << ") of length " << value
                         << " has no witness past the cutoff " << cutoff << endl;
                    failures++;
                    break;
                }
            }
        }
    }
    return failures;
}

// the landmark radius against the pass over all pairs, bit for bit, at budgets that stop it early
// too; the line 0, 2, 3, 7 needs exactly three candidates (3 at 0, 7, then 3), so a search that wastes one fails;
// a cloud whose squares overflow is refused by both
static int checkRadius(mt19937_64 &random, int &converged)
{
    int failures = 0;
    auto cloud = [](const vector<vector<double>> &rows)
    {
        vector<Point> points;
        for (const auto &row : rows)
        {
            points.emplace_back(row);
        }
        return PointDistances(points);
    };
    auto same = [&](const PointDistances &distances, const string &name)
    {
        double all = distances.getRadius();
        for (int budget : {0, 1, 2, 3, 64})
        {
            auto radius = distances.getRadiusByLandmarks(budget);
            if (radius && bit_cast<uint64_t>(*radius) != bit_cast<uint64_t>(all))
            {
                cout << "radius, " << name << ", budget " << budget << ": " << *radius << " against " << all << endl;
                failures++;
                return;
            }
            converged += budget == 64 && radius.has_value();
        }
    };
    // no points: +0.0, as the pass over all pairs gives
    auto empty = PointDistances(vector<Point>{}).getRadiusByLandmarks(0);
    if (!empty || bit_cast<uint64_t>(*empty) != bit_cast<uint64_t>(0.0))
    {
        cout << "radius, no points: not +0.0" << endl;
        failures++;
    }
    // kept squares read the same doubles
    auto kept = cloud({{0.0, 0.0}, {1.0, ldexp(1.0, -26)}, {1.0, 0.0}});
    kept.keepSquares();
    auto fromKept = kept.getRadiusByLandmarks(64);
    if (!fromKept || bit_cast<uint64_t>(*fromKept) != bit_cast<uint64_t>(kept.getRadius()))
    {
        cout << "radius, kept squares: not the pass over all pairs" << endl;
        failures++;
    }
    auto line = cloud({{0.0}, {2.0}, {3.0}, {7.0}});
    if (line.getRadiusByLandmarks(2) || line.getRadiusByLandmarks(3) != optional<double>(4.0))
    {
        cout << "radius, line 0 2 3 7: not exactly three candidates" << endl;
        failures++;
    }
    vector<pair<string, vector<vector<double>>>> fixtures = {
        {"one point", {{5.0, 1.0}}},
        {"two clusters", {{0.0}, {0.0}, {1.0}, {100.0}}},
        {"ties", {{0.0}, {2.0}, {2.0}, {4.0}}},
        {"ties reversed", {{4.0}, {2.0}, {2.0}, {0.0}}},
        {"square", {{-1.0, -1.0}, {-1.0, 1.0}, {1.0, -1.0}, {1.0, 1.0}}},
        {"subnormal squares", {{0.0}, {ldexp(1.0, -539)}, {ldexp(1.0, -538)}}},
        {"rounding", {{0.0, 0.0}, {1.0, ldexp(1.0, -26)}, {1.0, 0.0}}},
    };
    vector<vector<double>> copies(1024, vector<double>{3.0, 3.0, 3.0});
    fixtures.emplace_back("coincident", copies);
    vector<vector<double>> polygon;
    for (int i = 0; i < 256; i++)
    {
        polygon.push_back({cos(2 * numbers::pi * i / 256), sin(2 * numbers::pi * i / 256)});
    }
    fixtures.emplace_back("256-gon", polygon);
    normal_distribution<double> gauss;
    vector<vector<double>> sphere;
    for (int i = 0; i < 500; i++)
    {
        double x = gauss(random), y = gauss(random), z = gauss(random);
        double norm = sqrt(x * x + y * y + z * z);
        sphere.push_back({x / norm, y / norm, z / norm});
    }
    fixtures.emplace_back("sphere", sphere);
    for (const auto &[name, rows] : fixtures)
    {
        same(cloud(rows), name);
    }
    for (int round = 0; round < 300 && failures < 5; round++)
    {
        int n = 1 + static_cast<int>(random() % 300);
        size_t dimension = 1 + random() % 3;
        int kind = static_cast<int>(random() % 5);
        vector<vector<double>> rows;
        for (int i = 0; i < n; i++)
        {
            vector<double> row;
            for (size_t k = 0; k < dimension; k++)
            {
                // ties on a small lattice, a uniform cloud, squares that round to zero, nonzero subnormal squares
                // summed over the axes, and two clusters far apart
                double uniform = static_cast<double>(random() % 1000) / 997.0;
                row.push_back(kind == 0   ? static_cast<double>(random() % 4)
                              : kind == 1 ? uniform
                              : kind == 2 ? ldexp(static_cast<double>(random() % 1024) - 512.0, -1060)
                              : kind == 3 ? ldexp(static_cast<double>(random() % 1024) - 512.0, -546)
                                          : uniform + (i % 3 == 0) * 50.0);
            }
            rows.push_back(row);
        }
        same(cloud(rows), "round " + to_string(round));
    }
    // squares past the largest double: both refuse the cloud
    auto huge = cloud({{1e308}, {-1e308}, {0.0}});
    for (int budget : {64, -1})
    {
        bool refused = false;
        try
        {
            budget < 0 ? huge.getRadius() : huge.getRadiusByLandmarks(budget).value_or(0.0);
        }
        catch (const invalid_argument &)
        {
            refused = true;
        }
        if (!refused)
        {
            cout << "radius, huge coordinates, " << (budget < 0 ? "all pairs" : "landmarks") << ": accepted" << endl;
            failures++;
        }
    }
    return failures;
}

// the h1 pass on a cloud tests an earlier edge by its length: for every edge of the stream, every
// pair must precede it exactly when the sorted stream puts the pair first; lattices make long runs of ties and
// coincident points, and the fixture's two keys round to one length, which the stream orders by key
static int checkPrecedes(mt19937_64 &random)
{
    vector<vector<Point>> clouds;
    vector<vector<double>> fixture = {{0.0, 0.0}, {1.0, ldexp(1.0, -26)}, {1.0, 0.0}};
    sort(fixture.begin(), fixture.end());
    do
    {
        vector<Point> points;
        for (const vector<double> &coords : fixture)
        {
            points.emplace_back(coords);
        }
        clouds.push_back(points);
    } while (next_permutation(fixture.begin(), fixture.end()));
    for (int round = 0; round < 200; round++)
    {
        int n = 2 + static_cast<int>(random() % 14);
        int dimension = 1 + static_cast<int>(random() % 3);
        int span = 1 + static_cast<int>(random() % 3);
        vector<Point> points;
        for (int i = 0; i < n; i++)
        {
            vector<double> coords;
            for (int k = 0; k < dimension; k++)
            {
                // a lattice, or values whose squares round
                int scale = -static_cast<int>(random() % 30);
                coords.push_back(round % 2 ? static_cast<double>(random() % (span + 1))
                                           : ldexp(static_cast<double>(random() % 8), scale));
            }
            points.emplace_back(coords);
        }
        clouds.push_back(points);
    }
    int failures = 0;
    for (size_t c = 0; c < clouds.size(); c++)
    {
        PointDistances distances(clouds[c]);
        vector<pair<double, int64_t>> edges = getExpected(distances, numeric_limits<double>::infinity());
        for (size_t x = 0; x < edges.size(); x++)
        {
            for (size_t y = 0; y < edges.size(); y++)
            {
                Edge pair = Edge::fromKey(edges[y].second, edges[y].first);
                if (ActiveH1::precedes(distances, pair.u, pair.v, edges[x]) != (y < x) ||
                    ActiveH1::precedes(distances, pair.v, pair.u, edges[x]) != (y < x))
                {
                    cout << "cloud " << c << ": edge " << y << " against edge " << x << endl;
                    failures++;
                }
            }
        }
    }
    return failures;
}

// strtod alone, as the reader before from_chars; false where it refused the line
static bool readByStrtod(const string &line, vector<double> &row)
{
    row.clear();
    const char *next = line.c_str();
    const char *last = next + line.size();
    while (true)
    {
        while (next != last && isspace(static_cast<unsigned char>(*next)))
        {
            next++;
        }
        if (next == last)
        {
            return true;
        }
        char *end;
        double value = strtod(next, &end);
        if (end == next || !isfinite(value) || any_of(next, static_cast<const char *>(end), [](char c)
                                                     {
                                                         return c == 'x' || c == 'X';
                                                     }))
        {
            return false;
        }
        row.push_back(value);
        next = end;
    }
}

// from_chars reads the numbers and strtod what it refuses: every line must read to the bits strtod
// alone gave, negative zero and subnormals included, and every line it refused must still be refused
static int checkParse(mt19937_64 &random, int &lines)
{
    vector<string> cases = {"1.5", "+1.5", "-2.25", "1.", ".5", "1E5", "00012", "-0", "+0", "-0.0e0", "1e-400",
                            "-1e-400", "4.9e-324", "2.4703282292062327e-324", "2.2250738585072011e-308",
                            "9007199254740993", "1.00000000000000011102230246251565404236316680908203125",
                            "0.1000000000000000055511151231257827", "1.7976931348623157e308", "1e400", "-1e400",
                            "0x10", "0X1p3", "0x", "1x", "+0x10", "+0X1p3", "inf", "-inf", "nan", "-nan", "infinity", "+-1", "++1", "--1",
                            "1,5", "abc", ".", "+", "-", "e5", "1e", "1e+", "1-2", "1+2", "1e5e5", "1..2",
                            "1 2\t3\r", "  4.5  ", "\v7\f"};
    const string alphabet = "0123456789.eE+-xXinfa \t,";
    for (int k = 0; k < 20000; k++)
    {
        string line;
        if (k % 2)
        {
            int length = 1 + static_cast<int>(random() % 12);
            for (int c = 0; c < length; c++)
            {
                line += alphabet[random() % alphabet.size()];
            }
        }
        else
        {
            // a double of any bits, printed short, whole or with spare digits
            uint64_t bits = random();
            double value = bit_cast<double>(bits);
            const char *formats[] = {"%.17g", "%.6g", "%.25e", "%.40f"};
            char text[512];
            snprintf(text, sizeof(text), formats[random() % 4], value);
            line = text;
        }
        cases.push_back(line);
    }
    int failures = 0;
    streambuf *saved = cout.rdbuf(nullptr);
    for (const string &line : cases)
    {
        vector<double> expected;
        bool accepted = readByStrtod(line, expected);
        vector<double> found;
        bool read = true;
        try
        {
            istringstream input(line + "\n");
            for (const Point &point : Input::loadFromFile(input))
            {
                found = point.coords;
            }
        }
        catch (const invalid_argument &)
        {
            read = false;
        }
        // a line of no numbers is no point, which loadFromFile refuses as an empty file
        if (accepted && expected.empty())
        {
            accepted = false;
        }
        bool same = read == accepted && (!read || found.size() == expected.size());
        for (size_t i = 0; same && read && i < found.size(); i++)
        {
            same = bit_cast<uint64_t>(found[i]) == bit_cast<uint64_t>(expected[i]);
        }
        if (!same)
        {
            cout.rdbuf(saved);
            cout << "parse: '" << line << "' read " << (read ? "" : "not ") << "as strtod " << (accepted ? "" : "not ")
                 << "did" << endl;
            saved = cout.rdbuf(nullptr);
            failures++;
        }
    }
    cout.rdbuf(saved);
    lines = static_cast<int>(cases.size());
    return failures;
}

// clouds of whole numbers: the squares, however they are gone through, against a plain sum; the lengths
// and the radius, to the bit, against PointDistances; and every length in the range of its square
static int checkWhole(mt19937_64 &random, int &found)
{
    int failures = 0;
    int missing = 0;
    // the last word an edge can be
    uint64_t last = Edge::packSquare(numeric_limits<int32_t>::max(), 65534, 65535);
    failures += last >> 32 != 0x7fffffff || (last >> 16 & 0xffff) != 65535 || (last & 0xffff) != 65534;
    for (int round = 0; round < 300; round++)
    {
        int n = 2 + static_cast<int>(random() % 70);
        int dimension = 1 + static_cast<int>(random() % 70);
        int scale = random() % 2 ? 255 : 1;
        int top = round % 5 == 0 ? 1 : 255;
        double off = round % 3 == 0 ? 0.0 : 0x1p-12;
        uniform_real_distribution<double> away(-off, off);
        vector<Point> points;
        for (int i = 0; i < n; i++)
        {
            vector<double> coords;
            for (int k = 0; k < dimension; k++)
            {
                coords.push_back((static_cast<double>(random() % (top + 1)) + away(random)) / scale);
            }
            points.emplace_back(coords);
        }
        auto whole = WholeDistances::find(points);
        if (!whole)
        {
            // a residual can round past the bound
            continue;
        }
        found++;
        PointDistances distances(points);
        vector<double> buffer;
        bool same = whole->size() == n;
        double greatest = 0.0;
        for (int pass = 0; pass < 2; pass++)
        {
            whole->forEachRow([&](int i, const int32_t *row)
                              {
                                  const double *lengths = distances.getRow(i, buffer);
                                  for (int j = 0; j < i; j++)
                                  {
                                      int64_t square = 0;
                                      for (int k = 0; k < dimension; k++)
                                      {
                                          int64_t a = llround(points[i].coords[k] * scale);
                                          int64_t b = llround(points[j].coords[k] * scale);
                                          square += (a - b) * (a - b);
                                      }
                                      auto [least, most] = whole->getRange(row[j]);
                                      same = same && square == row[j] && least <= lengths[j] && lengths[j] <= most;
                                      greatest = max(greatest, lengths[j]);
                                  }
                              });
            // the second pass reads the kept ones
            if (pass == 0)
            {
                whole->keepSquares();
            }
        }
        vector<pair<int, int>> pairs;
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                pairs.emplace_back(random() % 2 ? pair(i, j) : pair(j, i));
            }
        }
        vector<double> lengths(pairs.size());
        whole->getLengths(pairs.data(), pairs.size(), lengths.data());
        for (size_t k = 0; k < pairs.size(); k++)
        {
            auto [i, j] = pairs[k];
            same = same && lengths[k] == distances.getRow(max(i, j), buffer)[min(i, j)];
        }
        optional<double> radius = whole->getRadius();
        // a cloud with many ties is left to doubles
        missing += !radius;
        same = same && (!radius || *radius == distances.getRadius()) && whole->getGreatest() >= greatest;
        if (!same)
        {
            cout << "whole numbers, round " << round << ": differ from the lengths in double" << endl;
            failures++;
        }
    }
    failures += missing > 30;
    // one coordinate of the last point is no whole number
    vector<Point> points(40, Point(vector<double>(20, 3.0)));
    points.back().coords.back() = 0.1234567;
    failures += WholeDistances::find(points).has_value();
    // every square is zero and every length is not: the ranges tell nothing apart, and doubles are left to it
    for (int i = 0; i < 40; i++)
    {
        points[i] = Point(vector<double>{i * 0x1p-25});
    }
    auto blurred = WholeDistances::find(points);
    vector<Point> many;
    for (int i = 0; i < 400; i++)
    {
        many.emplace_back(vector<double>{i * 0x1p-25});
    }
    auto wide = WholeDistances::find(many);
    failures += !blurred || !wide || wide->getRadius().has_value();
    return failures;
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
    int packed = checkPacked(random);
    int sorts = checkSortBucket(random);
    int grids = checkGrid(random);
    int fired = 0;
    int cutoffs = checkCutoff(random, fired);
    int precedes = checkPrecedes(random);
    int lines = 0;
    int parses = checkParse(random, lines);
    int converged = 0;
    int radii = checkRadius(random, converged);
    int found = 0;
    int wholes = checkWhole(random, found);
    cout << cases << " slab cases, " << failures << " failures; 200 shuffled buckets, " << sorts
         << " failures; 120 packed matrices and 300 buckets, " << packed << " failures; 300 grids, " << grids << " failures; 300 cutoffs (" << fired << " below the threshold), "
         << cutoffs << " failures; 206 orders by length, " << precedes << " failures; " << lines << " lines parsed, "
         << parses << " failures; 310 radii (" << converged << " by landmarks), " << radii << " failures; " << found
         << " clouds of whole numbers, " << wholes << " failures" << endl;
    // a certificate that never fires tests nothing
    // a landmark search that never converges tests only the fallback
    failures += packed + sorts + grids + cutoffs + precedes + parses + radii + wholes + (found < 200) + (fired < 100) + (converged < 250);
    return failures ? 1 : 0;
}
