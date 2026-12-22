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
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#ifndef HOMOLOGY_NO_MAIN
#include <exception>
#include <fstream>
#include <initializer_list>
#endif

using namespace std;

class Point
{
public:
    vector<double> coords;

    Point(const vector<double> &coords)
    {
        this->coords = coords;
    }
};

class Simplex
{
public:
    double birth_time;
    int dimension;
    vector<int> vertices;
    int64_t index = -1;

    Simplex(double birth_time, int dimension, vector<int> vertices)
    {
        this->birth_time = birth_time;
        this->dimension = dimension;
        this->vertices = std::move(vertices);
    }
};

class Interval
{
public:
    int dimension;
    double birth;
    double death;
    int birth_simplex;
    int death_simplex;

    int64_t birth_index;
    int64_t death_index;

    Interval(int dimension, double birth, double death, int birth_simplex, int death_simplex,
             int64_t birth_index = -1, int64_t death_index = -1)
    {
        this->dimension = dimension;
        this->birth = birth;
        this->death = death;
        this->birth_simplex = birth_simplex;
        this->death_simplex = death_simplex;
        this->birth_index = birth_index;
        this->death_index = death_index;
    }
};

class Cycle
{
public:
    Interval interval;
    vector<int> death_vertices;
    vector<array<int, 2>> edges;

    Cycle(const Interval &interval) : interval(interval)
    {
    }
};

class Options
{
public:
    int max_dim = 1;
    optional<double> threshold;
    bool want_cycles = false;
    int short_rings = 0;
    // bytes the streamed h1 pass sizes its slabs by; the live h1 sets and the bars are not counted, so it is a
    // target rather than a hard limit; unset keeps the default slab cap
    optional<size_t> memory_budget;
};

class Edge
{
public:
    int u;
    int v;
    double value;
    int64_t index = -1;

    Edge(int u, int v, double value)
    {
        this->u = u;
        this->v = v;
        this->value = value;
    }

    static int64_t getIndex(int u, int v)
    {
        // the edge index is C(v, 2) + u, for u < v
        return static_cast<int64_t>(v) * (v - 1) / 2 + u;
    }

    // the vertices packed side by side, for u < v: ordered by v, then u, exactly as the index is, but
    // unpacked with two shifts where the index needs a square root
    static int64_t getKey(int u, int v)
    {
        return (static_cast<int64_t>(v) << 32) | static_cast<uint32_t>(u);
    }

    static Edge fromKey(int64_t key, double value)
    {
        int u = static_cast<int>(key & 0xffffffff);
        int v = static_cast<int>(key >> 32);
        Edge edge(u, v, value);
        edge.index = getIndex(u, v);
        return edge;
    }

    // a sorted slab holds an edge as (length, key) or, up to PACKED_VERTICES vertices and with float32 lengths, as
    // one word: the bits of the length, then v, then u, which orders the edges the same way (math.md M64)
    // idea from: Nanda, Perseus after 6.1.0 (commit 9f853f6), a float32 length and an index in one word
    static constexpr int PACKED_VERTICES = 1 << 16;

    static void pack(double value, int u, int v, pair<double, int64_t> &record)
    {
        record = {value, getKey(u, v)};
    }

    static void pack(double value, int u, int v, uint64_t &record)
    {
        // adding 0.0 turns -0.0 into 0.0, which equals it but has the largest bits
        record = static_cast<uint64_t>(bit_cast<uint32_t>(static_cast<float>(value + 0.0))) << 32 |
                 static_cast<uint64_t>(v) << 16 | static_cast<uint64_t>(u);
    }

    // the square of whole numbers in place of the length (WholeDistances)
    static uint64_t packSquare(int32_t square, int u, int v)
    {
        return static_cast<uint64_t>(square) << 32 | static_cast<uint64_t>(v) << 16 | static_cast<uint64_t>(u);
    }

    static const pair<double, int64_t> &unpack(const pair<double, int64_t> &record)
    {
        return record;
    }

    static pair<double, int64_t> unpack(uint64_t record)
    {
        return {bit_cast<float>(static_cast<uint32_t>(record >> 32)), getKey(record & 0xffff, record >> 16 & 0xffff)};
    }

    // inverts getIndex: v is the largest vertex with C(v, 2) <= index
    static Edge fromIndex(int64_t index, double value)
    {
        int64_t v = static_cast<int64_t>((1.0 + sqrt(1.0 + 8.0 * static_cast<double>(index))) / 2.0);
        // the square root is rounded, so correct by at most a step either way
        while (v * (v - 1) / 2 > index)
        {
            v--;
        }
        while ((v + 1) * v / 2 <= index)
        {
            v++;
        }
        Edge edge(static_cast<int>(index - v * (v - 1) / 2), static_cast<int>(v), value);
        edge.index = index;
        return edge;
    }

    static void filter(vector<Edge> &edges, int numberOfVertices, double threshold)
    {
        auto end = edges.begin();
        for (Edge &edge : edges)
        {
            if (edge.u > edge.v)
            {
                swap(edge.u, edge.v);
            }

            if (edge.u < 0 || edge.v >= numberOfVertices || edge.u == edge.v ||
                !isfinite(edge.value) || edge.value < 0)
            {
                throw invalid_argument("invalid edge");
            }

            if (edge.value <= threshold)
            {
                *end++ = edge;
            }
        }
        edges.erase(end, edges.end());

        sort(edges.begin(), edges.end(), [](const Edge &a, const Edge &b)
             {
                 if (a.v != b.v)
                 {
                     return a.v < b.v;
                 }
                 if (a.u != b.u)
                 {
                     return a.u < b.u;
                 }
                 return a.value < b.value;
             });
        edges.erase(unique(edges.begin(), edges.end(), [](const Edge &a, const Edge &b)
                                 {
                                     return a.u == b.u && a.v == b.v;
                                 }), edges.end());
    }
};

class H0Merge
{
public:
    Edge edge;
    int birth_vertex;

    H0Merge(const Edge &edge, int birth_vertex) : edge(edge)
    {
        this->birth_vertex = birth_vertex;
    }
};

class H0Result
{
public:
    vector<Interval> intervals;
    // (value, edge index) pairs, the dimension-one columns as they are, so no copy is needed
    vector<pair<double, int64_t>> candidates;
    vector<H0Merge> merges;
    // the edges withholding started from, or 0 if it did not run
    size_t withheld_from = 0;
};

class BinomialTable
{
public:
    BinomialTable() = default;

    BinomialTable(int n, int64_t maxDim)
    {
        if (n < 0 || maxDim < 0)
        {
            throw invalid_argument("invalid binomial table size");
        }

        number_of_vertices = n;
        int k = maxDim < n ? static_cast<int>(maxDim) + 1 : n;
        if (choose(n, min(k, n / 2)) == -1)
        {
            throw overflow_error("combinatorial simplex indices exceed int64_t for this vertex count and maximum dimension");
        }

        coefficients.resize(static_cast<size_t>(k) + 1);

        // column 0 is all ones, and no index asks for it, so it stays empty
        for (int i = 1; i <= k; i++)
        {
            auto &column = coefficients[i];
            column.resize(static_cast<size_t>(n) + 1);

            for (size_t v = i; v < column.size(); v++)
            {
                column[v] = column[v - 1] + (i == 1 ? 1 : coefficients[i - 1][v - 1]);
            }
        }
    }

    // idea from: Knuth, the art of computer programming vol. 4a (2011)
    int64_t encode(const vector<int> &vertices) const
    {
        if (vertices.empty() || vertices.size() >= coefficients.size())
        {
            throw invalid_argument("simplex dimension outside binomial table");
        }

        int previous = -1;
        int64_t index = 0;

        for (int i = 0; i < static_cast<int>(vertices.size()); i++)
        {
            int vertex = vertices[i];
            if (vertex <= previous || vertex >= number_of_vertices)
            {
                throw invalid_argument("expected sorted, distinct simplex vertices in range");
            }

            index += coefficients[i + 1][vertex];
            previous = vertex;
        }
        return index;
    }

    vector<int> decode(int64_t index, int dim) const
    {
        if (dim < 0 || static_cast<size_t>(dim) + 1 >= coefficients.size() ||
            index < 0 || index >= coefficients[dim + 1][number_of_vertices])
        {
            throw out_of_range("simplex index or dimension outside binomial table");
        }

        vector<int> vertices(dim + 1);
        int end = number_of_vertices;

        for (int i = dim + 1; i > 0; i--)
        {
            const auto &column = coefficients[i];
            auto first = column.begin();
            int vertex = upper_bound(first + i - 1, first + end, index) - first - 1;
            vertices[i - 1] = vertex;
            index -= column[vertex];
            end = vertex;
        }
        return vertices;
    }

    // the vertex and count are already in range during coface enumeration
    int64_t getCoefficient(int vertex, int count) const
    {
        return coefficients[count][vertex];
    }

    static constexpr int64_t choose(int n, int k)
    {
        if (k < 0 || k > n)
        {
            return 0;
        }

        k = min(k, n - k);
        int64_t result = 1;

        // cancel the divisor before multiplying so the check needs no wider integer
        for (int i = 1; i <= k; i++)
        {
            int factor = n - i + 1;
            int divisor = gcd(factor, i);
            result /= i / divisor;
            factor /= divisor;

            if (result > numeric_limits<int64_t>::max() / factor)
            {
                return -1;
            }
            result *= factor;
        }
        return result;
    }

private:
    int number_of_vertices = 0;
    vector<vector<int64_t>> coefficients;
};

static_assert(BinomialTable::choose(10, 3) == 120);

class Input
{
public:
    static vector<Point> loadFromFile(istream &file)
    {
        vector<Point> points;
        string line;

        while (getline(file, line))
        {
            vector<double> coords = readRow(line);

            if (coords.empty())
            {
                continue;
            }
            if (!points.empty() && coords.size() != points.front().coords.size())
            {
                throw invalid_argument("dimension mismatch");
            }

            points.emplace_back(coords);
        }

        if (points.empty())
        {
            throw invalid_argument("no points");
        }

        cout << "number of points loaded: " << points.size() << endl;
        return points;
    }

    static vector<double> loadWeights(istream &file)
    {
        vector<double> weights;
        string line;
        while (getline(file, line))
        {
            auto row = readRow(line);
            if (row.size() != 1)
            {
                throw invalid_argument("expected one weight per line");
            }
            weights.push_back(row.front());
        }
        return weights;
    }

    static vector<Edge> loadEdges(istream &file, int &numberOfVertices)
    {
        vector<Edge> edges;
        string line;
        numberOfVertices = 0;

        constexpr string_view spaces = " \t\r\n\f\v";
        while (getline(file, line))
        {
            int u, v, integerWeight;
            double value;
            string_view row(line);
            auto nextToken = [&]()
            {
                row.remove_prefix(min(row.find_first_not_of(spaces), row.size()));
                auto token = row.substr(0, row.find_first_of(spaces));
                row.remove_prefix(token.size());
                if (token.starts_with('+') && !token.starts_with("+-") && !token.starts_with("++"))
                {
                    token.remove_prefix(1);
                }
                return token;
            };

            row.remove_prefix(min(row.find_first_not_of(spaces), row.size()));
            if (row.empty() || row.front() == '#')
            {
                continue;
            }

            auto readInteger = [](string_view token, int &number)
            {
                const char *end = token.data() + token.size();
                auto parsed = from_chars(token.data(), end, number);
                return parsed.ec == errc{} && parsed.ptr == end;
            };

            if (!readInteger(nextToken(), u) || !readInteger(nextToken(), v))
            {
                throw invalid_argument("invalid edge");
            }

            auto weight = nextToken();
            if (weight.empty() || row.find_first_not_of(spaces) != string_view::npos)
            {
                throw invalid_argument("invalid edge");
            }

            // parse integer weights directly, but preserve the sign of negative zero
            if (weight.front() != '-' && readInteger(weight, integerWeight))
            {
                value = integerWeight;
            }
            else
            {
                // older libc++ has no floating-point from_chars
                char *end;
                value = strtod(weight.data(), &end);
                if (end != weight.data() + weight.size() || weight.find_first_of("xX") != string_view::npos)
                {
                    throw invalid_argument("invalid edge");
                }
            }

            int lastVertex = max(u, v);
            if (u < 0 || v < 0 || u == v || lastVertex == numeric_limits<int>::max() ||
                !isfinite(value) || value < 0)
            {
                throw invalid_argument("invalid edge");
            }

            numberOfVertices = max(numberOfVertices, lastVertex + 1);
            edges.emplace_back(u, v, value);
        }

        return edges;
    }

private:
    friend class DistanceMatrix;

    // a string stream per line cost more than the reduction on a small cloud
    static vector<double> readRow(const string &line)
    {
        vector<double> row;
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
                return row;
            }
            double value = 0.0;
            const char *end = next;
#if defined(__cpp_lib_to_chars)
            // under mingw strtod took most of a run on clouds of 673 coordinates, ten times what from_chars takes
            // and what from_chars refuses, a leading plus or a value out of range, still goes to
            // strtod, so every number reads to the same bits as before in the c locale and the default rounding,
            // which main never changes
            auto parsed = from_chars(next, last, value);
            if (parsed.ec == errc{})
            {
                end = parsed.ptr;
            }
#endif
            if (end == next)
            {
                // older libc++ has no floating-point from_chars; strtod also reads hexadecimal, which streams did
                // not
                char *stop;
                value = strtod(next, &stop);
                end = stop;
                if (any_of(next, end, [](char c)
                           {
                               return c == 'x' || c == 'X';
                           }))
                {
                    throw invalid_argument("invalid number");
                }
            }
            if (end == next || !isfinite(value))
            {
                throw invalid_argument("invalid number");
            }
            row.push_back(value);
            next = end;
        }
    }
};

// the distances of a point cloud, computed a row at a time when asked, so that building the edges needs no
// matrix; weights always go through the matrix
class PointDistances
{
public:
    vector<double> births;

    explicit PointDistances(const vector<Point> &points)
    {
        number_of_vertices = points.size();
        dimension = points.empty() ? 0 : points.front().coords.size();
        // one array per coordinate, so a row is a few loops over contiguous values that vectorise
        coords.resize(static_cast<size_t>(number_of_vertices) * dimension);
        for (int i = 0; i < number_of_vertices; i++)
        {
            if (points[i].coords.size() != dimension)
            {
                throw invalid_argument("dimension mismatch");
            }
            for (size_t k = 0; k < dimension; k++)
            {
                coords[k * number_of_vertices + i] = points[i].coords[k];
            }
        }
    }

    int size() const
    {
        return number_of_vertices;
    }

    // what the input holds while the edges stream
    size_t getBytes() const
    {
        return (coords.capacity() + births.capacity() + squares.capacity()) * sizeof(double);
    }

    // a cloud of few points and many coordinates computed every distance once for the radius, once for the count
    // and once for the fill, at hundreds of steps a pair; when the squared lengths take at most
    // twice the coordinates' memory, (n - 1) / 2 <= 2d, they are kept from one pass, with the same bits
    void keepSquares()
    {
        size_t n = number_of_vertices;
        if (n < 2 || n > 4 * dimension + 1)
        {
            return;
        }
        vector<double> kept;
        kept.reserve(n * (n - 1) / 2);
        vector<double> row;
        for (int i = 0; i < number_of_vertices; i++)
        {
            getSquaredRow(i, row);
            kept.insert(kept.end(), row.begin(), row.end());
        }
        squares = std::move(kept);
    }

    void dropSquares()
    {
        vector<double>().swap(squares);
    }

    // the kept squares as lengths, which leaves none kept
    vector<double> takeLengths()
    {
        vector<double> lengths;
        lengths.swap(squares);
        for (double &value : lengths)
        {
            value = sqrt(value);
        }
        return lengths;
    }

    double get(int i, int) const
    {
        return births.empty() ? 0.0 : births[i];
    }

    // the distances from i to every j < i; the matrix is built from these rows too, so every path sees the same
    // bits whatever floating-point contraction the compiler chose
    const double *getRow(int i, vector<double> &row) const
    {
        getSquaredRow(i, row);
        for (int j = 0; j < i; j++)
        {
            row[j] = sqrt(row[j]);
        }
        return row.data();
    }

    // the enclosing radius from squared distances: a correctly rounded square root never decreases, so the
    // root of the smallest row maximum equals the smallest row maximum of the roots, and n square roots
    // replace n^2 / 2
    double getRadius() const
    {
        if (number_of_vertices == 0)
        {
            return 0.0;
        }
        vector<double> largest(number_of_vertices, 0.0);
        vector<double> row;
        for (int i = 0; i < number_of_vertices; i++)
        {
            getSquaredRow(i, row);
            for (int j = 0; j < i; j++)
            {
                if (!isfinite(row[j]))
                {
                    throw invalid_argument("invalid distance");
                }
                largest[i] = max(largest[i], row[j]);
                largest[j] = max(largest[j], row[j]);
            }
        }
        return sqrt(*min_element(largest.begin(), largest.end()));
    }

    // idea from: Takes and Kosters (2013), eccentricity bounds; the same loop before: Dragan, Habib and Viennot (2018)
    // the enclosing radius from a few full rows, to the bit getRadius's, with no triangle inequality: a landmark f
    // bounds every eccentricity from below, Q(i, f) <= e(i), and a candidate's full row bounds the radius from
    // above; the candidate is the lowest bound, its farthest point the next landmark, which lifts its bound to its
    // eccentricity, so no candidate comes twice; it reads only those rows, so the caller must know
    // every square is finite (PointGrid::isSafe); nothing once budget candidates leave the bounds apart
    optional<double> getRadiusByLandmarks(int budget) const
    {
        int n = number_of_vertices;
        if (n == 0)
        {
            return 0.0;
        }
        vector<double> lower(n, 0.0);
        vector<double> row;
        double upper = numeric_limits<double>::infinity();
        for (int round = 0;; round++)
        {
            int c = static_cast<int>(min_element(lower.begin(), lower.end()) - lower.begin());
            if (lower[c] >= upper)
            {
                return sqrt(upper);
            }
            if (round == budget)
            {
                return nullopt;
            }
            getFullRow(c, row);
            int f = static_cast<int>(max_element(row.begin(), row.end()) - row.begin());
            upper = min(upper, row[f]);
            getFullRow(f, row);
            for (int i = 0; i < n; i++)
            {
                lower[i] = max(lower[i], row[i]);
            }
        }
    }

    // a cloud's distances are computed in double
    static const float *getFloats(int)
    {
        return nullptr;
    }

    // keys order the pairs as the distances do, and are cheaper: here the squared distances, whose square
    // root, correctly rounded, never decreases
    const double *getKeyRow(int i, vector<double> &row) const
    {
        getSquaredRow(i, row);
        return row.data();
    }

    static double getValue(double key)
    {
        return sqrt(key);
    }

    size_t getDimension() const
    {
        return dimension;
    }

    // the values of one coordinate, by vertex
    const double *getAxis(size_t k) const
    {
        return &coords[k * number_of_vertices];
    }

    // one step of a squared length; every path that computes or bounds a key uses it, so all see the same bits
    static double addSquare(double sum, double diff)
    {
        // fused or not by the code rather than by the compiler, which may choose differently in each inlined
        // copy: the count and fill passes over the edges must see the same bits
#if defined(__FP_FAST_FMA)
        return fma(diff, diff, sum);
#else
        return sum + diff * diff;
#endif
    }

private:
    int number_of_vertices;
    size_t dimension;
    vector<double> coords;
    // row i of the squared lengths starts at i (i - 1) / 2, or empty (keepSquares)
    vector<double> squares;

    // the squared lengths from c to every vertex, 0 at c: each entry is the one getSquaredRow gives in the row of
    // the later end, the same differences summed in the same order
    void getFullRow(int c, vector<double> &row) const
    {
        row.assign(number_of_vertices, 0.0);
        for (size_t k = 0; k < dimension; k++)
        {
            const double *values = &coords[k * number_of_vertices];
            double own = values[c];
            for (int j = 0; j < c; j++)
            {
                row[j] = addSquare(row[j], values[j] - own);
            }
            for (int j = c + 1; j < number_of_vertices; j++)
            {
                row[j] = addSquare(row[j], own - values[j]);
            }
        }
        for (double value : row)
        {
            if (!isfinite(value))
            {
                throw invalid_argument("invalid distance");
            }
        }
    }

    void getSquaredRow(int i, vector<double> &row) const
    {
        if (!squares.empty())
        {
            auto first = squares.begin() + static_cast<size_t>(i) * (i - 1) / 2;
            row.assign(first, first + i);
            return;
        }
        row.assign(i, 0.0);
        for (size_t k = 0; k < dimension; k++)
        {
            const double *values = &coords[k * number_of_vertices];
            double own = values[i];
            for (int j = 0; j < i; j++)
            {
                row[j] = addSquare(row[j], values[j] - own);
            }
        }
    }
};

// whole numbers over a small scale, as pixels are (k / 255, printed with a few decimals): their exact squares cost a
// fraction of a length in double and bound it from both sides (math.md M69 to M73)
class WholeDistances
{
public:
    // none: weights always go through the matrix
    vector<double> births;

    // nothing if some coordinate is not such a number; the points must outlive the object
    static optional<WholeDistances> find(const vector<Point> &points)
    {
        // the value that no scale before fitted
        double odd = 0.0;
        for (int scale : {1, 255})
        {
            WholeDistances distances(points, scale);
            if (distances.read(odd))
            {
                return distances;
            }
        }
        return nullopt;
    }

    int size() const
    {
        return n;
    }

    // with the rows one pass holds
    size_t getBytes() const
    {
        return values.capacity() * sizeof(int16_t) + norms.capacity() * sizeof(int32_t) +
               triangle.capacity() * sizeof(int32_t) + static_cast<size_t>(ROWS) * (n + 1) * sizeof(int32_t);
    }

    static const float *getFloats(int)
    {
        return nullptr;
    }

    // the squares of all pairs, kept until dropSquares
    void keepSquares()
    {
        triangle.reserve(static_cast<size_t>(n) * (n - 1) / 2);
        forEachRow([&](int i, const int32_t *row)
                   {
                       triangle.insert(triangle.end(), row, row + i);
                   });
    }

    void dropSquares()
    {
        vector<int32_t>().swap(triangle);
    }

    void release()
    {
        dropSquares();
        vector<int16_t>().swap(values);
    }

    // calls visit(i, row) for every i in order, where row[j] is the square of the pair ij for j < i
    template <class Visit>
    void forEachRow(Visit visit) const
    {
        if (!triangle.empty())
        {
            const int32_t *row = triangle.data();
            for (int i = 0; i < n; i++)
            {
                visit(i, row);
                row += i;
            }
            return;
        }
        // a few rows at once against tiles of the others, so that both stay in cache
        vector<int32_t> rows(static_cast<size_t>(ROWS) * (n + 1));
        int tile = max(2, static_cast<int>(TILE_BYTES / (stride * sizeof(int16_t))) & ~1);
        for (int first = 0; first < n; first += ROWS)
        {
            int last = min(first + ROWS, n);
            for (int from = 0; from < last; from += tile)
            {
                int to = min(from + tile, last);
                for (int i = first; i < last; i += 4)
                {
                    // the pairs above the diagonal are computed too and not read
                    for (int j = from; j < to; j += 2)
                    {
                        multiply(i, j, &rows[static_cast<size_t>(i - first) * (n + 1) + j]);
                    }
                }
            }
            for (int i = first; i < last; i++)
            {
                int32_t *row = &rows[static_cast<size_t>(i - first) * (n + 1)];
                for (int j = 0; j < i; j++)
                {
                    row[j] = norms[i] + norms[j] - 2 * row[j];
                }
                visit(i, row);
            }
        }
    }

    // the least and the greatest length a pair of this square can have; neither decreases with the square (M71)
    pair<double, double> getRange(int32_t square) const
    {
        double centre = sqrt(static_cast<double>(square)) * inverse;
        return {max(0.0, centre - slack), centre + slack};
    }

    // the lengths of the pairs as the engine computes them, to the bit
    void getLengths(const pair<int, int> *pairs, size_t count, double *lengths) const
    {
        size_t k = 0;
        for (; k + 8 <= count; k += 8)
        {
            sumSquares<8>(pairs + k, lengths + k);
        }
        for (; k < count; k++)
        {
            sumSquares<1>(pairs + k, lengths + k);
        }
    }

    // whether the ranges are narrow beside a part of the greatest length: else they tell too little apart, as they do
    // where all points are equal
    bool isSharp(size_t parts) const
    {
        double greatest = getGreatest() - slack;
        return greatest > 0.0 && 2.0 * slack * static_cast<double>(parts) <= greatest;
    }

    // about how many pairs are at most as long as the threshold, and how many of them one of parts equal ranges of
    // lengths holds at most, from a few rows
    pair<size_t, size_t> guessEdges(double threshold, size_t parts) const
    {
        double scale = static_cast<double>(parts) / min(threshold, getGreatest());
        // a threshold of zero leaves one range
        scale = isfinite(scale) ? scale : 0.0;
        vector<size_t> sizes(parts, 0);
        int step = max(1, n / SAMPLES);
        size_t rows = 0;
        for (int i = 0; i < n; i += step)
        {
            rows++;
            for (int j = 0; j < n; j++)
            {
                double least = getRange(getSquare(i, j)).first;
                if (j != i && least <= threshold)
                {
                    sizes[static_cast<size_t>(min(least * scale, static_cast<double>(parts - 1)))]++;
                }
            }
        }
        auto toPairs = [&](size_t held)
        {
            return static_cast<size_t>(static_cast<double>(held) / static_cast<double>(rows) * n / 2.0);
        };
        return {toPairs(accumulate(sizes.begin(), sizes.end(), size_t(0))), toPairs(*max_element(sizes.begin(), sizes.end()))};
    }

    // no pair is longer: no distance passes twice the greatest from the first point, so no square four times its own
    double getGreatest() const
    {
        int64_t largest = 0;
        for (int i = 1; i < n; i++)
        {
            largest = max<int64_t>(largest, getSquare(0, i));
        }
        return getRange(static_cast<int32_t>(min<int64_t>(4 * largest, numeric_limits<int32_t>::max()))).second;
    }

    // the enclosing radius, to the bit: the greatest square of a row bounds its greatest length from below, so few
    // rows can hold the radius, and few pairs of a row its greatest length (M72); nothing if the ranges are too wide for
    // that, as doubles are then the shorter way
    optional<double> getRadius() const
    {
        if (n < 2)
        {
            return 0.0;
        }
        vector<int32_t> largest(n, 0);
        forEachRow([&](int i, const int32_t *row)
                   {
                       int32_t own = 0;
                       for (int j = 0; j < i; j++)
                       {
                           own = max(own, row[j]);
                           largest[j] = max(largest[j], row[j]);
                       }
                       largest[i] = max(largest[i], own);
                   });
        vector<int> order(n);
        iota(order.begin(), order.end(), 0);
        sort(order.begin(), order.end(), [&](int a, int b)
             {
                 return largest[a] < largest[b];
             });
        double best = numeric_limits<double>::infinity();
        size_t left = static_cast<size_t>(n) * n / 16 + 16 * static_cast<size_t>(n);
        // a row of squares computed again costs about an eighth of one in double
        size_t row = triangle.empty() ? n / 8 : 0;
        vector<pair<int, int>> pairs;
        vector<double> lengths;
        for (int i : order)
        {
            double least = getRange(largest[i]).first;
            if (least >= best)
            {
                break;
            }
            pairs.clear();
            for (int j = 0; j < n; j++)
            {
                if (j != i && getRange(findSquare(i, j)).second >= least)
                {
                    pairs.emplace_back(i, j);
                }
            }
            if (pairs.size() + row > left)
            {
                return nullopt;
            }
            left -= pairs.size() + row;
            lengths.resize(pairs.size());
            getLengths(pairs.data(), pairs.size(), lengths.data());
            best = min(best, *max_element(lengths.begin(), lengths.end()));
        }
        return best;
    }

private:
    static constexpr int ROWS = 16;
    static constexpr int SAMPLES = 32;
    static constexpr size_t TILE_BYTES = 1 << 17;
    const vector<Point> *points;
    int n;
    size_t dimension;
    size_t stride;
    int scale;
    double inverse;
    // half the width of a range (M71)
    double slack = 0.0;
    vector<int16_t> values;
    vector<int32_t> norms;
    vector<int32_t> triangle;

    WholeDistances(const vector<Point> &points, int scale)
    {
        this->points = &points;
        this->scale = scale;
        n = static_cast<int>(points.size());
        dimension = points.empty() ? 0 : points.front().coords.size();
        stride = (dimension + 15) / 16 * 16;
        inverse = 1.0 / scale;
    }

    // the whole numbers and the slack; false if a coordinate is too far from a whole number over the scale
    bool read(double &odd)
    {
        double error = 0.0;
        int largest = 0;
        auto check = [&](double value, int16_t &whole)
        {
            // the bounds keep every square, sum and difference of the engine normal and finite (M70)
            if (value != 0.0 && !(fabs(value) >= 0x1p-458 && fabs(value) * scale <= 32767.0))
            {
                return false;
            }
            double nearest = nearbyint(value * scale);
            whole = static_cast<int16_t>(nearest);
            largest = max(largest, abs(static_cast<int>(whole)));
            error = max(error, fabs(fma(static_cast<double>(scale), value, -nearest)));
            return error <= MAX_ERROR;
        };
        int16_t unused;
        if (!check(odd, unused))
        {
            return false;
        }
        // three points tell most clouds apart before anything is allocated
        for (int i : {0, n / 2, n - 1})
        {
            for (double value : (*points)[i].coords)
            {
                if (!check(value, unused))
                {
                    odd = value;
                    return false;
                }
            }
        }
        values.assign(static_cast<size_t>(n) * stride, 0);
        norms.assign(n, 0);
        for (int i = 0; i < n; i++)
        {
            const vector<double> &coords = (*points)[i].coords;
            if (coords.size() != dimension)
            {
                return false;
            }
            for (size_t k = 0; k < dimension; k++)
            {
                if (!check(coords[k], values[i * stride + k]))
                {
                    odd = coords[k];
                    return false;
                }
            }
        }
        // every square, product and sum of them stays below 2^31, and the dimension below 2^29 (M70)
        largest = max(largest, 1);
        if (4.0 * largest * largest * static_cast<double>(dimension) >= 0x1p31)
        {
            return false;
        }
        for (int i = 0; i < n; i++)
        {
            for (size_t k = 0; k < stride; k++)
            {
                int value = values[i * stride + k];
                norms[i] += value * value;
            }
        }
        setSlack(error, largest);
        return true;
    }

    static constexpr double MAX_ERROR = 0x1p-12;

    // (1) of M71, every step rounded up; none for whole numbers themselves, whose lengths are the rounded roots
    void setSlack(double error, int largest)
    {
        if (scale == 1 && error == 0.0)
        {
            return;
        }
        auto up = [](double value)
        {
            return nextafter(value, numeric_limits<double>::infinity());
        };
        double unit = 0x1p-53;
        double root = up(sqrt(static_cast<double>(dimension)));
        double residual = error == 0.0 ? 0.0 : up(up(error) / scale);
        double rounds = static_cast<double>((dimension + 5) / 2);
        double farthest = up(up(2.0 * largest * root) / scale);
        double moved = up(up(2.0 * root) * residual);
        double rounded = up((rounds + 17.0 / 8.0) * unit * farthest);
        slack = up(up(moved + rounded) / (1.0 - rounds * unit));
    }

    // from the kept ones if there are any
    int32_t findSquare(int i, int j) const
    {
        if (triangle.empty())
        {
            return getSquare(i, j);
        }
        size_t later = max(i, j);
        return triangle[later * (later - 1) / 2 + min(i, j)];
    }

    int32_t getSquare(int i, int j) const
    {
        const int16_t *a = &values[i * stride];
        const int16_t *b = &values[j * stride];
        int32_t product = 0;
        for (size_t k = 0; k < stride; k++)
        {
            product += a[k] * b[k];
        }
        return norms[i] + norms[j] - 2 * product;
    }

    // the products of the rows i to i + 3 with j and j + 1, rows past the last read as the last; out is where that of i
    // and j goes, and each next row n + 1 further
    void multiply(int i, int j, int32_t *out) const
    {
        const int16_t *a = &values[i * stride];
        const int16_t *b = &values[min(i + 1, n - 1) * stride];
        const int16_t *c = &values[min(i + 2, n - 1) * stride];
        const int16_t *d = &values[min(i + 3, n - 1) * stride];
        const int16_t *x = &values[j * stride];
        const int16_t *y = &values[min(j + 1, n - 1) * stride];
        int32_t ax = 0, ay = 0, bx = 0, by = 0, cx = 0, cy = 0, dx = 0, dy = 0;
        for (size_t k = 0; k < stride; k++)
        {
            ax += a[k] * x[k];
            ay += a[k] * y[k];
            bx += b[k] * x[k];
            by += b[k] * y[k];
            cx += c[k] * x[k];
            cy += c[k] * y[k];
            dx += d[k] * x[k];
            dy += d[k] * y[k];
        }
        size_t row = n + 1;
        out[0] = ax;
        out[1] = ay;
        out[row] = bx;
        out[row + 1] = by;
        out[2 * row] = cx;
        out[2 * row + 1] = cy;
        out[3 * row] = dx;
        out[3 * row + 1] = dy;
    }

    // side by side, as the additions of one pair wait for each other; axis after axis, as PointDistances does
    template <size_t Count>
    void sumSquares(const pair<int, int> *pairs, double *lengths) const
    {
        array<const double *, Count> from;
        array<const double *, Count> to;
        array<double, Count> sums = {};
        for (size_t p = 0; p < Count; p++)
        {
            from[p] = (*points)[pairs[p].first].coords.data();
            to[p] = (*points)[pairs[p].second].coords.data();
        }
        for (size_t k = 0; k < dimension; k++)
        {
            for (size_t p = 0; p < Count; p++)
            {
                sums[p] = PointDistances::addSquare(sums[p], from[p][k] - to[p][k]);
            }
        }
        for (size_t p = 0; p < Count; p++)
        {
            lengths[p] = sqrt(sums[p]);
        }
    }
};

// idea from: Bentley, fixed-radius near neighbours (1975), cells of points; Wang, Yu, Gu, Shun, MemoGFK (2021),
// skipping the cell pairs whose distance bounds miss a band of lengths
// the points of a cloud of at most three coordinates, sorted into cells, so that a pass over the pairs whose
// key lies in a range skips the cell offsets that cannot hold one; the bounds are on the computed keys, so
// the pass visits exactly the pairs a scan of every row would
class PointGrid
{
public:
    static constexpr size_t MAX_DIMENSION = 3;
    // the bound tables cost the square of the cells on an axis
    static constexpr int MAX_SIDE = 1024;
    // the checked builds stream small inputs through many slabs; they take the grid on every slab, in cells
    // small enough to be many
#if defined(HOMOLOGY_SLAB_EDGES)
    static constexpr int CELL_POINTS = 2;
    static constexpr int MIN_POINTS = 2;
    static constexpr double MAX_SHARE = 1.0;
#else
    // measured on cube 32,000: 2 points a cell fill in 17.8 s, 4 in 15.3, 16 in 13.7, 128 in
    // 16.7; fewer cells mean longer runs of points for the scan, more mean fewer pairs outside the range
    static constexpr int CELL_POINTS = 16;
    static constexpr int MIN_POINTS = 64 * CELL_POINTS;
    // a candidate costs the grid's scan about twice what a pair costs the row scan, so above this share of the
    // pairs a slab reads every row instead
    static constexpr double MAX_SHARE = 0.5;
#endif
    // the cuts of a cell on each axis for the cover radius: a piece's bound exceeds the true radius by at most
    // the piece's diagonal, a quarter of the cell's, and 4^3 pieces per cell keep the work at 64 bounds a
    // candidate (section 1.16)
    static constexpr int PIECES = 4;

    // a grid only pays when the cells are many and the dimension low
    static bool isUseful(const PointDistances &distances)
    {
        size_t dimension = distances.getDimension();
        return dimension >= 1 && dimension <= MAX_DIMENSION && distances.size() >= MIN_POINTS;
    }

    // at most what a grid of the points holds: their coordinates and numbers in cell order, a row of keys and
    // hits, the cell of each point and two arrays of cell starts while it is built, the bound tables, and the
    // offset runs of one slab, fewer than four per cell; the cells are at most 2^3 times the target (below)
    static size_t getBytes(const PointDistances &distances)
    {
        if (!isUseful(distances))
        {
            return 0;
        }
        size_t n = distances.size();
        size_t cells = (1 << MAX_DIMENSION) * max<size_t>(1, n / CELL_POINTS);
        return n * (distances.getDimension() * sizeof(double) + sizeof(int) + sizeof(double) + 2 * sizeof(int)) +
               (cells + 1) * 2 * sizeof(int) + MAX_DIMENSION * MAX_SIDE * 4 * sizeof(double) +
               4 * cells * sizeof(array<int, 4>);
    }

    explicit PointGrid(const PointDistances &distances, int cellPoints = CELL_POINTS)
    {
        number_of_vertices = distances.size();
        dimension = distances.getDimension();
        int n = number_of_vertices;
        lowest.fill(0.0);
        highest.fill(0.0);
        array<double, MAX_DIMENSION> extent = {};
        for (size_t k = 0; k < dimension && n > 0; k++)
        {
            auto [low, high] = minmax_element(distances.getAxis(k), distances.getAxis(k) + n);
            lowest[k] = *low;
            highest[k] = *high;
            extent[k] = *high - *low;
        }
        // cubic cells of about cellPoints points each, over the axes at least one cell wide: a narrower axis would
        // multiply the cells without spreading the points, so it gets one cell and the side is found again
        // without it; each wide axis then has at most twice its share of cells, so the cells are at most 2^3
        // times the target; logarithms keep the volume of far-apart scales finite
        double cells = max(1.0, static_cast<double>(n) / cellPoints);
        array<bool, MAX_DIMENSION> wide = {};
        for (size_t k = 0; k < dimension; k++)
        {
            wide[k] = extent[k] > 0.0 && isfinite(extent[k]);
        }
        double side = 0.0;
        for (bool narrowed = true; narrowed;)
        {
            narrowed = false;
            double logVolume = 0.0;
            int spread = 0;
            for (size_t k = 0; k < dimension; k++)
            {
                if (wide[k])
                {
                    logVolume += log(extent[k]);
                    spread++;
                }
            }
            side = spread > 0 ? exp((logVolume - log(cells)) / spread) : 0.0;
            for (size_t k = 0; k < dimension; k++)
            {
                if (wide[k] && !(side > 0.0 && isfinite(side) && extent[k] >= side))
                {
                    wide[k] = false;
                    narrowed = true;
                }
            }
        }
        array<double, MAX_DIMENSION> scale = {};
        sides.fill(1);
        for (size_t k = 0; k < dimension; k++)
        {
            if (wide[k])
            {
                sides[k] = static_cast<int>(clamp(ceil(extent[k] / side), 1.0, 1.0 * MAX_SIDE));
                scale[k] = sides[k] / extent[k];
                // a tiny extent can make the scale infinite, and 0 times it undefined: one cell instead
                if (!isfinite(scale[k]))
                {
                    sides[k] = 1;
                    scale[k] = 0.0;
                }
            }
        }
        // cells in row order, the last axis fastest, so a run of cells along it is a run of points
        size_t count = static_cast<size_t>(sides[0]) * sides[1] * sides[2];
        vector<int> cellOf(n);
        starts.assign(count + 1, 0);
        for (int v = 0; v < n; v++)
        {
            array<int, MAX_DIMENSION> at = {};
            for (size_t k = 0; k < dimension; k++)
            {
                // never decreases as the coordinate grows: every step rounds monotonically
                at[k] = min(sides[k] - 1, static_cast<int>((distances.getAxis(k)[v] - lowest[k]) * scale[k]));
            }
            cellOf[v] = (at[0] * sides[1] + at[1]) * sides[2] + at[2];
            starts[cellOf[v] + 1]++;
        }
        for (size_t c = 0; c < count; c++)
        {
            starts[c + 1] += starts[c];
        }
        vertices.resize(n);
        {
            vector<int> next(starts.begin(), starts.end() - 1);
            for (int v = 0; v < n; v++)
            {
                vertices[next[cellOf[v]]++] = v;
            }
        }
        coords.resize(static_cast<size_t>(n) * dimension);
        for (size_t k = 0; k < dimension; k++)
        {
            const double *axis = distances.getAxis(k);
            for (int p = 0; p < n; p++)
            {
                coords[k * n + p] = axis[vertices[p]];
            }
        }
        // per axis and per distance d between slices, the least and greatest computed difference of a pair of
        // points d slices apart: the slices are ordered, and rounding never reverses an order, so these bound
        // the difference the key computes for every such pair
        for (size_t k = 0; k < MAX_DIMENSION; k++)
        {
            int slices = sides[k];
            vector<double> low(slices, numeric_limits<double>::infinity());
            vector<double> high(slices, -numeric_limits<double>::infinity());
            if (k < dimension)
            {
                for (size_t c = 0; c < count; c++)
                {
                    int slice = getSlice(c, k);
                    for (int p = starts[c]; p < starts[c + 1]; p++)
                    {
                        low[slice] = min(low[slice], coords[k * n + p]);
                        high[slice] = max(high[slice], coords[k * n + p]);
                    }
                }
            }
            else
            {
                low[0] = 0.0;
                high[0] = 0.0;
            }
            gaps[k].assign(slices, numeric_limits<double>::infinity());
            spans[k].assign(slices, 0.0);
            for (int d = 0; d < slices; d++)
            {
                for (int c = 0; c + d < slices; c++)
                {
                    if (low[c] <= high[c] && low[c + d] <= high[c + d])
                    {
                        gaps[k][d] = min(gaps[k][d], d == 0 ? 0.0 : max(0.0, low[c + d] - high[c]));
                        spans[k][d] = max(spans[k][d], high[c + d] - low[c]);
                    }
                }
            }
        }
        keys.resize(n);
        hits.resize(n);
    }

    // idea from: Smith, Kurlin (2022), Proposition 3.1, an edge with a point closer to both its ends
    // a length past which every edge (u, v) has a point w with (u, w) and (v, w) both strictly shorter, as the
    // engine computes them, or infinity: the point nearest the midpoint lies within the cover radius r of it,
    // so both are shorter once the edge is longer than 2 r, and the margins take in the rounding of every
    // computed length (section 1.16); up to degree k >= 2 the end of section 1.21 instead, (r + 2 e) / (1 - J_k)
    // with J_k the jung constant of a k-simplex rounded up, past which no class of degree k or less is alive
    // idea from: Jung (1901), the smallest ball around a set of given diameter
    double getCutoff(double threshold, int degree = 1) const
    {
        // the largest distance between two points is at most the sum of the extents, and a computed length errs
        // by under 4 units in the last place of that, and by under 1e-161 where squares underflow
        double reach = 0.0;
        for (size_t k = 0; k < dimension; k++)
        {
            reach += highest[k] - lowest[k];
        }
        double error = reach * 1e-13 + 1e-150;
        // 1 - J_k is exact, as J_k lies in [1/2, 1), and for k = 1 these are the 2 r + 4 e of the h1 end to the bit
        double jung = degree == 1 ? 0.5 : sqrt(degree / (2.0 * degree + 2.0)) * (1 + 1e-12);
        double scale = 1 / (1 - jung);
        double radius = getCoverRadius((threshold - 2 * scale * error) / scale);
        double cutoff = (radius + 2 * error) * scale * (1 + 1e-12);
        return cutoff < threshold ? cutoff : numeric_limits<double>::infinity();
    }

    // whether every coordinate is finite and the extents sum below 1e150, so that every squared length, at most the
    // square of that sum, is finite: the radius and the count check each distance, which a certified cloud skips,
    // and the grid's cells need finite extents
    static bool isSafe(const PointDistances &distances)
    {
        double reach = 0.0;
        for (size_t k = 0; k < distances.getDimension(); k++)
        {
            const double *axis = distances.getAxis(k);
            double low = numeric_limits<double>::infinity();
            double high = -low;
            for (int v = 0; v < distances.size(); v++)
            {
                if (!isfinite(axis[v]))
                {
                    return false;
                }
                low = min(low, axis[v]);
                high = max(high, axis[v]);
            }
            reach += high - low;
        }
        return reach < 1e150;
    }

    // at most the enclosing radius as the engine computes it: two points lie the widest extent apart on its axis,
    // so every point is at least half that from one of them, and the margins take in the rounding of that length
    // (and of squares that underflow)
    double getRadiusBound() const
    {
        double widest = 0.0;
        for (size_t k = 0; k < dimension; k++)
        {
            widest = max(widest, highest[k] - lowest[k]);
        }
        return widest / 2 * (1 - 1e-12) - 1e-150;
    }

    // at most the distance from any point of the bounding box to its nearest input point, or infinity once that
    // would pass limit: each cell is cut into pieces, and a piece is bounded by its farthest corner from the best
    // point in the cells around it; the cuts chain from the lowest coordinate to the highest, so the pieces
    // cover the box however the cuts round, and the result is inflated past the rounding of its own sums
    double getCoverRadius(double limit) const
    {
        if (!(limit > 0.0))
        {
            return numeric_limits<double>::infinity();
        }
        int n = number_of_vertices;
        array<int, MAX_DIMENSION> pieces = {};
        array<vector<double>, MAX_DIMENSION> cuts;
        for (size_t k = 0; k < MAX_DIMENSION; k++)
        {
            double extent = highest[k] - lowest[k];
            if (!isfinite(extent))
            {
                return numeric_limits<double>::infinity();
            }
            pieces[k] = extent > 0.0 ? sides[k] * PIECES : 1;
            cuts[k].resize(pieces[k] + 1);
            for (int j = 0; j <= pieces[k]; j++)
            {
                cuts[k][j] = j == pieces[k] ? highest[k] : lowest[k] + j * (extent / pieces[k]);
            }
        }
        // while no search widens, a point is a candidate in at most 27 cells, for at most 64 pieces each, and a
        // cell probes at most 9 rows, with at most 8 n cells: 5,256 n units in all, under half the budget, so a
        // search that has to widen far (dense clusters with empty space between) gives up instead of rereading
        // the clusters for every cell; a floor of about a millisecond keeps the cutoff of small clouds,
        // whose few cells often all have to widen
        size_t budget = size_t(2) * 64 * 27 * MAX_DIMENSION * n + (size_t(1) << 20);
        size_t work = 0;
        double worst = 0.0;
        double bound = limit * limit;
        array<vector<double>, MAX_DIMENSION> near;
        vector<double> sums;
        array<int, MAX_DIMENSION> at = {};
        for (at[0] = 0; at[0] < sides[0]; at[0]++)
        {
            for (at[1] = 0; at[1] < sides[1]; at[1]++)
            {
                for (at[2] = 0; at[2] < sides[2]; at[2]++)
                {
                    // the cells within one step on each axis, widened a step at a time until they hold a point:
                    // a far point gives a bound past the limit, so an empty region ends the search early
                    size_t count = 0;
                    for (int ring = 1; count == 0; ring++)
                    {
                        if (ring > max({sides[0], sides[1], sides[2]}))
                        {
                            return numeric_limits<double>::infinity();
                        }
                        for (size_t k = 0; k < dimension; k++)
                        {
                            near[k].clear();
                        }
                        for (int bx = max(at[0] - ring, 0); bx <= min(at[0] + ring, sides[0] - 1); bx++)
                        {
                            for (int by = max(at[1] - ring, 0); by <= min(at[1] + ring, sides[1] - 1); by++)
                            {
                                work++;
                                int row = (bx * sides[1] + by) * sides[2];
                                int begin = starts[row + max(at[2] - ring, 0)];
                                int end = starts[row + min(at[2] + ring, sides[2] - 1) + 1];
                                for (size_t k = 0; k < dimension; k++)
                                {
                                    near[k].insert(near[k].end(), coords.begin() + k * n + begin,
                                                   coords.begin() + k * n + end);
                                }
                            }
                        }
                        count = near[0].size();
                        if (work > budget)
                        {
                            return numeric_limits<double>::infinity();
                        }
                    }
                    sums.resize(count);
                    // the pieces of this cell: all of its slice on an axis with an extent, the one piece otherwise
                    array<int, MAX_DIMENSION> first = {};
                    array<int, MAX_DIMENSION> last = {};
                    for (size_t k = 0; k < MAX_DIMENSION; k++)
                    {
                        first[k] = pieces[k] == 1 ? 0 : at[k] * PIECES;
                        last[k] = pieces[k] == 1 ? 1 : first[k] + PIECES;
                    }
                    array<int, MAX_DIMENSION> piece = {};
                    for (piece[0] = first[0]; piece[0] < last[0]; piece[0]++)
                    {
                        for (piece[1] = first[1]; piece[1] < last[1]; piece[1]++)
                        {
                            for (piece[2] = first[2]; piece[2] < last[2]; piece[2]++)
                            {
                                work += count * dimension;
                                if (work > budget)
                                {
                                    return numeric_limits<double>::infinity();
                                }
                                fill(sums.begin(), sums.end(), 0.0);
                                for (size_t k = 0; k < dimension; k++)
                                {
                                    double low = cuts[k][piece[k]];
                                    double high = cuts[k][piece[k] + 1];
                                    const double *values = near[k].data();
                                    for (size_t q = 0; q < count; q++)
                                    {
                                        double far = max(abs(values[q] - low), abs(values[q] - high));
                                        sums[q] += far * far;
                                    }
                                }
                                worst = max(worst, *min_element(sums.begin(), sums.end()));
                                if (worst > bound)
                                {
                                    return numeric_limits<double>::infinity();
                                }
                            }
                        }
                    }
                }
            }
        }
        return sqrt(worst) * (1 + 1e-12) + 1e-150;
    }

    // about the share of all pairs that forEachPair would read for this range, from the cell pairs at each
    // offset as if every cell held as many points
    double getShare(double keyLowest, double keyHighest) const
    {
        double cells = static_cast<double>(sides[0]) * sides[1] * sides[2];
        double read = meets(0, 0, 0, keyLowest, keyHighest) ? cells / 2 : 0.0;
        for (const auto &[dx, dy, from, to] : getRuns(keyLowest, keyHighest))
        {
            for (int dz = from; dz <= to; dz++)
            {
                read += static_cast<double>(sides[0] - dx) * (sides[1] - abs(dy)) * (sides[2] - abs(dz));
            }
        }
        return read / (cells * cells / 2);
    }

    // calls visit(key, i, j), for j < i, on every pair whose key lies in [keyLowest, keyHighest], in no
    // particular order
    template <class Visit>
    void forEachPair(double keyLowest, double keyHighest, Visit visit)
    {
        if (keyHighest < keyLowest)
        {
            return;
        }
        vector<array<int, 4>> runs = getRuns(keyLowest, keyHighest);
        bool within = meets(0, 0, 0, keyLowest, keyHighest);
        for (int ax = 0; ax < sides[0]; ax++)
        {
            for (int ay = 0; ay < sides[1]; ay++)
            {
                for (int az = 0; az < sides[2]; az++)
                {
                    int cell = (ax * sides[1] + ay) * sides[2] + az;
                    int first = starts[cell];
                    int last = starts[cell + 1];
                    if (first == last)
                    {
                        continue;
                    }
                    if (within)
                    {
                        for (int p = first; p + 1 < last; p++)
                        {
                            scan(p, p + 1, last, keyLowest, keyHighest, visit);
                        }
                    }
                    for (const auto &[dx, dy, from, to] : runs)
                    {
                        int bx = ax + dx;
                        int by = ay + dy;
                        int bz = max(az + from, 0);
                        int ez = min(az + to, sides[2] - 1);
                        if (bx >= sides[0] || by < 0 || by >= sides[1] || bz > ez)
                        {
                            continue;
                        }
                        int row = (bx * sides[1] + by) * sides[2];
                        int begin = starts[row + bz];
                        int end = starts[row + ez + 1];
                        for (int p = first; p < last && begin < end; p++)
                        {
                            scan(p, begin, end, keyLowest, keyHighest, visit);
                        }
                    }
                }
            }
        }
    }

private:
    int number_of_vertices;
    size_t dimension;
    array<int, MAX_DIMENSION> sides;
    array<double, MAX_DIMENSION> lowest;
    array<double, MAX_DIMENSION> highest;
    // coordinates in cell order, one array per axis, and the vertex each point was
    vector<double> coords;
    vector<int> vertices;
    vector<int> starts;
    array<vector<double>, MAX_DIMENSION> gaps;
    array<vector<double>, MAX_DIMENSION> spans;
    vector<double> keys;
    vector<int> hits;

    // whether a cell offset's bounds on the key meet the range
    bool meets(int dx, int dy, int dz, double keyLowest, double keyHighest) const
    {
        const int offset[MAX_DIMENSION] = {abs(dx), abs(dy), abs(dz)};
        double least = 0.0;
        double most = 0.0;
        for (size_t k = 0; k < dimension; k++)
        {
            least = PointDistances::addSquare(least, gaps[k][offset[k]]);
            most = PointDistances::addSquare(most, spans[k][offset[k]]);
        }
        return least <= keyHighest && most >= keyLowest;
    }

    // the offsets between distinct cells that meet the range, one half of them so each pair of cells comes
    // once: for each offset on the first two axes, the runs of offsets on the last
    vector<array<int, 4>> getRuns(double keyLowest, double keyHighest) const
    {
        vector<array<int, 4>> runs;
        for (int dx = 0; dx < sides[0]; dx++)
        {
            for (int dy = dx == 0 ? 0 : 1 - sides[1]; dy < sides[1]; dy++)
            {
                int dz = dx == 0 && dy == 0 ? 1 : 1 - sides[2];
                while (dz < sides[2])
                {
                    if (!meets(dx, dy, dz, keyLowest, keyHighest))
                    {
                        dz++;
                        continue;
                    }
                    int first = dz;
                    while (dz < sides[2] && meets(dx, dy, dz, keyLowest, keyHighest))
                    {
                        dz++;
                    }
                    runs.push_back({dx, dy, first, dz - 1});
                }
            }
        }
        return runs;
    }

    int getSlice(size_t cell, size_t k) const
    {
        int c = static_cast<int>(cell);
        int z = c % sides[2];
        int y = c / sides[2] % sides[1];
        int x = c / sides[2] / sides[1];
        return k == 0 ? x : (k == 1 ? y : z);
    }

    // the keys from point p to the points [begin, end), as a row scan computes them: the sign of a difference
    // does not change its square, and the axes add in the same order
    template <class Visit>
    void scan(int p, int begin, int end, double keyLowest, double keyHighest, Visit &visit)
    {
        int n = number_of_vertices;
        int size = end - begin;
        double *row = keys.data();
        fill_n(row, size, 0.0);
        for (size_t k = 0; k < dimension; k++)
        {
            const double *values = &coords[k * n + begin];
            double own = coords[k * n + p];
            for (int q = 0; q < size; q++)
            {
                row[q] = PointDistances::addSquare(row[q], values[q] - own);
            }
        }
        int count = 0;
        for (int q = 0; q < size; q++)
        {
            hits[count] = q;
            count += static_cast<int>(row[q] >= keyLowest) & static_cast<int>(row[q] <= keyHighest);
        }
        int own = vertices[p];
        for (int h = 0; h < count; h++)
        {
            int other = vertices[begin + hits[h]];
            visit(row[hits[h]], max(own, other), min(own, other));
        }
    }
};

class DistanceMatrix
{
public:
    // idea from: Bauer, Ripser (2021), packed distances
    explicit DistanceMatrix(int n)
    {
        if (n < 0)
        {
            throw invalid_argument("invalid vertex count");
        }
        if (static_cast<uint64_t>(static_cast<int64_t>(n) * (n - 1LL) / 2) > distances.max_size())
        {
            throw length_error("distance matrix too large");
        }

        number_of_vertices = n;
        distances.resize(rowStart(n));
    }

    static DistanceMatrix fromPoints(const vector<Point> &points)
    {
        return fromRows(PointDistances(points));
    }

    static DistanceMatrix fromRows(const PointDistances &source)
    {
        DistanceMatrix distanceMatrix(source.size());
        vector<double> buffer;
        for (int i = 0; i < source.size(); i++)
        {
            const double *row = source.getRow(i, buffer);
            copy(row, row + i, distanceMatrix.distances.begin() + rowStart(i));
        }
        return distanceMatrix;
    }

    // kept squared lengths become the matrix in place rather than a second triangle beside them; their roots
    // are getRow's, so the bits agree
    static DistanceMatrix fromSquares(PointDistances &source)
    {
        vector<double> lengths = source.takeLengths();
        if (lengths.empty())
        {
            return fromRows(source);
        }
        DistanceMatrix distanceMatrix(0);
        distanceMatrix.number_of_vertices = source.size();
        distanceMatrix.distances = std::move(lengths);
        return distanceMatrix;
    }

    static DistanceMatrix loadFromFile(istream &file)
    {
        DistanceMatrix distanceMatrix(0);
        string line;

        if (!getline(file, line))
        {
            throw invalid_argument("no distance matrix rows");
        }

        // a first empty row stands for vertex zero when there is no diagonal
        bool hasDiagonal = line.find_first_not_of(" \t\r") != string::npos;
        int n = 0;

        do
        {
            replace(line.begin(), line.end(), ',', ' ');
            auto row = Input::readRow(line);
            if (row.empty())
            {
                continue;
            }

            if (n == numeric_limits<int>::max() || row.size() != static_cast<size_t>(n) + 1)
            {
                throw invalid_argument("expected a lower triangular distance matrix");
            }

            for (double distance : row)
            {
                if (distance < 0)
                {
                    throw invalid_argument("invalid distance");
                }
            }

            hasDiagonal = hasDiagonal && row.back() == 0.0;
            distanceMatrix.distances.insert(distanceMatrix.distances.end(), row.begin(), row.end());
            n++;
        }
        while (getline(file, line));

        if (hasDiagonal && n > 0)
        {
            for (int i = 1; i < n; i++)
            {
                size_t start = rowStart(i);
                for (int j = 0; j < i; j++)
                {
                    distanceMatrix.distances[start + j] = distanceMatrix.distances[start + i + j];
                }
            }
            distanceMatrix.distances.resize(rowStart(n));
        }
        else
        {
            if (n == numeric_limits<int>::max())
            {
                throw length_error("distance matrix too large");
            }
            n++;
        }

        distanceMatrix.number_of_vertices = n;
        return distanceMatrix;
    }

    // idea from: Bauer, Ripser (2021), binary input; the same layout as RedZeD's --lower
    // raw little-endian float32, the lower triangle row by row with no header and no diagonal, so that every
    // engine of a benchmark can read the one file; an empty file is one vertex, as for those two
    static DistanceMatrix loadFromBinary(istream &file)
    {
        static_assert(endian::native == endian::little && numeric_limits<float>::is_iec559 && sizeof(float) == 4);
        file.seekg(0, ios::end);
        streamoff bytes = file.tellg();
        file.seekg(0, ios::beg);
        if (bytes < 0 || !file)
        {
            throw runtime_error("file could not be read");
        }
        if (bytes % static_cast<streamoff>(sizeof(float)) != 0)
        {
            throw invalid_argument("expected a lower triangular distance matrix");
        }
        int64_t m = bytes / static_cast<streamoff>(sizeof(float));
        // the square root is rounded, so correct by a step either way
        int64_t n = static_cast<int64_t>((1.0 + sqrt(1.0 + 8.0 * static_cast<double>(m))) / 2.0);
        while (n > 1 && n * (n - 1) / 2 > m)
        {
            n--;
        }
        while ((n + 1) * n / 2 <= m)
        {
            n++;
        }
        if (n * (n - 1) / 2 != m)
        {
            throw invalid_argument("expected a lower triangular distance matrix");
        }
        if (n > numeric_limits<int>::max())
        {
            throw length_error("distance matrix too large");
        }

        // kept as float32: every float is a double exactly, so widening on reading gives the same bits
        // (math.md M63)
        DistanceMatrix distanceMatrix(0);
        distanceMatrix.number_of_vertices = static_cast<int>(n);
        distanceMatrix.floats.resize(m);
        for (int64_t done = 0; done < m;)
        {
            // checked while still in cache
            int64_t count = min<int64_t>(1 << 16, m - done);
            streamsize wanted = static_cast<streamsize>(count * sizeof(float));
            float *chunk = distanceMatrix.floats.data() + done;
            file.read(reinterpret_cast<char *>(chunk), wanted);
            if (file.gcount() != wanted)
            {
                throw runtime_error("file could not be read");
            }
            for (int64_t k = 0; k < count; k++)
            {
                float value = chunk[k];
                if (!isfinite(value))
                {
                    throw invalid_argument("invalid number");
                }
                if (value < 0)
                {
                    throw invalid_argument("invalid distance");
                }
            }
            done += count;
        }
        return distanceMatrix;
    }

    // idea from: Hickok et al. (2024), Anai et al. (2019), weighted rips with p = 1
    // apply once to raw distances in place, using diameter units (twice the paper's t)
    void applyWeights(span<const double> weights)
    {
        int n = size();
        if (weights.size() != static_cast<size_t>(n))
        {
            throw invalid_argument("expected one weight per vertex");
        }
        bool hasWeight = false;
        for (double weight : weights)
        {
            if (weight < 0 || !isfinite(2 * weight))
            {
                throw invalid_argument("invalid vertex weight");
            }
            hasWeight |= weight != 0.0;
        }
        if (!hasWeight)
        {
            return;
        }

        // a weighted length need not be a float32
        vector<double> transformed(rowStart(n));
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                double value = get(i, j) + weights[i] + weights[j];
                if (!isfinite(value))
                {
                    throw out_of_range("filtration value out of range");
                }
                transformed[rowStart(i) + j] = max({value, 2 * weights[i], 2 * weights[j]});
            }
        }
        births.resize(n);
        transform(weights.begin(), weights.end(), births.begin(), bind_front(multiplies<double>{}, 2.0));
        distances.swap(transformed);
        vector<float>().swap(floats);
    }

    int size() const
    {
        return number_of_vertices;
    }

    // what the input holds while the edges stream
    size_t getBytes() const
    {
        return (distances.capacity() + births.capacity()) * sizeof(double) + floats.capacity() * sizeof(float);
    }

    double get(int i, int j) const
    {
        return floats.empty() ? getAs<double>(i, j) : getAs<float>(i, j);
    }

    // for the many single look-ups of a caller that has asked once what the lengths are: asking at each made dense
    // cohomology 5 to 8% slower
    template <class Length>
    double getAs(int i, int j) const
    {
        if (i == j)
        {
            return births.empty() ? 0.0 : births[i];
        }
        if (i < j)
        {
            swap(i, j);
        }
        if constexpr (is_same_v<Length, float>)
        {
            return floats[rowStart(i) + j];
        }
        else
        {
            return distances[rowStart(i) + j];
        }
    }

    // fill the lower triangle, where i > j
    void set(int i, int j, double distance)
    {
        distances[rowStart(i) + j] = distance;
    }

    // the distances from i to every j < i, which the packed layout already stores in a row; here if they are float32,
    // else from getRow: a copy widened first made the scans of 5,000 points and more 2 to 8% slower
    const float *getFloats(int i) const
    {
        return floats.empty() ? nullptr : floats.data() + rowStart(i);
    }

    const double *getRow(int i, vector<double> &) const
    {
        assert(floats.empty());
        return distances.data() + rowStart(i);
    }

    const double *getKeyRow(int i, vector<double> &buffer) const
    {
        return getRow(i, buffer);
    }

    static double getValue(double key)
    {
        return key;
    }

private:
    friend class Persistence;
    friend class Coboundary;

    int number_of_vertices;
    // one of the two holds the lengths
    vector<double> distances;
    vector<float> floats;
    vector<double> births;

    static size_t rowStart(int i)
    {
        return static_cast<size_t>(static_cast<long long>(i) * (i - 1LL) / 2);
    }
};

class vietorisRips
{
    using Neighbours = vector<pair<int, double>>;

public:
    static vector<Simplex> filter(const vector<vector<double>> &distanceMatrix, const Options &options,
                                  double &threshold, BinomialTable *table = nullptr)
    {
        int n = distanceMatrix.size();
        DistanceMatrix packed(n);

        for (int i = 0; i < n; i++)
        {
            if (static_cast<int>(distanceMatrix[i].size()) != i)
            {
                throw invalid_argument("expected a lower triangular distance matrix without the diagonal");
            }

            for (int j = 0; j < i; j++)
            {
                packed.set(i, j, distanceMatrix[i][j]);
            }
        }

        return filter(packed, options, threshold, table);
    }

    template <class Distances>
    static double getThreshold(const Distances &distanceMatrix, const Options &options)
    {
        int n = distanceMatrix.size();
        vector<double> maxDistance(n, 0.0);
        vector<double> buffer;

        for (int i = 0; i < n; i++)
        {
            maxDistance[i] = distanceMatrix.get(i, i);
            auto scan = [&](const auto *row)
            {
                for (int j = 0; j < i; j++)
                {
                    double distance = row[j];
                    if (!isfinite(distance) || distance < 0)
                    {
                        throw invalid_argument("invalid distance");
                    }

                    maxDistance[i] = max(maxDistance[i], distance);
                    maxDistance[j] = max(maxDistance[j], distance);
                }
            };
            if (const float *floats = distanceMatrix.getFloats(i))
            {
                scan(floats);
            }
            else
            {
                scan(distanceMatrix.getRow(i, buffer));
            }
        }

        // all vertices are born by the time an enclosing vertex makes the flag complex a cone
        double radius = n == 0 ? 0.0 : *min_element(maxDistance.begin(), maxDistance.end());
        double threshold = options.threshold.value_or(radius);

        if (!options.threshold)
        {
            cout << "Enclosing radius " << threshold << endl;
        }

        return threshold;
    }

    static vector<Simplex> filter(const DistanceMatrix &distanceMatrix, const Options &options,
                                  double &threshold, BinomialTable *table = nullptr)
    {
        BinomialTable coefficients(distanceMatrix.size(), options.max_dim + 1LL);
        threshold = getThreshold(distanceMatrix, options);
        int n = distanceMatrix.size();
        vector<Neighbours> neighbours(n);

        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                double distance = distanceMatrix.get(i, j);
                if (distance <= threshold)
                {
                    neighbours[j].emplace_back(i, distance);
                }
            }
        }

        return filterGraph(neighbours, options.max_dim, std::move(coefficients), table, &distanceMatrix, threshold);
    }

    static vector<Simplex> filter(int numberOfVertices, vector<Edge> edges, const Options &options,
                                  double &threshold, BinomialTable *table = nullptr)
    {
        BinomialTable coefficients(numberOfVertices, options.max_dim + 1LL);

        threshold = options.threshold.value_or(numeric_limits<double>::infinity());
        vector<Neighbours> neighbours(numberOfVertices);

        Edge::filter(edges, numberOfVertices, threshold);
        for (const Edge &edge : edges)
        {
            neighbours[edge.u].emplace_back(edge.v, edge.value);
        }

        return filterGraph(neighbours, options.max_dim, std::move(coefficients), table);
    }

private:
    static vector<Simplex> filterGraph(const vector<Neighbours> &neighbours, int maxDim,
                                       BinomialTable coefficients, BinomialTable *table,
                                       const DistanceMatrix *distances = nullptr, double threshold = 0.0)
    {
        if (maxDim < 0)
        {
            throw invalid_argument("invalid maxdim");
        }

        int n = neighbours.size();
        vector<Simplex> filtration;

        for (int i = 0; i < n; i++)
        {
            double birth = distances ? distances->get(i, i) : 0.0;
            if (birth <= threshold)
            {
                vector<int> vertices{i};
                grow(neighbours, neighbours[i], vertices, birth, maxDim, filtration);
            }
        }

        for (Simplex &simplex : filtration)
        {
            simplex.index = coefficients.encode(simplex.vertices);
        }

        sort(filtration.begin(), filtration.end(), [](const Simplex &s1, const Simplex &s2)
             {
                 if (s1.birth_time != s2.birth_time)
                 {
                     return s1.birth_time < s2.birth_time;
                 }
                 if (s1.dimension != s2.dimension)
                 {
                     return s1.dimension < s2.dimension;
                 }
                 return s1.index < s2.index;
             });

        cout << "Filtration done, took " << filtration.size() << " simplices" << endl;

        if (table)
        {
            *table = std::move(coefficients);
        }
        return filtration;
    }

    static void grow(const vector<Neighbours> &neighbours, const Neighbours &candidates,
                     vector<int> &vertices, double birth, int maxDim, vector<Simplex> &filtration)
    {
        int dimension = static_cast<int>(vertices.size()) - 1;
        filtration.emplace_back(birth, dimension, vertices);

        if (dimension > maxDim)
        {
            return;
        }

        int n = candidates.size();

        for (int i = 0; i < n; i++)
        {
            auto [vertex, value] = candidates[i];
            Neighbours next;

            // only keep larger vertices that are neighbours of the whole simplex
            if (dimension < maxDim)
            {
                const auto &list = neighbours[vertex];
                int j = i + 1;
                int k = 0;
                int count = list.size();

                while (j < n && k < count)
                {
                    if (candidates[j].first < list[k].first)
                    {
                        j++;
                    }
                    else if (candidates[j].first > list[k].first)
                    {
                        k++;
                    }
                    else
                    {
                        next.emplace_back(list[k].first, max(candidates[j].second, list[k].second));
                        j++;
                        k++;
                    }
                }
            }

            vertices.push_back(vertex);
            grow(neighbours, next, vertices, max(birth, value), maxDim, filtration);
            vertices.pop_back();
        }
    }
};

class BoundaryMatrix
{
public:
    static vector<vector<int>> getBoundaryMatrix(const vector<Simplex> &filtration, bool wantCycles = false,
                                                 const BinomialTable *table = nullptr)
    {
        int n = filtration.size();
        vector<vector<int>> boundaryMatrix(n);
        int maxDim = 0;
        int lastVertex = -1;

        for (const Simplex &simplex : filtration)
        {
            maxDim = max(maxDim, simplex.dimension);
            lastVertex = max(lastVertex, simplex.vertices.back());
        }

        BinomialTable coefficients;
        if (!table)
        {
            if (lastVertex == numeric_limits<int>::max())
            {
                throw invalid_argument("vertex outside supported range");
            }

            coefficients = BinomialTable(lastVertex + 1, maxDim);
            table = &coefficients;
        }

        // the same index can appear in different dimensions
        vector<unordered_map<int64_t, int>> lookup(maxDim + 1);

        for (int i = 0; i < n; i++)
        {
            const Simplex &simplex = filtration[i];
            if (simplex.dimension == maxDim || (simplex.dimension == 0 && !wantCycles))
            {
                continue;
            }

            int64_t index = simplex.index == -1 ? table->encode(simplex.vertices) : simplex.index;
            lookup[simplex.dimension].emplace(index, i);
        }

        vector<int> face;
        for (int i = 0; i < n; i++)
        {
            const Simplex &simplex = filtration[i];
            // only need edge boundaries for the cycle change of basis
            if (simplex.dimension == 0 || (simplex.dimension == 1 && !wantCycles))
            {
                continue;
            }

            const auto &vertices = simplex.vertices;
            auto &column = boundaryMatrix[i];
            column.reserve(vertices.size());
            face.assign(vertices.begin() + 1, vertices.end());

            for (int j = 0; j < static_cast<int>(vertices.size()); j++)
            {
                column.push_back(lookup[simplex.dimension - 1].at(table->encode(face)));
                if (j < static_cast<int>(face.size()))
                {
                    face[j] = vertices[j];
                }
            }
            sort(column.begin(), column.end());
        }
        return boundaryMatrix;
    }
};

class DisjointSet
{
public:
    DisjointSet(int n, span<const double> births = {}) : parent(n), rank(n), oldest(n), births(births)
    {
        iota(parent.begin(), parent.end(), 0);
        oldest = parent;
    }

    int find(int x)
    {
        if (parent[x] != x)
        {
            parent[x] = find(parent[x]);
        }
        return parent[x];
    }

    int unite(int x, int y)
    {
        int rootX = find(x);
        int rootY = find(y);

        if (rootX == rootY)
        {
            return -1;
        }

        int birth = max(oldest[rootX], oldest[rootY]);
        int survivor = min(oldest[rootX], oldest[rootY]);
        if (!births.empty() && pair(births[birth], birth) < pair(births[survivor], survivor))
        {
            swap(birth, survivor);
        }

        if (rank[rootX] < rank[rootY])
        {
            swap(rootX, rootY);
        }

        parent[rootY] = rootX;
        oldest[rootX] = survivor;

        if (rank[rootX] == rank[rootY])
        {
            rank[rootX]++;
        }

        return birth;
    }

private:
    vector<int> parent;
    vector<int> rank;
    vector<int> oldest;
    span<const double> births;
};

// the edges up to a threshold, counted and histogrammed by length in coarse buckets
class EdgeHistogram
{
public:
    size_t count = 0;
    double largest = 0.0;
    double scale = 0.0;
    vector<size_t> sizes;
    // the lengths counted lie in (above, threshold]: a stream that goes on counts and fills only what is new
    double above = -numeric_limits<double>::infinity();

    // the least length counted of a range that starts at low
    double getFrom(double low) const
    {
        return above >= 0.0 ? max(low, nextafter(above, numeric_limits<double>::infinity())) : low;
    }
};

// the storage of a slab of edges, in bytes: the class planes may begin their lifetime over the edges already
// taken while the edges after them are still read (laid over the elements of a vector, a plane ends the
// lifetime of the array they belong to)
template <class Record>
class SlabStore
{
public:
    static_assert(is_trivially_copy_constructible_v<Record> && is_trivially_destructible_v<Record> &&
                  alignof(Record) <= __STDCPP_DEFAULT_NEW_ALIGNMENT__);

    void reserve(size_t count)
    {
        bytes.reset(new byte[count * sizeof(Record)]);
        capacity = count;
    }

    // count edges from the start, holding what the bytes hold until they are written; bytes never used are set
    // to zero first, as a vector would: that touches new pages in order, where the fill would touch them in
    // scattered order, 1 to 6% slower
    void resize(size_t count)
    {
        assert(count <= capacity);
        if (count > touched)
        {
            fill_n(bytes.get() + touched * sizeof(Record), (count - touched) * sizeof(Record), byte{0});
            touched = count;
        }
        length = count;
        records = renew(0).data();
    }

    // the edges from start to the end made again, with the values their bytes hold, so that what lies before
    // start may hold other objects: memmove creates objects of an implicit-lifetime type in its destination
    // (C++20 [intro.object], [cstring.syn]), and a move of bytes onto themselves compiles to nothing
    span<Record> renew(size_t start)
    {
        if (start == length)
        {
            return {};
        }
        byte *from = bytes.get() + start * sizeof(Record);
        memmove(from, from, (length - start) * sizeof(Record));
        return span(launder(reinterpret_cast<Record *>(from)), length - start);
    }

    byte *getBytes() const
    {
        return bytes.get();
    }

    // until renew is called with a start past zero
    Record *data() const
    {
        return records;
    }

    Record *begin() const
    {
        return records;
    }

    Record *end() const
    {
        return records + length;
    }

    size_t size() const
    {
        return length;
    }

    Record &operator[](size_t i) const
    {
        return records[i];
    }

private:
    unique_ptr<byte[]> bytes;
    Record *records = nullptr;
    size_t capacity = 0;
    size_t length = 0;
    size_t touched = 0;
};

// the pairs (value, key) with low <= (value, key) < high in lexicographic order, which is the filtration's;
// they lie in the coarse buckets [first, last), whole ones unless the slab is part of a single bucket
class EdgeSlab
{
public:
    double low_value = 0.0;
    int64_t low_key = 0;
    double high_value = 0.0;
    int64_t high_key = 0;
    size_t first = 0;
    size_t last = 0;
    size_t size = 0;
};

class Persistence
{
public:
    static vector<Interval> reduction(vector<vector<int>> &B, const vector<Simplex> &filtration,
                                      const Options &options, vector<Cycle> &cycles)
    {
        int n = B.size();
        int topDim = 0;

        for (const Simplex &simplex : filtration)
        {
            topDim = max(topDim, simplex.dimension);
        }

        vector<vector<int>> columns(topDim + 1);

        for (int i = 0; i < n; i++)
        {
            columns[filtration[i].dimension].push_back(i);
        }

        vector<int> lowOfColumn(n, -1);
        vector<int> lowestRowToColumn(n, -1);
        vector<vector<int>> V;
        cycles.clear();

        if (options.want_cycles)
        {
            V.resize(n);
        }

        // idea from: Chen and Kerber (2011), clearing
        for (int dim = topDim; dim >= 2; dim--)
        {
            for (int col : columns[dim])
            {
                if (lowestRowToColumn[col] != -1)
                {
                    B[col].clear();
                    continue;
                }

                int temp_low = getLow(B, col);

                while (temp_low != -1 && lowestRowToColumn[temp_low] != -1)
                {
                    int src = lowestRowToColumn[temp_low];
                    xorColumn(B, src, col);
                    temp_low = getLow(B, col);
                }

                lowOfColumn[col] = temp_low;
                if (temp_low != -1)
                {
                    lowestRowToColumn[temp_low] = col;
                }
            }
        }

        if (topDim >= 1)
        {
            DisjointSet dsu(columns[0].size());
            unordered_map<int, int> vertexOrder;
            for (int i = 0; i < static_cast<int>(columns[0].size()); i++)
            {
                vertexOrder.emplace(filtration[columns[0][i]].vertices[0], i);
            }

            for (int col : columns[1])
            {
                const auto &vertices = filtration[col].vertices;
                int birth = dsu.unite(vertexOrder.at(vertices[0]), vertexOrder.at(vertices[1]));
                if (birth != -1)
                {
                    int row = columns[0][birth];
                    lowOfColumn[col] = row;
                    lowestRowToColumn[row] = col;
                }
            }
        }

        // reduce edge columns only when we need the change of basis for infinite h1
        if (options.want_cycles && options.max_dim >= 1 && topDim >= 1)
        {
            vector<int> edgePivot(n, -1);

            for (int col : columns[1])
            {
                if (lowestRowToColumn[col] != -1)
                {
                    continue;
                }

                V[col].push_back(col);
                int temp_low = getLow(B, col);

                while (temp_low != -1 && edgePivot[temp_low] != -1)
                {
                    int src = edgePivot[temp_low];
                    xorColumn(B, src, col);
                    xorColumn(V, src, col);
                    temp_low = getLow(B, col);
                }

                if (temp_low != -1)
                {
                    edgePivot[temp_low] = col;
                }
            }
        }

        vector<Interval> intervals;

        BinomialTable coefficients;
        if (any_of(filtration.begin(), filtration.end(), [](const Simplex &simplex)
                   {
                       return simplex.index == -1;
                   }))
        {
            int lastVertex = -1;
            for (const Simplex &simplex : filtration)
            {
                lastVertex = max(lastVertex, simplex.vertices.back());
            }
            coefficients = BinomialTable(lastVertex + 1, topDim);
        }

        auto getIndex = [&](int row)
        {
            const auto &simplex = filtration[row];
            return simplex.index == -1 ? coefficients.encode(simplex.vertices) : simplex.index;
        };

        // finite intervals
        for (int death = 0; death < n; death++)
        {
            int birth = lowOfColumn[death];
            if (birth != -1 && filtration[birth].dimension <= options.max_dim)
            {
                intervals.emplace_back(filtration[birth].dimension, filtration[birth].birth_time,
                                       filtration[death].birth_time, birth, death, getIndex(birth), getIndex(death));
            }
        }

        // infinite intervals
        for (int birth = 0; birth < n; birth++)
        {
            int dim = filtration[birth].dimension;
            if (dim > options.max_dim || lowOfColumn[birth] != -1 || lowestRowToColumn[birth] != -1)
            {
                continue;
            }

            intervals.emplace_back(dim, filtration[birth].birth_time,
                                   numeric_limits<double>::infinity(), birth, -1, getIndex(birth), -1);
        }

        if (options.want_cycles)
        {
            for (const Interval &interval : intervals)
            {
                if (interval.dimension != 1)
                {
                    continue;
                }

                Cycle &cycle = cycles.emplace_back(interval);
                int death = interval.death_simplex;
                const auto &edges = death == -1 ? V[interval.birth_simplex] : B[death];

                if (death != -1)
                {
                    cycle.death_vertices = filtration[death].vertices;
                }

                for (int edge : edges)
                {
                    const auto &vertices = filtration[edge].vertices;
                    cycle.edges.push_back({vertices[0], vertices[1]});
                }
            }
        }

        return intervals;
    }

    static H0Result getH0(int numberOfVertices, vector<Edge> edges, double threshold = numeric_limits<double>::infinity())
    {
        if (numberOfVertices < 0)
        {
            throw invalid_argument("invalid vertex count");
        }

        Edge::filter(edges, numberOfVertices, threshold);
        vector<pair<double, int64_t>> sorted;
        sorted.reserve(edges.size());
        for (const Edge &edge : edges)
        {
            sorted.emplace_back(edge.value, Edge::getKey(edge.u, edge.v));
        }
        edges = vector<Edge>();
        // pairs order by value, then key, which is the filtration's (value, index) order
        sort(sorted.begin(), sorted.end());
        return mergeEdges(numberOfVertices, std::move(sorted));
    }

    template <class Distances>
    static H0Result getH0(const Distances &distanceMatrix, double threshold)
    {
        return getH0(distanceMatrix, threshold, countEdges(distanceMatrix, threshold));
    }

    template <class Distances>
    static H0Result getH0(const Distances &distanceMatrix, double threshold, const EdgeHistogram &histogram)
    {
        vector<pair<double, int64_t>> edges;
        // in a vector, as the slab is kept
        fillEdges<pair<double, int64_t>, vector<pair<double, int64_t>>>(distanceMatrix, threshold, histogram,
                                                                          histogram.count,
                                                                          [&](vector<pair<double, int64_t>> &slab)
                  {
                      // a limit of the whole count makes exactly one slab
                      assert(edges.empty());
                      edges = std::move(slab);
                      return true;
                  });
        return mergeEdges(distanceMatrix.size(), std::move(edges), distanceMatrix.births, threshold);
    }

    // idea from: Kapulkin and Kershaw, RedZeD (2026), bucket sort of the edges by length
    // two levels, as a radix sort does: a few thousand coarse buckets keep every write cursor in cache
    // while filling, and each coarse bucket is then refined in cache; the threshold gives the coarse
    // scale, so one pass validates, counts and histograms
    template <class Distances>
    static EdgeHistogram countEdges(const Distances &distanceMatrix, double threshold)
    {
        int n = distanceMatrix.size();
        vector<double> buffer;
        return getHistogram(threshold, [&](auto visit)
                            {
                                for (int i = 0; i < n; i++)
                                {
                                    auto scan = [&](const auto *row)
                                    {
                                        for (int j = 0; j < i; j++)
                                        {
                                            double distance = row[j];
                                            if (!isfinite(distance) || distance < 0)
                                            {
                                                throw invalid_argument("invalid distance");
                                            }
                                            if (distance <= threshold)
                                            {
                                                visit(distance);
                                            }
                                        }
                                    };
                                    if (const float *floats = distanceMatrix.getFloats(i))
                                    {
                                        scan(floats);
                                    }
                                    else
                                    {
                                        scan(distanceMatrix.getRow(i, buffer));
                                    }
                                }
                            });
    }

    // the same histogram from a grid of the points, which reads only the cells that can hold an edge up to the
    // threshold; the pass over every pair has already checked the distances; with above, only the lengths past it
    static EdgeHistogram countEdges(const PointDistances &distances, PointGrid &grid, double threshold,
                                    double above = -numeric_limits<double>::infinity())
    {
        EdgeHistogram histogram;
        histogram.above = above;
        double from = histogram.getFrom(0.0);
        auto [keyLowest, keyHighest] = getKeyRange<PointDistances>(from, threshold);
#if !defined(HOMOLOGY_NO_GRID)
        if (grid.getShare(keyLowest, keyHighest) <= PointGrid::MAX_SHARE)
        {
            histogram = getHistogram(threshold, [&](auto visit)
                                     {
                                         grid.forEachPair(keyLowest, keyHighest, [&](double key, int, int)
                                                          {
                                                              visit(PointDistances::getValue(key));
                                                          });
                                     });
            histogram.above = above;
            return histogram;
        }
#endif
        if (above >= 0.0)
        {
            vector<double> buffer;
            histogram = getHistogram(threshold, [&](auto visit)
                                     {
                                         forEachPair(distances, from, threshold, buffer, [&](double value, int, int)
                                                     {
                                                         visit(value);
                                                     });
                                     });
            histogram.above = above;
            return histogram;
        }
        return countEdges(distances, threshold);
    }

    // the histogram of the lengths forEach(visit) passes to visit, all at most the threshold; an infinite
    // threshold, or one far above the longest edge, crowds the coarse buckets, so a second call rescales by
    // the longest edge
    template <class ForEach>
    static EdgeHistogram getHistogram(double threshold, ForEach forEach)
    {
        EdgeHistogram histogram;
        histogram.sizes.assign(COARSE_BUCKETS, 0);
        histogram.scale = getScale(threshold);
        forEach([&](double distance)
                {
                    histogram.count++;
                    histogram.largest = max(histogram.largest, distance);
                    histogram.sizes[getBucket(distance, histogram.scale)]++;
                });
        vector<size_t> &sizes = histogram.sizes;
        if (histogram.count > 64 * COARSE_BUCKETS && *max_element(sizes.begin(), sizes.end()) > histogram.count / 8 &&
            getScale(histogram.largest) != histogram.scale)
        {
            histogram.scale = getScale(histogram.largest);
            fill(sizes.begin(), sizes.end(), 0);
            forEach([&](double distance)
                    {
                        sizes[getBucket(distance, histogram.scale)]++;
                    });
        }
        return histogram;
    }

    // a bucket of more edges is sorted in place, so the sort's spare buffer never holds more, and its counts
    // never more than one per 16 edges, plus one
    static constexpr size_t SORT_SPARE_EDGES = size_t(1) << 20;
    static constexpr size_t COARSE_BUCKETS = 2048;
    // the cells of a table over the squares of whole numbers
    static constexpr int32_t SQUARE_CELLS = 1 << 16;

    // the edges in filtration order, handed to consume one slab at a time until it returns false; each slab is
    // regenerated by one pass over the pairs, so a slab limit below the edge count trades passes for memory, and
    // no slab holds more than the limit; with bounds each bucket is left as it was filled, and they say where each ends
    template <class Record = pair<double, int64_t>, class Slab = SlabStore<Record>, class Distances, class Consume>
    static void fillEdges(const Distances &distanceMatrix, double threshold, const EdgeHistogram &histogram,
                          size_t slabLimit, Consume consume, PointGrid *grid = nullptr,
                          span<const size_t> *bounds = nullptr)
    {
#if defined(HOMOLOGY_NO_GRID)
        // planning and filling both read the rows
        grid = nullptr;
#endif
        // a point cloud filled in several slabs reads, for each, only the cells that can hold its lengths; a grid
        // built here is built first, so its temporary arrays are gone before the slab is reserved, and before the
        // plan, whose split of an oversized bucket reads it too; only for several slabs, as the budget counts
        // it only then; the caller's grid is counted in its budget and may serve a single slab too
        optional<PointGrid> own;
        if constexpr (is_same_v<Distances, PointDistances>)
        {
#if !defined(HOMOLOGY_NO_GRID)
            if (!grid && histogram.count > max<size_t>(1, slabLimit) && PointGrid::isUseful(distanceMatrix))
            {
                own.emplace(distanceMatrix);
                grid = &*own;
            }
#endif
        }
        vector<EdgeSlab> plans = planSlabs(distanceMatrix, threshold, histogram, max<size_t>(1, slabLimit), grid);
        size_t largest = 0;
        for (const EdgeSlab &plan : plans)
        {
            largest = max(largest, plan.size);
        }
        // reserved once at the largest slab: growing would hold two buffers at once
        Slab slab;
        slab.reserve(largest);
        vector<size_t> cursor(COARSE_BUCKETS);
        vector<size_t> ends(COARSE_BUCKETS);
        vector<double> buffer;
        for (const EdgeSlab &plan : plans)
        {
            size_t size = 0;
            for (size_t b = plan.first; b < plan.last; b++)
            {
                cursor[b] = size;
                size += plan.last - plan.first == 1 ? plan.size : histogram.sizes[b];
                ends[b] = size;
            }
            slab.resize(size);
            auto add = [&](double distance, int i, int j)
            {
                int64_t key = Edge::getKey(j, i);
                // only a slab that cuts through a run of equal lengths drops pairs here
                if ((distance == plan.low_value && key < plan.low_key) ||
                    (distance == plan.high_value && key >= plan.high_key))
                {
                    return;
                }
                size_t bucket = getBucket(distance, histogram.scale);
                assert(cursor[bucket] < ends[bucket]);
                Edge::pack(distance, j, i, slab[cursor[bucket]++]);
            };
            forEachPair(distanceMatrix, grid, histogram.getFrom(plan.low_value), getHighest(plan, threshold), buffer,
                        add);
            // the plan's counts and the fill must agree, or a pair is lost or two slabs share one
            for (size_t b = plan.first; b < plan.last; b++)
            {
                assert(cursor[b] == ends[b]);
            }
            // after filling, each cursor sits at the end of its bucket, which is where the next begins; the
            // sort's buffers go before consume runs
            if (bounds)
            {
                *bounds = span(cursor).subspan(plan.first, plan.last - plan.first);
            }
            else
            {
                vector<size_t> counts;
                vector<Record> spare;
                for (size_t b = plan.first; b < plan.last; b++)
                {
                    sortBucket(slab.data() + (b == plan.first ? 0 : cursor[b - 1]), slab.data() + cursor[b], counts,
                               spare);
                }
            }
            if (!consume(slab))
            {
                return;
            }
        }
    }

    static vector<int> getIntervalVertices(const Interval &interval, const BinomialTable &table, bool death)
    {
        int64_t index = death ? interval.death_index : interval.birth_index;
        if (index == -1)
        {
            return {};
        }

        return table.decode(index, interval.dimension + death);
    }

    static void printIntervals(const vector<Interval> &intervals, ostream &file, bool useful = false)
    {
        for (const Interval &interval : intervals)
        {
            if (useful && interval.death - interval.birth <= 1e-6)
            {
                continue;
            }

            // enough room for the dimension and two doubles in general format
            char line[96];
            char *end = line + sizeof(line);
            line[0] = 'H';
            char *next = to_chars(line + 1, end, interval.dimension).ptr;
            next = copy_n(" : (", 4, next);
            next = to_chars(next, end, interval.birth, chars_format::general, numeric_limits<double>::max_digits10).ptr;
            next = copy_n(", ", 2, next);
            next = to_chars(next, end, interval.death, chars_format::general, numeric_limits<double>::max_digits10).ptr;
            *next++ = ')';
            *next++ = '\n';
            file.write(line, next - line);
        }
    }

    static void printBettiNumbers(const vector<Interval> &intervals, int maxDim, double threshold, ostream &file)
    {
        vector<int> totalIntervals(maxDim + 1, 0);
        vector<int> killedIntervals(maxDim + 1, 0);
        vector<int> bettiNumbers(maxDim + 1, 0);

        for (const Interval &interval : intervals)
        {
            int dimension = interval.dimension;
            totalIntervals[dimension]++;

            if (isfinite(interval.death))
            {
                killedIntervals[dimension]++;
            }
            if (interval.birth <= threshold && (threshold < interval.death || isinf(interval.death)))
            {
                bettiNumbers[dimension]++;
            }
        }

        file << "interval counts\n";

        for (int i = 0; i <= maxDim; i++)
        {
            file << "H" << i << " total intervals created : " << totalIntervals[i] << '\n';
            file << "H" << i << " intervals killed : " << killedIntervals[i] << '\n';
        }

        file << "\nbetti numbers\n";

        for (int i = 0; i <= maxDim; i++)
        {
            file << "B" << i << " : " << bettiNumbers[i] << '\n';
            cout << "B" << i << " : " << bettiNumbers[i] << endl;
        }
    }

    static void printCycles(const vector<Cycle> &cycles, ostream &file)
    {
        file << setprecision(numeric_limits<double>::max_digits10);

        double eps = 1e-6;

        for (const Cycle &cycle : cycles)
        {
            // same rule as useful_intervals, zero length loops are just noise
            if (cycle.interval.death - cycle.interval.birth <= eps)
            {
                continue;
            }

            file << "H1 " << cycle.interval.birth << ' ' << cycle.interval.death << " | death simplex:";
            for (int vertex : cycle.death_vertices)
            {
                file << ' ' << vertex;
            }

            file << " | edges:";
            for (const auto &edge : cycle.edges)
            {
                file << ' ' << edge[0] << '-' << edge[1];
            }
            file << '\n';
        }
    }

    // the pairs of a cloud whose lengths lie in [lowest, highest], from the grid where it pays
    template <class Visit>
    static void forEachPair(const PointDistances &distances, PointGrid &grid, double lowest, double highest,
                            Visit visit)
    {
        vector<double> buffer;
        forEachPair(distances, &grid, lowest, highest, buffer, visit);
    }

    // the bucket of every square of whole numbers, by cells of equal width: that of all lengths a pair in the cell can
    // have, or that they are all past the threshold, or neither (math.md M73)
    class SquareBuckets
    {
    public:
        // above every bucket
        static constexpr uint16_t PAST = numeric_limits<uint16_t>::max() - 1;
        static constexpr uint16_t DOUBTFUL = numeric_limits<uint16_t>::max();

        SquareBuckets(const WholeDistances &distances, double threshold, double scale)
            : distances(distances)
        {
            this->threshold = threshold;
            this->scale = scale;
            // the squares up to the first that is surely past the threshold
            int64_t low = 0;
            int64_t high = numeric_limits<int32_t>::max();
            while (low < high)
            {
                int64_t middle = low + (high - low) / 2;
                if (distances.getRange(static_cast<int32_t>(middle)).first > threshold)
                {
                    high = middle;
                }
                else
                {
                    low = middle + 1;
                }
            }
            while ((low >> shift) >= SQUARE_CELLS)
            {
                shift++;
            }
            cells.assign(SQUARE_CELLS + 1, PAST);
            open.reserve(distances.size());
            lengths.reserve(distances.size());
            for (int64_t cell = 0; cell <= (low >> shift); cell++)
            {
                uint16_t first = classify(static_cast<int32_t>(cell << shift));
                uint16_t last = classify(static_cast<int32_t>(min<int64_t>(((cell + 1) << shift) - 1, numeric_limits<int32_t>::max())));
                cells[cell] = first == last ? first : DOUBTFUL;
            }
        }

        // calls visit(bucket, j) for every pair ij of the row at most as long as the threshold; the few whose bucket
        // the range leaves open are measured
        template <class Visit>
        void forEachPair(int i, const int32_t *row, Visit visit)
        {
            open.clear();
            for (int j = 0; j < i; j++)
            {
                uint16_t bucket = cells[min(row[j] >> shift, SQUARE_CELLS)];
                if (bucket < PAST)
                {
                    visit(bucket, j);
                }
                else if (bucket == DOUBTFUL)
                {
                    bucket = classify(row[j]);
                    if (bucket < PAST)
                    {
                        visit(bucket, j);
                    }
                    else if (bucket == DOUBTFUL)
                    {
                        open.emplace_back(i, j);
                    }
                }
            }
            lengths.resize(open.size());
            distances.getLengths(open.data(), open.size(), lengths.data());
            for (size_t k = 0; k < open.size(); k++)
            {
                if (lengths[k] <= threshold)
                {
                    visit(static_cast<uint16_t>(getBucket(lengths[k], scale)), open[k].second);
                }
            }
        }

        // with the pairs of one row left open and their lengths
        static size_t getBytes(int n)
        {
            return (SQUARE_CELLS + 1) * sizeof(uint16_t) + n * (sizeof(pair<int, int>) + sizeof(double));
        }

    private:
        const WholeDistances &distances;
        double threshold;
        double scale;
        int shift = 0;
        vector<uint16_t> cells;
        vector<pair<int, int>> open;
        vector<double> lengths;

        uint16_t classify(int32_t square) const
        {
            auto [least, greatest] = distances.getRange(square);
            if (least > threshold)
            {
                return PAST;
            }
            size_t bucket = getBucket(least, scale);
            return greatest <= threshold && getBucket(greatest, scale) == bucket ? static_cast<uint16_t>(bucket) : DOUBTFUL;
        }
    };

    // the histogram countEdges makes, from the ranges; greatest bounds every length; nothing if a bucket holds more
    // edges than limit, or most of them, as all of a bucket may have to be measured at once
    static optional<EdgeHistogram> countEdges(const WholeDistances &distances, double threshold, double greatest,
                                              size_t limit)
    {
        EdgeHistogram histogram;
        histogram.sizes.assign(COARSE_BUCKETS, 0);
        histogram.scale = getScale(min(threshold, greatest));
        histogram.largest = min(threshold, greatest);
        SquareBuckets buckets(distances, threshold, histogram.scale);
        distances.forEachRow([&](int i, const int32_t *row)
                             {
                                 buckets.forEachPair(i, row, [&](uint16_t bucket, int)
                                                     {
                                                         histogram.sizes[bucket]++;
                                                     });
                             });
        histogram.count = accumulate(histogram.sizes.begin(), histogram.sizes.end(), size_t(0));
        // a few edges are always allowed
        if (*max_element(histogram.sizes.begin(), histogram.sizes.end()) > min(limit, max(histogram.count / 8, SORT_SPARE_EDGES / 16)))
        {
            return nullopt;
        }
        return histogram;
    }

    // the slabs of fillEdges as words of a square and two vertices, each bucket in no order
    template <class Consume>
    static void fillBands(WholeDistances &distances, double threshold, const EdgeHistogram &histogram, size_t slabLimit,
                          Consume consume, span<const size_t> &bounds)
    {
        vector<EdgeSlab> plans = planSlabs(distances, threshold, histogram, max<size_t>(1, slabLimit));
        size_t largest = 0;
        for (const EdgeSlab &plan : plans)
        {
            largest = max(largest, plan.size);
        }
        SlabStore<uint64_t> slab;
        slab.reserve(largest);
        vector<size_t> cursor(COARSE_BUCKETS);
        SquareBuckets buckets(distances, threshold, histogram.scale);
        for (const EdgeSlab &plan : plans)
        {
            size_t size = 0;
            for (size_t b = plan.first; b < plan.last; b++)
            {
                cursor[b] = size;
                size += histogram.sizes[b];
            }
            slab.resize(size);
            distances.forEachRow([&](int i, const int32_t *row)
                                 {
                                     buckets.forEachPair(i, row, [&](uint16_t bucket, int j)
                                                         {
                                                             if (bucket >= plan.first && bucket < plan.last)
                                                             {
                                                                 slab[cursor[bucket]++] = Edge::packSquare(row[j], j, i);
                                                             }
                                                         });
                                 });
            assert(cursor[plan.last - 1] == size);
            // the last slab needs no square again, and the pass may want the room
            if (&plan == &plans.back())
            {
                distances.release();
            }
            bounds = span(cursor).subspan(plan.first, plan.last - plan.first);
            if (!consume(slab))
            {
                return;
            }
        }
    }

    // the end of the first bucket by which the histogram holds at least edges edges, or infinity
    static double getLengthAt(const EdgeHistogram &histogram, size_t edges)
    {
        size_t total = 0;
        for (size_t b = 0; b + 1 < COARSE_BUCKETS && histogram.scale > 0.0; b++)
        {
            total += histogram.sizes[b];
            if (total >= edges)
            {
                return nextafter(getLowest(b + 1, histogram.scale), 0.0);
            }
        }
        return numeric_limits<double>::infinity();
    }

    // at least the edges of the histogram up to length: the whole buckets up to its own
    static size_t countUpTo(const EdgeHistogram &histogram, double length)
    {
        size_t last = getBucket(length, histogram.scale);
        return accumulate(histogram.sizes.begin(), histogram.sizes.begin() + last + 1, size_t(0));
    }

private:
    static double getScale(double limit)
    {
        double scale = limit > 0.0 ? static_cast<double>(COARSE_BUCKETS) / limit : 0.0;
        // a subnormal limit would make the scale infinite: one bucket, refined later
        return isfinite(scale) ? scale : 0.0;
    }

    static size_t getBucket(double distance, double scale)
    {
        // written so that an infinite position, which the search below can reach, maps to the last bucket
        double position = distance * scale;
        return position < static_cast<double>(COARSE_BUCKETS) ? static_cast<size_t>(position) : COARSE_BUCKETS - 1;
    }

    // the least length whose bucket is at least b: buckets grow with the length, so a slab of buckets is a
    // half-open range of lengths, found once by bisecting the bit patterns of non-negative doubles, which
    // order as the doubles do
    static double getLowest(size_t b, double scale)
    {
        if (b == 0)
        {
            return 0.0;
        }
        uint64_t low = 0;
        uint64_t high = bit_cast<uint64_t>(numeric_limits<double>::infinity());
        while (low < high)
        {
            uint64_t middle = low + (high - low) / 2;
            if (getBucket(bit_cast<double>(middle), scale) >= b)
            {
                high = middle;
            }
            else
            {
                low = middle + 1;
            }
        }
        return bit_cast<double>(low);
    }

    // calls visit(distance, i, j), for j < i, on every pair whose length lies in [lowest, highest]; the test
    // is on keys, so the pairs outside the range cost no square root
    template <class Distances, class Visit>
    static void forEachPair(const Distances &distanceMatrix, double lowest, double highest, vector<double> &buffer,
                            Visit visit)
    {
        if (highest < lowest)
        {
            return;
        }
        if constexpr (is_same_v<Distances, DistanceMatrix>)
        {
            if (distanceMatrix.getFloats(0))
            {
                scanPairs<float>(distanceMatrix, lowest, highest, buffer, visit);
                return;
            }
        }
        scanPairs<double>(distanceMatrix, lowest, highest, buffer, visit);
    }

    // Length is what the rows hold; a plain loop, as a lambda for both made point clouds up to 5% slower
    template <class Length, class Distances, class Visit>
    static void scanPairs(const Distances &distanceMatrix, double lowest, double highest, vector<double> &buffer,
                          Visit visit)
    {
        auto [keyLowest, keyHighest] = getKeyRange<Distances>(lowest, highest);
        int n = distanceMatrix.size();
        vector<int> hits(n);
        for (int i = 0; i < n; i++)
        {
            const Length *row;
            if constexpr (is_same_v<Length, float>)
            {
                row = distanceMatrix.getFloats(i);
            }
            else
            {
                row = distanceMatrix.getKeyRow(i, buffer);
            }
            // a range splits the pairs of a row at random, so a branch on it mispredicts; the positions are
            // collected without one, in the same order, and only the pairs inside are visited
            int count = 0;
            for (int j = 0; j < i; j++)
            {
                double key = row[j];
                hits[count] = j;
                count += static_cast<int>(key >= keyLowest) & static_cast<int>(key <= keyHighest);
            }
            for (int k = 0; k < count; k++)
            {
                int j = hits[k];
                visit(Distances::getValue(row[j]), i, j);
            }
        }
    }

    // the same, from a grid of the points when it would read at most PointGrid::MAX_SHARE of the pairs
    template <class Distances, class Visit>
    static void forEachPair(const Distances &distanceMatrix, PointGrid *grid, double lowest, double highest,
                            vector<double> &buffer, Visit visit)
    {
        if (grid && lowest <= highest)
        {
            auto [keyLowest, keyHighest] = getKeyRange<Distances>(lowest, highest);
            if (grid->getShare(keyLowest, keyHighest) <= PointGrid::MAX_SHARE)
            {
                grid->forEachPair(keyLowest, keyHighest, [&](double key, int i, int j)
                                  {
                                      visit(Distances::getValue(key), i, j);
                                  });
                return;
            }
        }
        forEachPair(distanceMatrix, lowest, highest, buffer, visit);
    }

    // the keys whose lengths lie in [lowest, highest], as a closed range
    template <class Distances>
    static pair<double, double> getKeyRange(double lowest, double highest)
    {
        // the least key for which atLeast holds, by bisecting the bit patterns of non-negative doubles
        auto bisect = [](auto atLeast)
        {
            uint64_t low = 0;
            uint64_t high = bit_cast<uint64_t>(numeric_limits<double>::infinity());
            while (low < high)
            {
                uint64_t middle = low + (high - low) / 2;
                if (atLeast(bit_cast<double>(middle)))
                {
                    high = middle;
                }
                else
                {
                    low = middle + 1;
                }
            }
            return low;
        };
        double keyLowest = bit_cast<double>(bisect([&](double key)
                                                   {
                                                       return Distances::getValue(key) >= lowest;
                                                   }));
        uint64_t above = bisect([&](double key)
                                {
                                    return Distances::getValue(key) > highest;
                                });
        double keyHighest = Distances::getValue(numeric_limits<double>::infinity()) <= highest
                                ? numeric_limits<double>::infinity()
                                : bit_cast<double>(above - 1);
        return {keyLowest, keyHighest};
    }

    // the largest length a slab holds, for the key test
    static double getHighest(const EdgeSlab &slab, double threshold)
    {
        double highest = slab.high_key > 0 ? slab.high_value : nextafter(slab.high_value, -1.0);
        return min(highest, threshold);
    }

    // cuts the buckets into slabs of at most limit edges, as even as the limit allows; a bucket larger than
    // the limit is split on its own
    template <class Distances>
    static vector<EdgeSlab> planSlabs(const Distances &distanceMatrix, double threshold,
                                      const EdgeHistogram &histogram, size_t limit, PointGrid *grid = nullptr)
    {
        const vector<size_t> &sizes = histogram.sizes;
        size_t slabs = histogram.count == 0 ? 1 : (histogram.count - 1) / limit + 1;
        size_t target = max<size_t>(1, (histogram.count + slabs - 1) / slabs);
        vector<EdgeSlab> plans;
        EdgeSlab open;
        // empty buckets join a neighbour, and a slab with no edges is never made, as it would cost a pass
        auto close = [&](size_t end)
        {
            if (open.size > 0)
            {
                open.last = end;
                open.high_value = getLowest(end, histogram.scale);
                plans.push_back(open);
            }
            open = EdgeSlab();
            open.first = end;
            open.low_value = getLowest(end, histogram.scale);
        };
        for (size_t b = 0; b < COARSE_BUCKETS; b++)
        {
            if (open.size > 0 && open.size + sizes[b] > limit)
            {
                close(b);
            }
            if (sizes[b] > limit)
            {
                // as few pieces as the limit allows, of even size, so the largest is no bigger than it must be
                size_t pieces = (sizes[b] - 1) / limit + 1;
                // a cloud of whole numbers with such a bucket is read as doubles
                if constexpr (!is_same_v<Distances, WholeDistances>)
                {
                    splitBucket(distanceMatrix, threshold, histogram, b, (sizes[b] + pieces - 1) / pieces, plans, grid);
                }
                close(b + 1);
                continue;
            }
            open.size += sizes[b];
            if (open.size >= target)
            {
                close(b + 1);
            }
        }
        close(COARSE_BUCKETS);
        return plans;
    }

    // a bucket larger than the limit, such as many coincident points make, is split by a radix select on
    // the lengths, and a run of equal lengths still larger than the limit by one on the keys, which order
    // it; each level of digits costs one counting pass over the pairs
    template <class Distances>
    static void splitBucket(const Distances &distanceMatrix, double threshold, const EdgeHistogram &histogram,
                            size_t b, size_t limit, vector<EdgeSlab> &plans, PointGrid *grid)
    {
        auto add = [&](double lowValue, int64_t lowKey, double highValue, int64_t highKey, size_t size)
        {
            // a level of digits can leave small pieces: one joins the previous piece of the bucket when both fit
            if (!plans.empty() && plans.back().first == b && plans.back().size + size <= limit)
            {
                plans.back().high_value = highValue;
                plans.back().high_key = highKey;
                plans.back().size += size;
                return;
            }
            EdgeSlab slab;
            slab.low_value = lowValue;
            slab.low_key = lowKey;
            slab.high_value = highValue;
            slab.high_key = highKey;
            slab.first = b;
            slab.last = b + 1;
            slab.size = size;
            plans.push_back(slab);
        };
        int n = distanceMatrix.size();
        uint64_t largestKey = static_cast<uint64_t>(Edge::getKey(n - 2, n - 1));
        vector<double> buffer;
        // non-negative doubles order as their bit patterns do; adding 0.0 turns -0.0 into 0.0
        double highest = min({threshold, histogram.largest, nextafter(getLowest(b + 1, histogram.scale), -1.0)});
        uint64_t low = bit_cast<uint64_t>(histogram.getFrom(getLowest(b, histogram.scale)));
        uint64_t high = bit_cast<uint64_t>(highest + 0.0);
        splitRange(low, high, histogram.sizes[b], limit,
                   [&](uint64_t first, uint64_t last, auto record)
                   {
                       forEachPair(distanceMatrix, grid, bit_cast<double>(first), bit_cast<double>(last), buffer,
                                   [&](double distance, int, int)
                                   {
                                       record(bit_cast<uint64_t>(distance + 0.0));
                                   });
                   },
                   [&](uint64_t first, uint64_t last, size_t size)
                   {
                       if (size <= limit)
                       {
                           add(bit_cast<double>(first), 0, bit_cast<double>(last + 1), 0, size);
                           return;
                       }
                       double value = bit_cast<double>(first);
                       splitRange(0, largestKey, size, limit,
                                  [&](uint64_t from, uint64_t to, auto record)
                                  {
                                      forEachPair(distanceMatrix, grid, value, value, buffer,
                                                  [&](double, int i, int j)
                                                  {
                                                      uint64_t key = static_cast<uint64_t>(Edge::getKey(j, i));
                                                      if (key >= from && key <= to)
                                                      {
                                                          record(key);
                                                      }
                                                  });
                                  },
                                  [&](uint64_t from, uint64_t to, size_t pieceSize)
                                  {
                                      add(value, static_cast<int64_t>(from), value, static_cast<int64_t>(to + 1),
                                          pieceSize);
                                  });
                   });
    }

    // splits the count pairs whose coordinate lies in [low, high] into consecutive ranges of at most limit
    // pairs, by a radix select on its bits, 2048 digits a pass: countDigits(first, last, record) calls record
    // with the coordinate of every pair in [first, last]; emit receives the ranges that hold pairs, in
    // order, and a single coordinate even when it holds more than the limit
    template <class Count, class Emit>
    static void splitRange(uint64_t low, uint64_t high, size_t count, size_t limit, Count countDigits, Emit emit)
    {
        if (count <= limit || low == high)
        {
            if (count > 0)
            {
                emit(low, high, count);
            }
            return;
        }
        // low and high agree above their highest differing bit, so 11 bits from there give 2048 digits
        int shift = max(0, bit_width(low ^ high) - 11);
        uint64_t base = low >> shift;
        size_t digits = (high >> shift) - base + 1;
        vector<size_t> counts(digits, 0);
        // the extremes each digit holds: a child recurses on them alone, and one holding a single coordinate,
        // a run of equal lengths, needs no further pass
        vector<uint64_t> lowest(digits, numeric_limits<uint64_t>::max());
        vector<uint64_t> highest(digits, 0);
        countDigits(low, high, [&](uint64_t coordinate)
                    {
                        size_t digit = (coordinate >> shift) - base;
                        counts[digit]++;
                        lowest[digit] = min(lowest[digit], coordinate);
                        highest[digit] = max(highest[digit], coordinate);
                    });
        auto getFirst = [&](size_t digit)
        {
            return max(low, (base + digit) << shift);
        };
        auto getLast = [&](size_t digit)
        {
            return min(high, ((base + digit + 1) << shift) - 1);
        };
        size_t start = 0;
        size_t size = 0;
        auto flush = [&](size_t end)
        {
            if (size > 0)
            {
                emit(getFirst(start), getLast(end - 1), size);
            }
            start = end;
            size = 0;
        };
        for (size_t digit = 0; digit < counts.size(); digit++)
        {
            if (counts[digit] > limit)
            {
                flush(digit);
                splitRange(lowest[digit], highest[digit], counts[digit], limit, countDigits, emit);
                start = digit + 1;
                continue;
            }
            if (size + counts[digit] > limit)
            {
                flush(digit);
            }
            size += counts[digit];
        }
        flush(counts.size());
    }

public:
    // pairs order by value, then key, as the filtration does by value, then index, whatever order they arrive
    // in: a spatial generator need not visit them by key; -0.0 and 0.0 compare equal, so their keys decide
    static void sortBucket(pair<double, int64_t> *first, pair<double, int64_t> *last, vector<size_t> &counts,
                           vector<pair<double, int64_t>> &spare)
    {
        auto byValue = [](const pair<double, int64_t> &a, const pair<double, int64_t> &b)
        {
            return a.first < b.first;
        };
        auto byKey = [](const pair<double, int64_t> &a, const pair<double, int64_t> &b)
        {
            return a.second < b.second;
        };
        // written out: pair's own operator goes through a three-way comparison of the doubles, which costs more
        auto byPair = [](const pair<double, int64_t> &a, const pair<double, int64_t> &b)
        {
            return a.first < b.first || (a.first == b.first && a.second < b.second);
        };
        size_t size = last - first;
        if (size <= 32)
        {
            insertionSort(first, last, byPair);
            return;
        }
        auto [low, high] = minmax_element(first, last, byValue);
        double lowest = low->first;
        double range = high->first - lowest;
        if (range == 0.0)
        {
            // equal lengths, -0.0 and 0.0 included: a scan by key leaves them in order, so check before sorting
            if (!is_sorted(first, last, byKey))
            {
                sort(first, last, byKey);
            }
            return;
        }
        size_t parts = size / 16;
        double scale = static_cast<double>(parts) / range;
        // a crowded bucket (lengths far apart around a dense cluster) is sorted whole, so the spare buffer
        // stays small
        if (!isfinite(scale) || size > SORT_SPARE_EDGES)
        {
            sort(first, last);
            return;
        }
        // by value here and below: through references every edge would load the range again
        auto getPart = [=](double value)
        {
            return min(parts - 1, static_cast<size_t>((value - lowest) * scale));
        };

        sortByParts(first, last, parts, [=](const pair<double, int64_t> &item)
                    {
                        return getPart(item.first);
                    }, byPair, counts, spare);
    }

    // the same for packed edges, whose words order as the edges do: the parts are ranges of words; with
    // room, as many words elsewhere as the bucket has, the spare buffer stays as it is; whether it needed either
    static bool sortBucket(uint64_t *first, uint64_t *last, vector<size_t> &counts, vector<uint64_t> &spare,
                           uint64_t *room = nullptr)
    {
        size_t size = last - first;
        if (size <= 32)
        {
            insertionSort(first, last, less<uint64_t>());
            return false;
        }
        auto [low, high] = minmax_element(first, last);
        uint64_t lowest = *low;
        uint64_t range = *high - lowest;
        // equal lengths: a scan by key leaves them in order, so check before sorting
        if (lowest >> 32 == *high >> 32 && is_sorted(first, last))
        {
            return false;
        }
        if (size > SORT_SPARE_EDGES)
        {
            sort(first, last);
            return false;
        }
        // a power of two of words a part, and at most size / 8 parts
        int shift = max(0, static_cast<int>(bit_width(range)) - static_cast<int>(bit_width(size / 16)));
        sortByParts(first, last, static_cast<size_t>(range >> shift) + 1, [=](uint64_t item)
                    {
                        return static_cast<size_t>((item - lowest) >> shift);
                    }, less<uint64_t>(), counts, spare, room);
        return true;
    }

private:
    // a stable counting sort into the spare buffer, then each part on its own: the writes are independent, unlike
    // in-place swaps; a buffer that must grow is freed first, as growing would hold the old and the new at once
    template <class Record, class GetPart, class Less>
    static void sortByParts(Record *first, Record *last, size_t parts, GetPart getPart, Less before,
                            vector<size_t> &counts, vector<Record> &spare, Record *room = nullptr)
    {
        size_t size = last - first;
        if (counts.capacity() < parts + 1)
        {
            counts = vector<size_t>();
        }
        counts.assign(parts + 1, 0);
        for (auto *item = first; item != last; ++item)
        {
            counts[getPart(*item) + 1]++;
        }
        for (size_t p = 1; p <= parts; p++)
        {
            counts[p] += counts[p - 1];
        }
        if (!room)
        {
            if (spare.capacity() < size)
            {
                spare = vector<Record>();
            }
            spare.resize(size);
            room = spare.data();
        }
        for (auto *item = first; item != last; ++item)
        {
            room[counts[getPart(*item)]++] = *item;
        }
        // counts[p] is now the end of part p
        size_t begin = 0;
        for (size_t p = 0; p < parts; p++)
        {
            size_t end = counts[p];
            if (end - begin > 32)
            {
                sort(room + begin, room + end, before);
            }
            else
            {
                insertionSort(room + begin, room + end, before);
            }
            begin = end;
        }
        copy(room, room + size, first);
    }

    template <class Record, class Less>
    static void insertionSort(Record *first, Record *last, Less before)
    {
        if (last - first < 2)
        {
            return;
        }
        for (auto *next = first + 1; next != last; ++next)
        {
            auto item = *next;
            auto *hole = next;
            while (hole != first && before(item, *(hole - 1)))
            {
                *hole = *(hole - 1);
                --hole;
            }
            *hole = item;
        }
    }

    // idea from: Kruskal (1956), shortest spanning subtree
    // the edges must already be sorted, and carry Edge::getKey; the candidates leave with their index
    static H0Result mergeEdges(int numberOfVertices, vector<pair<double, int64_t>> edges,
                               span<const double> births = {},
                               double threshold = numeric_limits<double>::infinity())
    {
        DisjointSet dsu(numberOfVertices, births);
        H0Result result;
        vector<bool> killed(numberOfVertices, false);

        // the candidates are compacted to the front of the same list instead of copied out
        size_t kept = 0;
        for (size_t k = 0; k < edges.size(); k++)
        {
            Edge edge = Edge::fromKey(edges[k].second, edges[k].first);
            int birth = dsu.unite(edge.u, edge.v);
            if (birth == -1)
            {
                edges[kept++] = {edge.value, edge.index};
            }
            else
            {
                killed[birth] = true;
                result.merges.emplace_back(edge, birth);
                double time = births.empty() ? 0.0 : births[birth];
                result.intervals.emplace_back(0, time, edge.value, birth, -1, birth, edge.index);
            }
        }
        edges.resize(kept);
        if (kept * 2 < edges.capacity())
        {
            // mostly tree edges: copying the few candidates is cheaper than keeping the whole buffer
            edges.shrink_to_fit();
        }
        result.candidates = std::move(edges);

        for (int i = 0; i < numberOfVertices; i++)
        {
            double time = births.empty() ? 0.0 : births[i];
            if (!killed[i] && time <= threshold)
            {
                result.intervals.emplace_back(0, time, numeric_limits<double>::infinity(), i, -1, i, -1);
            }
        }
        return result;
    }

    static int getLow(const vector<vector<int>> &B, int col)
    {
        if (B[col].empty())
        {
            return -1;
        }
        return B[col].back();
    }

    static void xorColumn(vector<vector<int>> &B, int src, int dest)
    {
        vector<int> temp;

        set_symmetric_difference(B[src].begin(), B[src].end(), B[dest].begin(), B[dest].end(), back_inserter(temp));

        B[dest].swap(temp);
    }
};

// Length is what the matrix holds, double or float
template <class Length>
class DenseRips
{
public:
    DenseRips(const DistanceMatrix &distanceMatrix, double threshold)
        : distances(distanceMatrix), threshold(threshold)
    {
    }

    int size() const
    {
        return distances.size();
    }

    double getEdge(int u, int v) const
    {
        return distances.getAs<Length>(u, v);
    }

    template <class Visit>
    void visitNeighbours(int u, Visit visit) const
    {
        for (int v = 0; v < size(); v++)
        {
            if (v != u && !visit(v, getEdge(u, v)))
            {
                return;
            }
        }
    }

    // visit vertices in order and stop when the visitor returns false
    template <class Visit>
    void getCofaces(const vector<int> &vertices, double value, bool forward, Visit visit) const
    {
        int next = 0;
        int count = vertices.size();

        for (int v = forward ? vertices.back() + 1 : 0; v < size(); v++)
        {
            if (!forward && next < count && v == vertices[next])
            {
                next++;
                continue;
            }

            double birth = value;
            for (int u : vertices)
            {
                birth = max(birth, getEdge(u, v));
                if (birth > threshold)
                {
                    break;
                }
            }

            if (birth <= threshold && !visit(v, birth))
            {
                return;
            }
        }
    }

private:
    const DistanceMatrix &distances;
    double threshold;
};

class SparseGraph
{
public:
    SparseGraph(int n, const H0Result &h0) : offsets(static_cast<size_t>(n) + 1)
    {
        for (const auto &[value, index] : h0.candidates)
        {
            Edge edge = Edge::fromIndex(index, value);
            offsets[edge.u + 1]++;
            offsets[edge.v + 1]++;
        }
        for (const H0Merge &merge : h0.merges)
        {
            offsets[merge.edge.u + 1]++;
            offsets[merge.edge.v + 1]++;
        }
        for (int i = 0; i < n; i++)
        {
            offsets[i + 1] += offsets[i];
        }

        neighbours.resize(offsets.back());
        auto next = offsets;
        for (const auto &[value, index] : h0.candidates)
        {
            addEdge(Edge::fromIndex(index, value), next);
        }
        for (const H0Merge &merge : h0.merges)
        {
            addEdge(merge.edge, next);
        }
        for (int i = 0; i < n; i++)
        {
            sort(neighbours.begin() + offsets[i], neighbours.begin() + offsets[i + 1]);
        }
    }

    int size() const
    {
        return offsets.size() - 1;
    }

    double getEdge(int u, int v) const
    {
        const auto &list = getNeighbours(u);
        auto it = findVertex(list.begin(), list.end(), v);
        return it != list.end() && it->first == v ? weights[it->second] : numeric_limits<double>::infinity();
    }

    template <class Visit>
    void visitNeighbours(int u, Visit visit) const
    {
        for (auto [v, weight] : getNeighbours(u))
        {
            if (!visit(v, weights[weight]))
            {
                return;
            }
        }
    }

    template <class Visit>
    void getCofaces(const vector<int> &vertices, double value, bool forward, Visit visit) const
    {
        int first = 0;
        int count = vertices.size();
        for (int i = 1; i < count; i++)
        {
            if (getNeighbours(vertices[i]).size() < getNeighbours(vertices[first]).size())
            {
                first = i;
            }
        }

        // start with the shortest list and move the other lists only forward
        const auto &list = getNeighbours(vertices[first]);
        int start = forward ? vertices.back() + 1 : 0;
        vector<List::iterator> positions;
        positions.reserve(count);
        for (int u : vertices)
        {
            const auto &other = getNeighbours(u);
            positions.push_back(findVertex(other.begin(), other.end(), start));
        }

        for (auto it = positions[first]; it != list.end(); it++)
        {
            auto [v, weight] = *it;
            double birth = max(value, weights[weight]);
            bool shared = true;

            for (int i = 0; i < count; i++)
            {
                if (i == first)
                {
                    continue;
                }

                auto end = getNeighbours(vertices[i]).end();
                auto &position = positions[i];
                // idea from: Bauer, Ripser (2021), sparse coboundary enumeration
                // every list only moves forward and most steps are short, so a few linear steps come first; the
                // binary search after them bounds the cost when a hub's long list meets a short one
                for (int step = 0; step < 8 && position != end && position->first < v; step++)
                {
                    ++position;
                }
                if (position != end && position->first < v)
                {
                    position = findVertex(position, end, v);
                }
                if (position == end)
                {
                    return;
                }
                if (position->first != v)
                {
                    shared = false;
                    break;
                }
                birth = max(birth, weights[position->second]);
            }

            if (shared && !visit(v, birth))
            {
                return;
            }
        }
    }

private:
    using List = span<const pair<int, uint32_t>>;
    vector<size_t> offsets;
    vector<pair<int, uint32_t>> neighbours;
    vector<double> weights;

    List getNeighbours(int u) const
    {
        return List(neighbours).subspan(offsets[u], offsets[u + 1] - offsets[u]);
    }

    void addEdge(const Edge &edge, vector<size_t> &next)
    {
        // each h0 list is sorted by weight, so equal weights can share a slot
        if (weights.empty() || weights.back() != edge.value ||
            signbit(weights.back()) != signbit(edge.value))
        {
            if (weights.size() == numeric_limits<uint32_t>::max())
            {
                throw length_error("too many sparse edge weights");
            }
            weights.push_back(edge.value);
        }

        uint32_t weight = weights.size() - 1;
        neighbours[next[edge.u]++] = {edge.v, weight};
        neighbours[next[edge.v]++] = {edge.u, weight};
    }

    static List::iterator findVertex(List::iterator begin, List::iterator end, int vertex)
    {
        return lower_bound(begin, end, vertex, [](const auto &entry, int v)
                                {
                                    return entry.first < v;
                                });
    }
};

class SparseTimings
{
public:
    double h0 = 0.0;
    double neighbours = 0.0;
    double dim_one = 0.0;
};

using Clock = chrono::steady_clock;
using Milliseconds = chrono::duration<double, milli>;

// open addressing with linear probing: no allocation per entry, and a lookup touches one cache line
// keys are simplex indices, never negative, so -1 marks an empty slot
template <class Value>
class PivotMap
{
public:
    PivotMap() = default;

    // a moved-from map must be empty, not hold a count without slots
    PivotMap(PivotMap &&other) noexcept
    {
        *this = std::move(other);
    }

    PivotMap &operator=(PivotMap &&other) noexcept
    {
        keys = std::move(other.keys);
        values = std::move(other.values);
        count = exchange(other.count, 0);
        mask = exchange(other.mask, 0);
        shift = exchange(other.shift, 64);
        other.keys.clear();
        other.values.clear();
        return *this;
    }

    bool contains(int64_t key) const
    {
        return find(key) != nullptr;
    }

    const Value *find(int64_t key) const
    {
        if (key < 0 || count == 0)
        {
            return nullptr;
        }

        for (size_t slot = getSlot(key);; slot = (slot + 1) & mask)
        {
            if (keys[slot] == key)
            {
                return &values[slot];
            }
            if (keys[slot] == -1)
            {
                return nullptr;
            }
        }
    }

    Value at(int64_t key) const
    {
        const Value *value = find(key);
        if (!value)
        {
            throw out_of_range("missing pivot");
        }
        return *value;
    }

    // inserts only if absent, and returns the stored value either way
    pair<Value *, bool> emplace(int64_t key, Value value)
    {
        if (key < 0)
        {
            throw invalid_argument("negative pivot key");
        }
        if (Value *found = const_cast<Value *>(find(key)))
        {
            return {found, false};
        }
        // grow only for a new key, and keep the load at most 7/10 so probe runs stay short
        if ((count + 1) * 10 > keys.size() * 7)
        {
            grow();
        }

        size_t slot = getSlot(key);
        while (keys[slot] != -1)
        {
            slot = (slot + 1) & mask;
        }
        keys[slot] = key;
        values[slot] = value;
        count++;
        return {&values[slot], true};
    }

    // idea from: Knuth, TAOCP vol. 3 (1998), section 6.4, algorithm R, deletion with linear probing
    // later entries of the probe run move back into the hole, so no tombstones slow lookups down
    void erase(int64_t key)
    {
        if (key < 0 || count == 0)
        {
            return;
        }
        size_t hole = getSlot(key);
        while (keys[hole] != key)
        {
            if (keys[hole] == -1)
            {
                return;
            }
            hole = (hole + 1) & mask;
        }
        for (size_t next = (hole + 1) & mask; keys[next] != -1; next = (next + 1) & mask)
        {
            // an entry may fill the hole only if the hole lies between its home slot and where it is
            size_t home = getSlot(keys[next]);
            if (((next - home) & mask) >= ((next - hole) & mask))
            {
                keys[hole] = keys[next];
                values[hole] = values[next];
                hole = next;
            }
        }
        keys[hole] = -1;
        count--;
    }

    template <class Visit>
    void forEach(Visit visit) const
    {
        for (size_t slot = 0; slot < keys.size(); slot++)
        {
            if (keys[slot] != -1)
            {
                visit(keys[slot], values[slot]);
            }
        }
    }

    size_t size() const
    {
        return count;
    }

    size_t capacity() const
    {
        return keys.size();
    }

    void clear()
    {
        keys = vector<int64_t>();
        values = vector<Value>();
        count = 0;
        mask = 0;
        shift = 64;
    }

    size_t getBytes() const
    {
        return keys.capacity() * sizeof(int64_t) + values.capacity() * sizeof(Value);
    }

private:
    vector<int64_t> keys;
    vector<Value> values;
    size_t count = 0;
    size_t mask = 0;
    int shift = 64;

    // idea from: Knuth, TAOCP vol. 3 (1998), section 6.4, multiplicative (Fibonacci) hashing
    size_t getSlot(int64_t key) const
    {
        return static_cast<size_t>((static_cast<uint64_t>(key) * 0x9E3779B97F4A7C15ull) >> shift);
    }

    void grow()
    {
        size_t capacity = keys.empty() ? 16 : keys.size() * 2;
        vector<int64_t> oldKeys = std::move(keys);
        vector<Value> oldValues = std::move(values);
        keys.assign(capacity, -1);
        values.resize(capacity);
        mask = capacity - 1;
        shift = 64 - countr_zero(capacity);
        for (size_t slot = 0; slot < oldKeys.size(); slot++)
        {
            if (oldKeys[slot] != -1)
            {
                size_t target = getSlot(oldKeys[slot]);
                while (keys[target] != -1)
                {
                    target = (target + 1) & mask;
                }
                keys[target] = oldKeys[slot];
                values[target] = oldValues[slot];
            }
        }
    }
};

// sorted sets of edge ranks, one per key, for R and its inverse in ActiveH1
class RankSets
{
public:
    explicit RankSets(size_t keys) : slot_of(keys, -1)
    {
    }

    bool contains(int key) const
    {
        return slot_of[key] != -1;
    }

    vector<int> &at(int key)
    {
        return pool[slot_of[key]];
    }

    void assign(int key, vector<int> set)
    {
        if (slot_of[key] == -1)
        {
            if (free_slots.empty())
            {
                slot_of[key] = pool.size();
                pool.push_back(std::move(set));
                return;
            }
            slot_of[key] = free_slots.back();
            free_slots.pop_back();
        }
        pool[slot_of[key]] = std::move(set);
    }

    void erase(int key)
    {
        if (slot_of[key] != -1)
        {
            // release the memory: most sets die small, and the slot is reused
            pool[slot_of[key]] = vector<int>();
            free_slots.push_back(slot_of[key]);
            slot_of[key] = -1;
        }
    }

    template <class Visit>
    void forEachKey(Visit visit) const
    {
        for (size_t key = 0; key < slot_of.size(); key++)
        {
            if (slot_of[key] != -1)
            {
                visit(static_cast<int>(key));
            }
        }
    }

    // symmetric difference into target, both sorted
    template <class T>
    static void toggle(vector<T> &target, const vector<T> &other, vector<T> &buffer)
    {
        buffer.clear();
        set_symmetric_difference(target.begin(), target.end(), other.begin(), other.end(),
                                 back_inserter(buffer));
        // copied, not swapped: the buffer keeps its capacity and stops regrowing, and its spare room never
        // moves into a set
        target.assign(buffer.begin(), buffer.end());
    }

private:
    vector<int> slot_of;
    vector<vector<int>> pool;
    vector<int> free_slots;
};

// sorted sets keyed by sparse 64-bit keys, for R in the homology passes
class KeySets
{
public:
    bool contains(int64_t key) const
    {
        return slot_of.contains(key);
    }

    // false only if the key has no set; a stale or shared bit costs an exact lookup, never a wrong answer
    // idea from: Putze, Sanders and Singler (2007), blocked Bloom filters, here two bits of one word
    bool mayContain(int64_t key) const
    {
        if (filter.empty())
        {
            return false;
        }
        auto [word, bits] = getBits(key);
        return (filter[word] & bits) == bits;
    }

    // the set of key, or null; only once the filter is kept
    const vector<int64_t> *find(int64_t key) const
    {
        assert(filtered && (mayContain(key) || !slot_of.contains(key)));
        const size_t *slot = mayContain(key) ? slot_of.find(key) : nullptr;
        return slot ? &pool[*slot] : nullptr;
    }

    // keeps the filter from now on; before any set is stored
    void useFilter()
    {
        assert(pool.empty());
        filtered = true;
    }

    vector<int64_t> &at(int64_t key)
    {
        return pool[*slot_of.find(key)];
    }

    void assign(int64_t key, vector<int64_t> set)
    {
        if (const size_t *slot = slot_of.find(key))
        {
            pool[*slot] = std::move(set);
            return;
        }
        size_t slot;
        if (free_slots.empty())
        {
            slot = pool.size();
            pool.push_back(std::move(set));
        }
        else
        {
            slot = free_slots.back();
            free_slots.pop_back();
            pool[slot] = std::move(set);
        }
        slot_of.emplace(key, slot);
        if (filtered)
        {
            addToFilter(key);
        }
    }

    void erase(int64_t key)
    {
        if (const size_t *slot = slot_of.find(key))
        {
            pool[*slot] = vector<int64_t>();
            free_slots.push_back(*slot);
            slot_of.erase(key);
        }
    }

    size_t size() const
    {
        return pool.size() - free_slots.size();
    }

    // whether y is in R[key]
    bool holds(int64_t key, int64_t y) const
    {
        const size_t *slot = slot_of.find(key);
        return slot && binary_search(pool[*slot].begin(), pool[*slot].end(), y);
    }

    template <class Visit>
    void forEachKey(Visit visit) const
    {
        slot_of.forEach([&](int64_t key, size_t)
                        {
                            visit(key);
                        });
    }

    size_t getBytes() const
    {
        size_t bytes = slot_of.getBytes() + pool.capacity() * sizeof(vector<int64_t>);
        for (const vector<int64_t> &set : pool)
        {
            bytes += set.capacity() * sizeof(int64_t);
        }
        return bytes;
    }

private:
    PivotMap<size_t> slot_of;
    vector<vector<int64_t>> pool;
    vector<size_t> free_slots;
    vector<uint64_t> filter;
    size_t added = 0, limit = 0;
    int filter_shift = 64;
    bool filtered = false;

    // the word from the hash's highest bits, as in PivotMap, and two bits of it from the twelve below them
    pair<size_t, uint64_t> getBits(int64_t key) const
    {
        uint64_t hash = static_cast<uint64_t>(key) * 0x9E3779B97F4A7C15ull;
        uint64_t below = hash >> (filter_shift - 12);
        return {static_cast<size_t>(hash >> filter_shift),
                uint64_t(1) << (below & 63) | uint64_t(1) << (below >> 6 & 63)};
    }

    // a byte a slot of the table; nothing is deleted, so it is rebuilt from the live keys once half as many keys as
    // slots went in: a rebuild scans the table, which never shrinks, so a size by the live keys would scan it too often
    void addToFilter(int64_t key)
    {
        if (filter.empty() || ++added > limit)
        {
            size_t words = max<size_t>(slot_of.capacity() / 8, 8);
            filter.assign(words, 0);
            filter_shift = 64 - countr_zero(words);
            added = 0;
            limit = slot_of.capacity() / 2;
            forEachKey([&](int64_t live)
                       {
                           auto [word, bits] = getBits(live);
                           filter[word] |= bits;
                       });
            return;
        }
        auto [word, bits] = getBits(key);
        filter[word] |= bits;
    }
};

// the inverse of R, y -> {z : y in R[z]}, as unsorted lists with lazy deletion: the lists of long-lived
// classes grow to tens of thousands of keys, and removing one key from a sorted list moves all of them,
// while membership is cheap to check from the other side, in the small set R[z]
class InverseSets
{
public:
    bool contains(int64_t y) const
    {
        return slot_of.contains(y);
    }

    // y entered R[z]
    void add(int64_t y, int64_t z, const KeySets &reduced)
    {
        auto [slot, added] = slot_of.emplace(y, 0);
        if (added)
        {
            if (free_slots.empty())
            {
                *slot = pool.size();
                pool.emplace_back();
            }
            else
            {
                *slot = free_slots.back();
                free_slots.pop_back();
            }
        }
        List &list = pool[*slot];
        list.items.push_back(z);
        list.live++;
        compact(list, y, reduced);
    }

    // y left R[z]; the entry stays until the list is next collected
    void remove(int64_t y, const KeySets &reduced)
    {
        List &list = pool[*slot_of.find(y)];
        list.live--;
        list.stale = true;
        if (list.live == 0)
        {
            erase(y);
            return;
        }
        compact(list, y, reduced);
    }

    // every z with y in R[z], once each
    void collect(int64_t y, vector<int64_t> &out, const KeySets &reduced)
    {
        List &list = pool[*slot_of.find(y)];
        clean(list, y, reduced);
        out = list.items;
    }

    void erase(int64_t y)
    {
        if (const size_t *slot = slot_of.find(y))
        {
            pool[*slot] = List();
            free_slots.push_back(*slot);
            slot_of.erase(y);
        }
    }

    template <class Visit>
    void forEachKey(Visit visit) const
    {
        slot_of.forEach([&](int64_t key, size_t)
                        {
                            visit(key);
                        });
    }

    size_t size() const
    {
        return slot_of.size();
    }

    size_t getBytes() const
    {
        size_t bytes = slot_of.getBytes() + pool.capacity() * sizeof(List);
        for (const List &list : pool)
        {
            bytes += list.items.capacity() * sizeof(int64_t);
        }
        return bytes;
    }

private:
    class List
    {
    public:
        vector<int64_t> items;
        size_t live = 0;
        // whether a removal left entries behind; a key can be listed twice only after one
        bool stale = false;
    };

    void clean(List &list, int64_t y, const KeySets &reduced)
    {
        if (!list.stale)
        {
            return;
        }
        vector<int64_t> &items = list.items;
        size_t kept = 0;
        for (int64_t z : items)
        {
            if (reduced.holds(z, y))
            {
                items[kept++] = z;
            }
        }
        items.resize(kept);
        // a key that left and came back is listed twice
        sort(items.begin(), items.end());
        items.erase(unique(items.begin(), items.end()), items.end());
        assert(items.size() == list.live);
        list.stale = false;
        if (items.capacity() > 4 * items.size() + 16)
        {
            items.shrink_to_fit();
        }
    }

    // keep stale entries at most about half of the list
    void compact(List &list, int64_t y, const KeySets &reduced)
    {
        if (list.items.size() > 2 * list.live + 8)
        {
            clean(list, y, reduced);
        }
    }

    PivotMap<size_t> slot_of;
    vector<List> pool;
    vector<size_t> free_slots;
};

// the live classes of h1 in the order of their births, each with a symmetric bit plane of the edges whose set
// holds it (math.md M34 to M37); a plane lies in the part of the slab already taken (SlabStore) or, before that has
// room, in as many bytes as the sets have given back when the pass switches and as the slab saves by packing its
// edges
class ClassPlanes
{
public:
    class Plane
    {
    public:
        // (value, key) of the birth
        pair<double, int64_t> record;
        uint64_t *bits = nullptr;
        // empty for a plane in the slab
        vector<uint64_t> own;
        // a bit for each row that may hold one
        vector<uint64_t> rows;
    };

    explicit ClassPlanes(int n)
    {
        words = (n + 63) / 64;
        plane_words = static_cast<size_t>(n) * words;
        plane_room = (plane_words + 1) / 2 * 2;
    }

    // the bytes of the edges of the slab already taken, as many words of them; no plane may lie in them once the
    // slab is filled again; saved is what the slab would take beyond its bytes if its edges were pairs: with the
    // planes in it the words of slab and planes are still at most those of pairs (math.md M64)
    void lend(byte *region, size_t room, size_t saved)
    {
        this->region = region;
        this->room = room;
        this->saved = saved;
    }

    void addAllowance(size_t bytes)
    {
        allowance += bytes;
    }

    // whether that many planes fit, given the bytes about to be freed for them
    bool fits(size_t count, size_t bytes) const
    {
        return count <= room / plane_room + (bytes + saved) / (plane_words * sizeof(uint64_t));
    }

    // whether some would lie outside a slab of packed edges now, and none once a quarter more of it is taken, if
    // that many of its edges, of a word each, are taken before the last time the pass asks
    bool fitsSoon(size_t count, size_t left) const
    {
        return saved > 0 && count > room / plane_room && count * plane_room <= room + min(room / 4, left);
    }

    size_t getSlabWords() const
    {
        return slots * plane_room;
    }

    bool canAdd() const
    {
        return !spare.empty() || hasSlot() || owned + plane_words * sizeof(uint64_t) <= allowance + saved;
    }

    // a class whose plane is empty
    void add(const pair<double, int64_t> &record)
    {
        if (spare.empty())
        {
            Plane plane;
            if (hasSlot())
            {
                plane.bits = takeSlot();
            }
            else
            {
                plane.own.assign(plane_words, 0);
                plane.bits = plane.own.data();
                owned += plane_words * sizeof(uint64_t);
            }
            plane.rows.assign(words, 0);
            spare.push_back(std::move(plane));
        }
        planes.push_back(std::move(spare.back()));
        spare.pop_back();
        planes.back().record = record;
    }

    // the class ends, and its plane is cleared for another
    void erase(size_t p)
    {
        Plane plane = std::move(planes[p]);
        planes.erase(planes.begin() + p);
        forEachRow(plane, [&](size_t a)
                   {
                       fill_n(plane.bits + a * words, words, 0);
                   });
        fill(plane.rows.begin(), plane.rows.end(), 0);
        spare.push_back(std::move(plane));
    }

    // every edge that holds class q changes its mind on class p
    void toggle(size_t p, size_t q)
    {
        Plane &target = planes[p];
        const Plane &other = planes[q];
        forEachRow(other, [&](size_t a)
                   {
                       for (size_t k = a * words; k < (a + 1) * words; k++)
                       {
                           target.bits[k] ^= other.bits[k];
                       }
                   });
        for (int k = 0; k < words; k++)
        {
            target.rows[k] |= other.rows[k];
        }
    }

    void mark(size_t p, int a, int b)
    {
        Plane &plane = planes[p];
        plane.bits[static_cast<size_t>(a) * words + (b >> 6)] |= uint64_t(1) << (b & 63);
        plane.bits[static_cast<size_t>(b) * words + (a >> 6)] |= uint64_t(1) << (a & 63);
        plane.rows[a >> 6] |= uint64_t(1) << (a & 63);
        plane.rows[b >> 6] |= uint64_t(1) << (b & 63);
    }

    // false only if no edge at a holds the class
    bool mayMeet(size_t p, int a) const
    {
        return planes[p].rows[a >> 6] >> (a & 63) & 1;
    }

    // every vertex at which an edge may hold a class
    void markRows(vector<char> &marks) const
    {
        for (const Plane &plane : planes)
        {
            forEachRow(plane, [&](size_t a)
                       {
                           marks[a] = 1;
                       });
        }
    }

    const uint64_t *getRow(size_t p, int a) const
    {
        return planes[p].bits + static_cast<size_t>(a) * words;
    }

    const pair<double, int64_t> &getRecord(size_t p) const
    {
        return planes[p].record;
    }

    size_t size() const
    {
        return planes.size();
    }

    // the planes of their own move into the slab where it has room, before the sets take their bytes again
    void moveToSlab()
    {
        erase_if(spare, [](const Plane &plane)
                 {
                     return !plane.own.empty();
                 });
        for (Plane &plane : planes)
        {
            if (plane.own.empty() || (spare.empty() && !hasSlot()))
            {
                continue;
            }
            if (spare.empty())
            {
                plane.bits = takeSlot();
            }
            else
            {
                plane.bits = spare.back().bits;
                spare.pop_back();
            }
            copy(plane.own.begin(), plane.own.end(), plane.bits);
            vector<uint64_t>().swap(plane.own);
        }
    }

    void clear()
    {
        planes.clear();
        spare.clear();
        slots = 0;
        owned = 0;
        allowance = 0;
    }

private:
    int words;
    size_t plane_words;
    // the words whose place a plane takes: it starts where an edge does, of one word or of two
    size_t plane_room;
    // the spare planes are all zero
    vector<Plane> planes, spare;
    // the slab lent and its size in words
    byte *region = nullptr;
    size_t room = 0;
    size_t slots = 0;
    // the bytes the sets gave back, those the slab saves, and those of the planes outside it
    size_t allowance = 0;
    size_t saved = 0;
    size_t owned = 0;

    bool hasSlot() const
    {
        return (slots + 1) * plane_room <= room;
    }

    uint64_t *takeSlot()
    {
        uint64_t *bits = new (region + slots * plane_room * sizeof(uint64_t)) uint64_t[plane_words]();
        slots++;
        return bits;
    }

    template <class Visit>
    void forEachRow(const Plane &plane, Visit visit) const
    {
        for (int k = 0; k < words; k++)
        {
            for (uint64_t left = plane.rows[k]; left; left &= left - 1)
            {
                visit(static_cast<size_t>(k * 64 + countr_zero(left)));
            }
        }
    }
};

// idea from: Kapulkin and Kershaw, RedZeD (2026), sections 2 and 3, active enumeration
// h1 by homology in filtration order: a triangle is formed only if one of its edges is still an active
// birth, so almost none of the triangles that would be births in dimension two are ever generated
// idea from: Bauer, Matuszewski, Vejdemo-Johansson (2024): with the edges that come
// strictly before the new one as a graph, a triangle has the new edge as its youngest edge exactly when
// both other edges are in it, so no distances are read at all
// the edges arrive one at a time in filtration order, tree edges through addTree and the others through
// addBirth, so a caller can stream them without ever holding the edge list
class ActiveH1
{
public:
#if defined(HOMOLOGY_H1_LISTS)
    // small enough that the tests move some of their lists to the plane mid-stream
    static constexpr size_t LIST_WORK = 2;
#else
    // the entries the lists may mark and read a birth on average: uniform cubes of 32,000 and 64,000 points take
    // 135 and 137, a clique of thousands of coincident points thousands
    static constexpr size_t LIST_WORK = 1024;
#endif
    // the candidates a witness search reads at each end: cubes of 64,000 to 256,000 points leave no pair without
    // one at 32 (some at 16, at 0.62 of the certified end), and a miss only resumes the stream further; a cap
    // keeps copies of a point, which come first and are never strictly nearer, from costing a read each
    static constexpr size_t WITNESS_CANDIDATES = 32;
    // the candidates the whole check may read a pair on average, past one search's worth: cubes read 2.2, while
    // copies of a point read up to the cap on every pair and save nothing; past it the check gives up
    static constexpr size_t WITNESS_WORK = 4;
    // the pass moves to class planes when the triangles with another active edge are this many an edge over a block
    // of edges, and cost more in all than the planes take to write, at PLANE_WORK words each: the noisy circle has
    // 50 an edge, wide clouds next to none; asked once a block, as a test on every edge made those 1 to 4% slower
    static constexpr size_t PLANE_SEEDS = 1;
    static constexpr size_t PLANE_WORK = 16;
#if defined(HOMOLOGY_FORCE_PLANES)
    static constexpr size_t PLANE_BLOCK = 1;
#else
    static constexpr size_t PLANE_BLOCK = 4096;
#endif
    // at most 64, the bits of a word
#if defined(HOMOLOGY_MAX_PLANES)
    static constexpr size_t MAX_PLANES = HOMOLOGY_MAX_PLANES;
#else
    static constexpr size_t MAX_PLANES = 16;
#endif
    static_assert(MAX_PLANES <= 64);

    // lists says the earlier edges are kept as neighbour lists rather than a plane of n^2 bits; under a memory
    // budget the slabs are sized for the lists, which then stay: a hub costs time rather than memory
    // points, for a cloud whose vertices are all born at 0, lets the lists test an edge by its length instead
    explicit ActiveH1(int n, bool lists = false, bool movable = true, const PointDistances *points = nullptr)
        : planes(n)
    {
        this->n = n;
        this->lists = lists;
        this->movable = movable;
        this->points = points;
        words = (n + 63) / 64;
        if (lists)
        {
            neighbours.resize(n);
            if (!points)
            {
                marks[0].assign(n, 0);
                marks[1].assign(n, 0);
            }
        }
        else
        {
            before.assign(static_cast<size_t>(n) * words, 0);
        }
        by_vertex.resize(n);
        seen.assign(n, 0);
        seeds.resize(n);
    }

    // tree edges never start a cycle, but they are sides of triangles
    void addTree(int u, int v)
    {
        connect(u, v);
    }

    void addBirth(double value, int u, int v, vector<Interval> &intervals)
    {
        current_record = {value, Edge::getKey(u, v)};
        if (planar)
        {
            if (enumeratePlanes(u, v, value, intervals))
            {
                connect(u, v);
                return;
            }
            // a birth with no plane left
            toSets();
        }
        if (next_rank == numeric_limits<int>::max())
        {
            throw length_error("too many edges");
        }
        int x = next_rank++;
        enumerate(x, u, v, value, intervals);
        connect(u, v);
    }

    // two entries an edge, up to twice that while a list doubles, and each vertex's list and marks
    static size_t getListBytes(int n, size_t edges)
    {
        return 4 * sizeof(int) * edges + static_cast<size_t>(n) * (sizeof(vector<int>) + 2 * sizeof(int));
    }

    // a stream that goes on past the edges the lists were chosen for moves to the plane, whose size is fixed
    void usePlane()
    {
        if (!lists)
        {
            return;
        }
        before.assign(static_cast<size_t>(n) * words, 0);
        for (int a = 0; a < n; a++)
        {
            for (int b : neighbours[a])
            {
                before[static_cast<size_t>(a) * words + (b >> 6)] |= uint64_t(1) << (b & 63);
            }
        }
        // swapped, as assigning {} would keep the outer capacity
        vector<vector<int>>().swap(neighbours);
        marks = {};
        lists = false;
        cout << "Moved to the plane after " << next_rank << " births" << endl;
    }

    // the length of the pair (a, w) of a cloud as the stream computes it, the axes in the same order
    static double getLength(const PointDistances &points, int a, int w)
    {
        double key = 0.0;
        for (size_t k = 0; k < points.getDimension(); k++)
        {
            const double *values = points.getAxis(k);
            key = PointDistances::addSquare(key, values[a] - values[w]);
        }
        return PointDistances::getValue(key);
    }

    // whether the pair (a, w) of a cloud comes before the edge (value, key) in the stream
    static bool precedes(const PointDistances &points, int a, int w, const pair<double, int64_t> &edge)
    {
        // lengths compared, not keys: two keys can round to one length, which the stream then orders by key
        double value = getLength(points, a, w);
        return value < edge.first || (value == edge.first && Edge::getKey(min(a, w), max(a, w)) < edge.second);
    }

    // the same among all the points, for a pair the candidates leave without one; budget counts down the points
    // read; strictly on both legs, so u, v and their copies never count
    bool findWitness(int u, int v, double value, size_t &budget) const
    {
        for (int w = 0; w < n && budget > 0; w++)
        {
            budget--;
            if (getLength(*points, u, w) < value && getLength(*points, v, w) < value)
            {
                return true;
            }
        }
        return false;
    }

    // a witness search needs the cloud and the lists, whose first entries are the candidates
    bool canWitness() const
    {
        return lists && points;
    }

    // whether one of the first earlier neighbours of u or v, all taken before this pair, is strictly nearer
    // than value to the other end too: then the pair closes a triangle with two shorter edges (section 1.16);
    // the nearest come first, and the first usually is one; reads counts the candidates read
    bool hasWitness(int u, int v, double value, size_t &reads) const
    {
        for (int a : {u, v})
        {
            int b = a == u ? v : u;
            const vector<int> &list = neighbours[a];
            for (size_t k = 0; k < min(list.size(), WITNESS_CANDIDATES); k++)
            {
                // strictly: a leg as long as the pair could come after it in the stream
                reads++;
                if (getLength(*points, b, list[k]) < value)
                {
                    return true;
                }
            }
        }
        return false;
    }

    // a set is stored only while it is not empty, and its record with it
    bool isEmpty() const
    {
        return records.size() == 0 && planes.size() == 0;
    }

    bool isPlanar() const
    {
        return planar;
    }

    // the words from the start of the slab where class planes lie
    size_t getSlabWords() const
    {
        return planes.getSlabWords();
    }

    // the bytes of the edges of the slab already taken, as many words of them, whose place the class planes may use
    // until giveBack, and how many edges are left; called every PLANE_BLOCK edges, before they are made again past
    // the planes (SlabStore::renew), and moves to the planes if they are worth it
    void lend(byte *region, size_t room, size_t left, size_t saved = 0, size_t reach = 0)
    {
        planes.lend(region, room, saved);
        if (!planar && !lists && isWorthPlanes(left, reach))
        {
            toPlanes();
        }
    }

    // the planes were worth it and wait only for room in the slab (ClassPlanes::fitsSoon)
    bool isWaiting() const
    {
        return waiting;
    }

    // the same between two bands while they wait, however few edges the bands leave to the pass
    void lendAgain(byte *region, size_t room, size_t saved, size_t reach)
    {
        planes.lend(region, room, saved);
        waiting = inverse.size() > 0 && planes.fitsSoon(inverse.size(), reach);
        if (!waiting && inverse.size() > 0 && canHold())
        {
            toPlanes();
        }
    }

    // the edges of a band, in any order, that certainly change nothing join the graph, and the others move to its
    // front: how many are left to sort and take (math.md M65 to M68); an edge is safe if it has a common earlier
    // neighbour over two edges that hold no class, and no end of it meets an edge that holds one or a band's edge
    // without such a neighbour
    template <class Record>
    size_t takeSafe(Record *first, Record *last)
    {
        if (lists)
        {
            return last - first;
        }
        doubtful.assign(n, 0);
        // the edges that hold a class leave the graph for the search, and come back after it
        auto flipActive = [&]()
        {
            for (int a = 0; a < n; a++)
            {
                for (auto [rank, b] : by_vertex[a])
                {
                    before[static_cast<size_t>(a) * words + (b >> 6)] ^= uint64_t(1) << (b & 63);
                    doubtful[a] = 1;
                }
            }
        };
        // on planes every end of an edge that holds a class is a row some plane may meet (M61); an edge with one such end
        // is held back with its other end, as its common neighbours need not be witnesses, and one with none has only
        // witnesses (M68)
        if (planar)
        {
            planes.markRows(doubtful);
        }
        else
        {
            flipActive();
        }
        for (const Record *item = first; item != last; ++item)
        {
            auto [value, key] = Edge::unpack(*item);
            Edge edge = Edge::fromKey(key, value);
            if (!(doubtful[edge.u] & doubtful[edge.v]) &&
                ((planar && (doubtful[edge.u] | doubtful[edge.v])) || findCommon(edge.u, edge.v) == -1))
            {
                doubtful[edge.u] = doubtful[edge.v] = 1;
            }
        }
        if (!planar)
        {
            flipActive();
        }
        Record *kept = first;
        for (Record *item = first; item != last; ++item)
        {
            auto [value, key] = Edge::unpack(*item);
            Edge edge = Edge::fromKey(key, value);
            if (doubtful[edge.u] | doubtful[edge.v])
            {
                swap(*kept++, *item);
            }
            else
            {
                connect(edge.u, edge.v);
            }
        }
        return kept - first;
    }

    // leaves the slab before it is filled again, which makes its edges again (SlabStore::resize)
    void giveBack()
    {
        if (planar)
        {
            toSets();
        }
        planes.lend(nullptr, 0, 0);
        waiting = false;
    }

    void finish(vector<Interval> &intervals)
    {
        for (size_t p = 0; p < planes.size(); p++)
        {
            auto [value, key] = planes.getRecord(p);
            Edge edge = Edge::fromKey(key, value);
            intervals.emplace_back(1, value, numeric_limits<double>::infinity(), -1, -1, edge.index, -1);
        }
        // what is still referenced by some set is alive
        inverse.forEachKey([&](int64_t y)
                           {
                               auto [value, key] = *records.find(y);
                               Edge edge = Edge::fromKey(key, value);
                               intervals.emplace_back(1, value, numeric_limits<double>::infinity(), -1, -1, edge.index,
                                                      -1);
                           });
    }

private:
    int n;
    int words;
    bool lists;
    bool movable;
    // in a cloud the earlier edges are exactly the pairs before the current edge in (length, key) order, so a
    // test computes the length as the stream does and the lists only supply the candidates: no marks, and the
    // nearest neighbours, read first, close most triangles at once
    const PointDistances *points;
    // the entries the lists have marked and read: a hub makes every test read its whole list where the plane
    // stops at the first common bit, so past LIST_WORK a birth, and the n words a vertex that building the
    // plane costs, the plane takes over
    size_t list_work = 0;
    // adjacency of every edge before the current one in (value, index) order, one bit per pair
    vector<uint64_t> before;
    // or the same adjacency as lists, in the order the edges came; the earlier neighbours of u (side 0) and of
    // v (side 1) are marked with the edge's stamp the first time a test needs them
    vector<vector<int>> neighbours;
    array<vector<int>, 2> marks;
    array<int, 2> marked = {0, 0};
    int stamp = 0;
    int next_rank = 0;
    // only live sets are stored: a dense slot per birth would cost more than the edges themselves
    KeySets R;
    // (value, key) of each birth while it owns a set: a class stays in its own set until it dies, since a
    // set holds only ranks at or below its owner, so no other birth is ever read
    PivotMap<pair<double, int64_t>> records;
    pair<double, int64_t> current_record;
    InverseSets inverse;
    // active births by endpoint: (rank, other endpoint)
    vector<vector<pair<int, int>>> by_vertex;
    // the vertices a band's safe edges may not touch
    vector<char> doubtful;
    vector<char> seen;
    vector<int> seen_vertices;
    vector<vector<int>> seeds;
    vector<int64_t> bar, buffer, touched;
    // the edge being enumerated, which is not registered yet
    int64_t current = -1;
    // while planar, the classes and the edges that hold them are in the planes, and R, records, inverse and
    // by_vertex are empty
    ClassPlanes planes;
    bool planar = false;
    bool waiting = false;
    // the triangles with another active edge that the sets have met, and how many at the last block of edges
    size_t seeded = 0, seeded_before = 0;
    vector<uint64_t> common;

    bool isBefore(int a, int b) const
    {
        return (before[static_cast<size_t>(a) * words + (b >> 6)] >> (b & 63)) & 1;
    }

    void connect(int a, int b)
    {
        if (lists)
        {
            neighbours[a].push_back(b);
            neighbours[b].push_back(a);
            return;
        }
        before[static_cast<size_t>(a) * words + (b >> 6)] |= uint64_t(1) << (b & 63);
        before[static_cast<size_t>(b) * words + (a >> 6)] |= uint64_t(1) << (a & 63);
    }

    // the first vertex joined to both in the bit plane, or -1
    int findCommon(int u, int v) const
    {
        const uint64_t *rowU = &before[static_cast<size_t>(u) * words];
        const uint64_t *rowV = &before[static_cast<size_t>(v) * words];
        for (int k = 0; k < words; k++)
        {
            if (uint64_t shared = rowU[k] & rowV[k])
            {
                return k * 64 + countr_zero(shared);
            }
        }
        return -1;
    }

    static int64_t getTriangle(int u, int v, int w)
    {
        int a = min({u, v, w}), c = max({u, v, w});
        int b = u + v + w - a - c;
        return static_cast<int64_t>(c) * (c - 1) * (c - 2) / 6 + static_cast<int64_t>(b) * (b - 1) / 2 + a;
    }

    const vector<int> &getMarks(int side, int a)
    {
        if (marked[side] != stamp)
        {
            for (int w : neighbours[a])
            {
                marks[side][w] = stamp;
            }
            list_work += neighbours[a].size();
            marked[side] = stamp;
        }
        return marks[side];
    }

    // whether (a, w) is an earlier edge, a being u (side 0) or v (side 1)
    bool isEarlier(int side, int a, int w)
    {
        if (!lists)
        {
            return isBefore(a, w);
        }
        return points ? precedes(*points, a, w, current_record) : getMarks(side, a)[w] == stamp;
    }

    void enumerate(int x, int u, int v, double value, vector<Interval> &intervals)
    {
        if (lists && movable && list_work > LIST_WORK * static_cast<size_t>(x) + static_cast<size_t>(n) * words)
        {
            usePlane();
        }
        current = x;
        // ranks stay below the largest int, so the stamps never wrap
        stamp = x + 1;
        for (int w : seen_vertices)
        {
            seen[w] = 0;
            seeds[w].clear();
        }
        seen_vertices.clear();

        // step 1: triangles with another active edge
        for (int a : {u, v})
        {
            int b = a == u ? v : u;
            // (a, w) is an earlier active edge, so x is youngest exactly when (b, w) is earlier too
            for (auto [rank, w] : by_vertex[a])
            {
                if (isEarlier(b == u ? 0 : 1, b, w))
                {
                    if (!seen[w])
                    {
                        seen[w] = 1;
                        seen_vertices.push_back(w);
                        seeded++;
                    }
                    seeds[w].push_back(rank);
                }
            }
        }

        // a new birth starts as R[x] = {x}; most die at once in step 2, so the sets are only
        // stored once a triangle has to update them
        bool fresh = true;
        auto store = [&]()
        {
            if (fresh)
            {
                R.assign(x, {x});
                inverse.add(x, x, R);
                records.emplace(x, current_record);
                fresh = false;
            }
        };

        for (int w : seen_vertices)
        {
            store();
            bar.clear();
            if (R.contains(x))
            {
                bar = R.at(x);
            }
            for (int rank : seeds[w])
            {
                // a seed that became inactive meanwhile has r = 0
                if (R.contains(rank))
                {
                    RankSets::toggle(bar, R.at(rank), buffer);
                }
            }
            if (!bar.empty())
            {
                resolve(value, getTriangle(u, v, w), intervals);
            }
        }

        // step 2: if x is still active, one more triangle with x as youngest edge kills it
        if (fresh || R.contains(x))
        {
            int w = findLeftover(u, v);
            if (w != -1)
            {
                if (fresh)
                {
                    // x is still the singleton {x}, so it simply dies at its own value
                    return;
                }
                bar = R.at(x);
                resolve(value, getTriangle(u, v, w), intervals);
            }
        }

        store();
        if (R.contains(x))
        {
            by_vertex[u].emplace_back(x, v);
            by_vertex[v].emplace_back(x, u);
        }
    }

    // the bytes the planes may take at once: the conversion reads only R and the records
    size_t getListsBytes() const
    {
        size_t bytes = inverse.getBytes();
        for (const auto &list : by_vertex)
        {
            bytes += list.capacity() * sizeof(pair<int, int>);
        }
        return bytes;
    }

    // left is how many edges are to come before the planes must go back to sets
    bool isWorthPlanes([[maybe_unused]] size_t left, [[maybe_unused]] size_t reach)
    {
        waiting = false;
#if !defined(HOMOLOGY_FORCE_PLANES)
        size_t added = seeded - seeded_before;
        if (added < PLANE_SEEDS * PLANE_BLOCK)
        {
            seeded = seeded_before = 0;
            return false;
        }
        // the sets have to cost more than writing the planes does, so far and, at this rate, to the end of the slab
        seeded_before = seeded;
        size_t cost = (inverse.size() + 1) * n * words;
        if (PLANE_WORK * seeded <= cost || PLANE_WORK * (added / PLANE_BLOCK) * left <= cost)
        {
            return false;
        }
        // a plane outside the slab is memory of its own, which a short wait can spare
        waiting = planes.fitsSoon(inverse.size(), reach);
        if (waiting)
        {
            return false;
        }
#endif
        return canHold();
    }

    bool canHold() const
    {
        return inverse.size() <= MAX_PLANES && planes.fits(inverse.size(), getListsBytes());
    }

    void toPlanes()
    {
        vector<int64_t> live;
        inverse.forEachKey([&](int64_t y)
                           {
                               live.push_back(y);
                           });
        sort(live.begin(), live.end());
        planes.addAllowance(getListsBytes());
        inverse = InverseSets();
        for (auto &list : by_vertex)
        {
            vector<pair<int, int>>().swap(list);
        }
        for (int64_t y : live)
        {
            planes.add(*records.find(y));
        }
        R.forEachKey([&](int64_t z)
                     {
                         auto [value, key] = *records.find(z);
                         Edge edge = Edge::fromKey(key, value);
                         for (int64_t y : R.at(z))
                         {
                             planes.mark(lower_bound(live.begin(), live.end(), y) - live.begin(), edge.u, edge.v);
                         }
                     });
        planes.addAllowance(R.getBytes() + records.getBytes());
        R = KeySets();
        records = PivotMap<pair<double, int64_t>>();
        planar = true;
        cout << "Moved to class planes, " << live.size() << " classes alive" << endl;
    }

    // the sets again, with new ranks from 0: no old one is left, the classes keep their order and come before every
    // other edge, so a set still holds no rank above its owner's
    void toSets()
    {
        planes.moveToSlab();
        size_t live = planes.size();
        cout << "Back to sets, " << live << " classes alive" << endl;
        next_rank = static_cast<int>(live);
        for (int a = 0; live > 0 && a < n; a++)
        {
            bool met = false;
            for (size_t p = 0; p < live; p++)
            {
                met = met || planes.mayMeet(p, a);
            }
            for (int k = a >> 6; met && k < words; k++)
            {
                uint64_t held = 0;
                for (size_t p = 0; p < live; p++)
                {
                    held |= planes.getRow(p, a)[k];
                }
                if (k == a >> 6)
                {
                    // the edges to later vertices
                    held &= ~((uint64_t(2) << (a & 63)) - 1);
                }
                for (; held; held &= held - 1)
                {
                    int b = k * 64 + countr_zero(held);
                    int64_t key = Edge::getKey(a, b);
                    vector<int64_t> set;
                    // only the value of a class's own edge is ever read
                    double value = 0.0;
                    int z = -1;
                    for (size_t p = 0; p < live; p++)
                    {
                        if (planes.getRecord(p).second == key)
                        {
                            z = static_cast<int>(p);
                            value = planes.getRecord(p).first;
                        }
                        if (planes.getRow(p, a)[k] >> (b & 63) & 1)
                        {
                            set.push_back(static_cast<int64_t>(p));
                        }
                    }
                    if (z == -1)
                    {
                        z = next_rank++;
                    }
                    R.assign(z, set);
                    for (int64_t y : set)
                    {
                        inverse.add(y, z, R);
                    }
                    records.emplace(z, {value, key});
                    by_vertex[a].emplace_back(z, b);
                    by_vertex[b].emplace_back(z, a);
                }
            }
        }
        planes.clear();
        planar = false;
        seeded = seeded_before = 0;
    }

    // the edge on the planes (math.md M60): every triangle on it must sum to the same classes, so one that differs
    // from the first ends the youngest class in the difference; false if it starts a class and no plane is left
    bool enumeratePlanes(int u, int v, double value, vector<Interval> &intervals)
    {
        const uint64_t *rowU = &before[static_cast<size_t>(u) * words];
        const uint64_t *rowV = &before[static_cast<size_t>(v) * words];
        // a class with no edge at u or v is in none of the sums
        array<size_t, 64> used;
        size_t count = 0;
        for (size_t p = 0; p < planes.size(); p++)
        {
            if (planes.mayMeet(p, u) || planes.mayMeet(p, v))
            {
                used[count++] = p;
            }
        }
        if (count == 0)
        {
            for (int k = 0; k < words; k++)
            {
                if (rowU[k] & rowV[k])
                {
                    return true;
                }
            }
        }
        common.resize(words);
        uint64_t *shared = common.data();
        uint64_t any = 0;
        for (int k = 0; k < words; k++)
        {
            shared[k] = rowU[k] & rowV[k];
            any |= shared[k];
        }
        if (!any)
        {
            if (planes.size() == MAX_PLANES || !planes.canAdd())
            {
                return false;
            }
            planes.add(current_record);
            planes.mark(planes.size() - 1, u, v);
            return true;
        }
        // bit q for class used[q]
        auto getSum = [&](int w)
        {
            uint64_t sum = 0;
            for (size_t q = 0; q < count; q++)
            {
                uint64_t sides = planes.getRow(used[q], u)[w >> 6] ^ planes.getRow(used[q], v)[w >> 6];
                sum |= (sides >> (w & 63) & 1) << q;
            }
            return sum;
        };
        int first = 0;
        while (!shared[first])
        {
            first++;
        }
        uint64_t held = getSum(first * 64 + countr_zero(shared[first]));
        // all the triangles agree on a class passed here, so no later difference holds it
        for (size_t q = 0; q < count;)
        {
            const uint64_t *sideU = planes.getRow(used[q], u);
            const uint64_t *sideV = planes.getRow(used[q], v);
            uint64_t flip = held >> q & 1 ? ~uint64_t(0) : 0;
            uint64_t odd = 0;
            for (int k = 0; k < words; k++)
            {
                odd |= shared[k] & (sideU[k] ^ sideV[k] ^ flip);
            }
            if (!odd)
            {
                q++;
                continue;
            }
            int k = 0;
            while (!(shared[k] & (sideU[k] ^ sideV[k] ^ flip)))
            {
                k++;
            }
            int w = k * 64 + countr_zero(shared[k] & (sideU[k] ^ sideV[k] ^ flip));
            uint64_t sum = held ^ getSum(w);
            size_t j = 63 - countl_zero(sum);
            for (uint64_t rest = sum ^ uint64_t(1) << j; rest; rest &= rest - 1)
            {
                planes.toggle(used[countr_zero(rest)], used[j]);
            }
            if (held >> j & 1)
            {
                held ^= sum;
            }
            auto [birth, key] = planes.getRecord(used[j]);
            if (birth != value)
            {
                intervals.emplace_back(1, birth, value, -1, -1, Edge::fromKey(key, birth).index, getTriangle(u, v, w));
            }
            // class j leaves, and the ones after it move down
            planes.erase(used[j]);
            uint64_t below = (uint64_t(1) << j) - 1;
            held = (held & below) | (held >> 1 & ~below);
            count--;
            for (size_t p = j; p < count; p++)
            {
                used[p] = used[p + 1] - 1;
            }
        }
        for (; held; held &= held - 1)
        {
            planes.mark(used[countr_zero(held)], u, v);
        }
        return true;
    }

    // any vertex joined to both ends by earlier edges closes a triangle with x as youngest edge
    int findLeftover(int u, int v)
    {
        if (lists && points)
        {
            // the shorter list's candidates, nearest first, each tested against the other end by its length
            int a = neighbours[u].size() <= neighbours[v].size() ? u : v;
            int b = a == u ? v : u;
            for (int w : neighbours[a])
            {
                list_work++;
                if (!seen[w] && precedes(*points, b, w, current_record))
                {
                    return w;
                }
            }
            return -1;
        }
        if (lists)
        {
            // one end's list read against the other's marks: an end already marked, else the shorter list marked
            int side = marked[0] == stamp ? 0 : (marked[1] == stamp ? 1 : (neighbours[u].size() <= neighbours[v].size()
                                                                            ? 0 : 1));
            const vector<int> &own = getMarks(side, side == 0 ? u : v);
            for (int w : neighbours[side == 0 ? v : u])
            {
                list_work++;
                if (own[w] == stamp && !seen[w])
                {
                    return w;
                }
            }
            return -1;
        }
        const uint64_t *rowU = &before[static_cast<size_t>(u) * words];
        const uint64_t *rowV = &before[static_cast<size_t>(v) * words];
        for (int k = 0; k < words; k++)
        {
            uint64_t common = rowU[k] & rowV[k];
            while (common)
            {
                int w = k * 64 + countr_zero(common);
                common &= common - 1;
                if (!seen[w])
                {
                    return w;
                }
            }
        }
        return -1;
    }

    // the triangle kills the youngest class in bar; every set holding it absorbs bar
    void resolve(double value, int64_t triangle, vector<Interval> &intervals)
    {
        int64_t j = bar.back();
        // copied first: j's own set may empty below, and its record goes with it
        auto [birth, key] = *records.find(j);
        inverse.collect(j, touched, R);
        for (int64_t z : touched)
        {
            vector<int64_t> &set = R.at(z);
            RankSets::toggle(set, bar, buffer);
            // every y in bar changed membership in R[z]
            for (int64_t y : bar)
            {
                if (y != j)
                {
                    if (binary_search(set.begin(), set.end(), y))
                    {
                        inverse.add(y, z, R);
                    }
                    else
                    {
                        inverse.remove(y, R);
                    }
                }
            }
            if (set.empty())
            {
                R.erase(z);
                if (z != current)
                {
                    unregister(z);
                }
                records.erase(z);
            }
        }
        inverse.erase(j);

        if (birth != value)
        {
            intervals.emplace_back(1, birth, value, -1, -1, Edge::fromKey(key, birth).index, triangle);
        }
    }

    void unregister(int64_t rank)
    {
        auto [value, key] = *records.find(rank);
        Edge edge = Edge::fromKey(key, value);
        for (int a : {edge.u, edge.v})
        {
            auto &list = by_vertex[a];
            for (size_t k = 0; k < list.size(); k++)
            {
                if (list[k].first == rank)
                {
                    list[k] = list.back();
                    list.pop_back();
                    break;
                }
            }
        }
    }
};

// idea from: Kapulkin and Kershaw, RedZeD (2026), sections 2 and 3, active enumeration, with one static order
// for any top degree K: the simplices whose youngest edge
// is x = uv form a tree, whose children add a vertex below the others joined to all of them by edges before x; a
// simplex's youngest facet is its parent, and one with a child is a birth (the cone lemma), so the walk visits every
// simplex after its facets and never descends from a death; every simplex up to dimension K is reduced, and of the
// (K+1)-simplices only the children of a live K-simplex, as in the h1 to h3 passes
// Top fixes K when the code is compiled, so that the arrays of a simplex have a size and the loops over its vertices
// a length known then; Top = 0 takes K as given
// Rows keeps the graph as neighbour rows with edge ranks, for a graph whose planes would dwarf its edges: each star
// is then walked on small planes of its own, whose vertices are the link's, in ascending order, and u and v after
// them (math.md M57)
template <int Top, bool Rows = false>
class ActiveHk
{
public:
    ActiveHk(int n, int top, vector<pair<double, int64_t>> births, const vector<H0Merge> &merges) : table(n, top)
    {
        this->n = n;
        this->top = top;
        assert(Top == 0 || Top == top);
        words = Rows ? 0 : (n + 63) / 64;

        // every edge in filtration order, merged in place from the back
        size_t count = births.size();
        edges = std::move(births);
        edges.resize(count + merges.size());
        tree.assign(edges.size(), false);
        size_t k = edges.size();
        size_t b = count;
        for (size_t t = merges.size(); t > 0; t--)
        {
            pair<double, int64_t> edge(merges[t - 1].edge.value, merges[t - 1].edge.index);
            while (b > 0 && edges[b - 1] > edge)
            {
                edges[--k] = edges[--b];
            }
            edges[--k] = edge;
            tree[k] = true;
        }

        reduced.resize(top + 1);
        reduced[top].useFilter();
        inverse.resize(top + 1);
        if constexpr (Top == 0)
        {
            limits.assign(top + 2, 0);
            chain.assign(top + 2, 0);
            keys.assign(top + 2, 0);
            indices.assign(top + 2, 0);
            fresh.assign(top + 2, false);
            sorted.assign(top + 2, 0);
            prefix.assign(top + 3, 0);
            suffix.assign(top + 3, 0);
            facets.assign(top + 2, 0);
            alive_facets.assign(top + 2, 0);
            suspects.assign(top + 2, 0);
        }
        if constexpr (Rows)
        {
            buildRows();
            places.assign(n, -1);
            size_t flag_words = (edges.size() + 63) / 64;
            projected_of.assign(flag_words, 0);
            sides_of.assign(top > 1 ? flag_words : 0, 0);
            lower_of.assign(top > 2 ? flag_words : 0, 0);
        }
        else
        {
            allocate(n);
        }
    }

    // whether the colex index of every simplex up to dimension top fits int64_t: the largest binomial coefficient
    // up to C(n, top + 1), not that one alone (n = 67, top = 66); and the keys, one per birth, so at most
    // the simplices of dimensions 1 to top (a complete graph of 65 vertices to h64 has 2^64 - 65 births)
    static bool fits(int n, int top)
    {
        int k = top < n ? top + 1 : n;
        if (BinomialTable::choose(n, min(k, n / 2)) == -1)
        {
            return false;
        }
        int64_t simplices = 0;
        for (int d = 1; d <= min(top, n - 1); d++)
        {
            int64_t count = BinomialTable::choose(n, d + 1);
            if (count == -1 || count > (int64_t(1) << 62) - simplices)
            {
                return false;
            }
            simplices += count;
        }
        return true;
    }

    void run(vector<Interval> &intervals)
    {
        for (size_t r = 0; r < edges.size(); r++)
        {
            first_key = next_key;
            stored = false;
            Edge edge = Edge::fromIndex(edges[r].second, edges[r].first);
            // a tree edge has no common earlier neighbour, so no triangle with it youngest (the cone lemma)
            if (!tree[r])
            {
                value = edges[r].first;
                chain[0] = edge.u;
                chain[1] = edge.v;
                keys[1] = next_key++;
                indices[1] = edges[r].second;
                fresh[1] = true;
                if constexpr (Rows)
                {
                    openStar(r, edge.u, edge.v);
                }
                else
                {
                    const uint64_t *rowU = getRow(before, edge.u);
                    const uint64_t *rowV = getRow(before, edge.v);
                    uint64_t *common = getCandidates(1);
                    for (int k = 0; k < words; k++)
                    {
                        common[k] = rowU[k] & rowV[k];
                    }
                }
                limits[1] = words;
                if (!addStar(chain[0], chain[1], intervals))
                {
                    descend(getDepth<1>(), intervals);
                }
                if (stored)
                {
                    starts.push_back(first_key);
                    start_ranks.push_back(static_cast<int>(r));
                }
            }
            if constexpr (Rows)
            {
                closeStar();
            }
            else
            {
                setBit(before, edge.u, edge.v);
            }
        }
        for (int d = 1; d <= top; d++)
        {
            inverse[d].forEachKey([&](int64_t y)
                                  {
                                      intervals.emplace_back(d, getValue(y), numeric_limits<double>::infinity(), -1,
                                                             -1);
                                  });
        }
#if !defined(NDEBUG)
        // every listed top simplex projects its edges once and an unlisted one none: a stale count changes no bar,
        // only masks less, so the tests check it here
        uint64_t projections = 0;
        projected_count.forEach([&](int64_t, uint64_t count)
                                {
                                    projections += count;
                                });
        assert(projections == listed.size() * uint64_t(top + 1) * uint64_t(top) / 2);
#endif
        if constexpr (Rows)
        {
            cout << "Walked on neighbour rows" << endl;
        }
        if (masked > 0)
        {
            cout << "Masked " << masked << " simplices of dimension " << top << endl;
        }
        if (stars > 0)
        {
            cout << "Skipped " << stars << " stars, " << written << " of them with sets written down" << endl;
        }
    }

private:
    // a depth of the walk: a constant when the top degree is fixed at compile time, so that each depth is compiled on
    // its own
    template <int D>
    using Depth = conditional_t<Top == 0, int, integral_constant<int, D>>;
    template <class T>
    using Levels = conditional_t<Top == 0, vector<T>, array<T, Top + 3>>;

    static auto getNext(int d)
    {
        return d + 1;
    }

    template <int D>
    static auto getNext(integral_constant<int, D>)
    {
        return integral_constant<int, D + 1>();
    }

    int getTop() const
    {
        return Top == 0 ? top : Top;
    }

    // the depth of a child of a top simplex
    Depth<Top + 1> getLast() const
    {
        if constexpr (Top == 0)
        {
            return top + 1;
        }
        else
        {
            return {};
        }
    }

    template <int D>
    static Depth<D> getDepth()
    {
        if constexpr (Top == 0)
        {
            return D;
        }
        else
        {
            return {};
        }
    }

    int n;
    int top;
    int words;
    BinomialTable table;
    vector<pair<double, int64_t>> edges;
    vector<bool> tree;
    // one bit per vertex pair: the edges before the current one, and the edges of some live, listed top simplex
    vector<uint64_t> before, projected;
    // Rows: each vertex's neighbours in ascending order with the rank of the edge; the same planes' bits by rank, for
    // all edges; and the vertices of the current star, with the place of each vertex in it or -1
    // two entries an edge, and ranks are ints, so a start fits 32 bits
    vector<uint32_t> row_start;
    vector<pair<int, int>> row_entries;
    vector<uint64_t> sides_of, lower_of, projected_of;
    vector<int> names, places;
    // 64 bits: an edge can lie in more than 2^32 live top simplices (an 18-partite graph to h17)
    PivotMap<uint64_t> projected_count;
    PivotMap<char> listed;
    // per dimension d: colex index of a d-simplex -> sorted keys of d-simplices, and the inverse
    vector<KeySets> reduced;
    vector<InverseSets> inverse;
    // a key is the position of a birth in the walk, which within one dimension is the order of the walk; starts
    // holds the first key of each edge whose star stored a new class, and start_ranks its rank, so that a key that
    // outlives its star gives its value (math.md M53); ranks are ints (getActivePass)
    int64_t next_key = 0, first_key = 0;
    bool stored = false;
    vector<int64_t> starts;
    vector<int> start_ranks;
    double value = 0;
    // the walk, per depth d: the simplex chain[0 .. d] (the edge, then its other vertices descending), its key and
    // colex index, whether it is a birth still the implicit singleton, and the candidates for its children
    vector<uint64_t> candidates;
    Levels<int> limits{}, chain{};
    Levels<int64_t> keys{}, indices{};
    Levels<char> fresh{};
    // scratch: the vertices sorted, the colex sums from the front and (shifted) from the back, the facets' indices
    Levels<int> sorted{};
    Levels<int64_t> prefix{}, suffix{}, facets{};
    vector<int64_t> bar, buffer, touched;
    vector<uint64_t> seen;
    int64_t masked = 0;
    // for the masks of the children of one simplex of dimension top - 1: the earlier neighbours of the children
    // processed so far, and of those of them that were listed
    vector<uint64_t> witnessed, obstructed;
    bool listed_last = false;
    // the vertices a of that simplex s for which every edge of s - a is projected, found when a mask first needs them
    Levels<int> alive_facets{};
    int alive_count = 0;
    Levels<int> suspects{};
    int suspect_count = 0;
    bool alive_stale = true;
    // the edges of the simplices of dimensions 2 to top - 1 that hold a set, as projected for the top ones
    vector<uint64_t> lower;
    // the edges that hold a set themselves
    vector<uint64_t> sides;
    PivotMap<uint64_t> lower_count;
    // the whole stars: a smaller one costs the walk less than its test
#if defined(HOMOLOGY_STAR_MIN)
    static constexpr int64_t STAR_MIN = HOMOLOGY_STAR_MIN;
#else
    static constexpr int64_t STAR_MIN = 4;
#endif
    static_assert(STAR_MIN >= 1, "an empty link has no first triangle");
    static constexpr int STAR_ANCHORS = 16;
    static constexpr int STAR_TRIES = 2;
    static constexpr int STAR_PASSES = 8;
    // stars done without a walk, those of them that were given a set, and the sets
    int64_t stars = 0, written = 0, installed = 0;
    vector<uint64_t> star_reached, star_rows;
    // the apex of the last cone link at each vertex, tried first on the next
    vector<int> star_apex;
    // the dismantled link's vertices past the anchor's neighbours, in the order they were reached, each with the
    // reached vertex that dominated it; and the simplices of the link whose new simplex was given a set
    vector<pair<int, int>> star_steps;
    vector<vector<int>> star_written;
    vector<int> star_simplex, star_vertices;
    vector<int64_t> star_set;

    // the planes and scratch rows for vertices 0 .. size - 1, words words each
    void allocate(int size)
    {
        size_t plane = static_cast<size_t>(size) * words;
        before.assign(plane, 0);
        projected.assign(plane, 0);
        if (top >= 2)
        {
            sides.assign(plane, 0);
        }
        if (top >= 3)
        {
            lower.assign(plane, 0);
        }
        candidates.assign(static_cast<size_t>(top + 2) * words, 0);
        seen.assign(words, 0);
        witnessed.assign(words, 0);
        obstructed.assign(words, 0);
#if !defined(HOMOLOGY_NO_STARS)
        if (top >= 2)
        {
            star_reached.assign(words, 0);
            star_rows.assign(static_cast<size_t>(top + 1) * words, 0);
        }
#endif
    }

    // idea from: Bauer, Ripser (2021), sorted neighbour lists below the threshold
    // each row is filled from its end, so that its start needs no second array
    void buildRows()
    {
        row_start.assign(n + 1, 0);
        for (auto [value, index] : edges)
        {
            Edge edge = Edge::fromIndex(index, value);
            row_start[edge.u]++;
            row_start[edge.v]++;
        }
        partial_sum(row_start.begin(), row_start.end(), row_start.begin());
        row_entries.resize(row_start[n]);
        for (size_t x = 0; x < edges.size(); x++)
        {
            Edge edge = Edge::fromIndex(edges[x].second, edges[x].first);
            row_entries[--row_start[edge.u]] = {edge.v, static_cast<int>(x)};
            row_entries[--row_start[edge.v]] = {edge.u, static_cast<int>(x)};
        }
        for (int a = 0; a < n; a++)
        {
            sort(row_entries.begin() + row_start[a], row_entries.begin() + row_start[a + 1]);
        }
    }

    // the planes of the star of the edge uv of rank x: its link's vertices in ascending order, then u and v
    void openStar(size_t x, int u, int v)
    {
        names.clear();
        const pair<int, int> *i = row_entries.data() + row_start[u], *iEnd = row_entries.data() + row_start[u + 1];
        const pair<int, int> *j = row_entries.data() + row_start[v], *jEnd = row_entries.data() + row_start[v + 1];
        while (i != iEnd && j != jEnd)
        {
            if (i->first < j->first)
            {
                i = seekVertex(i, iEnd, j->first);
                continue;
            }
            if (j->first < i->first)
            {
                j = seekVertex(j, jEnd, i->first);
                continue;
            }
            if (static_cast<size_t>(max(i->second, j->second)) < x)
            {
                names.push_back(i->first);
            }
            ++i;
            ++j;
        }
        int size = static_cast<int>(names.size());
        names.push_back(u);
        names.push_back(v);
        for (int a = 0; a < size + 2; a++)
        {
            places[names[a]] = a;
        }
        words = (size + 2 + 63) / 64;
        allocate(size + 2);
        chain[0] = size;
        chain[1] = size + 1;
        uint64_t *common = getCandidates(1);
        for (int a = 0; a < size; a++)
        {
            common[a >> 6] |= uint64_t(1) << (a & 63);
        }
        for (int a = 0; a < size + 2 && size > 0; a++)
        {
            const pair<int, int> *entry = row_entries.data() + row_start[names[a]];
            const pair<int, int> *last = row_entries.data() + row_start[names[a] + 1];
            // a hub's long row is searched for the few vertices of a small star, not read
            if (last - entry > 16 * static_cast<int64_t>(size + 2))
            {
                for (int b = 0; b < size + 2; b++)
                {
                    // u and v come after the link's ascending vertices
                    const pair<int, int> *at = lower_bound(entry, last, pair(names[b], 0));
                    if (at != last && at->first == names[b])
                    {
                        openEdge(x, a, b, at->second);
                    }
                }
                continue;
            }
            for (; entry != last; ++entry)
            {
                if (places[entry->first] >= 0)
                {
                    openEdge(x, a, places[entry->first], entry->second);
                }
            }
        }
    }

    // the bits of the edge of this rank, between the places a and b of the star of rank x
    void openEdge(size_t x, int a, int b, int rank)
    {
        if (static_cast<size_t>(rank) >= x)
        {
            return;
        }
        size_t word = static_cast<size_t>(a) * words + (b >> 6);
        uint64_t bit = uint64_t(1) << (b & 63);
        before[word] |= bit;
        projected[word] |= getFlag(projected_of, rank) ? bit : 0;
        if (getTop() > 1)
        {
            sides[word] |= getFlag(sides_of, rank) ? bit : 0;
        }
        if (getTop() > 2)
        {
            lower[word] |= getFlag(lower_of, rank) ? bit : 0;
        }
    }

    // idea from: Bauer, Ripser (2021), sparse coboundary enumeration
    // the first entry at or after vertex: a few linear steps, then a search, as a hub's long row can meet a short one
    static const pair<int, int> *seekVertex(const pair<int, int> *position, const pair<int, int> *end, int vertex)
    {
        for (int step = 0; step < 8 && position != end && position->first < vertex; step++)
        {
            ++position;
        }
        if (position == end || position->first >= vertex)
        {
            return position;
        }
        return lower_bound(position, end, pair(vertex, 0));
    }

    void closeStar()
    {
        for (int a : names)
        {
            places[a] = -1;
        }
        names.clear();
    }

    static bool getFlag(const vector<uint64_t> &flags, int64_t rank)
    {
        return (flags[rank >> 6] >> (rank & 63)) & 1;
    }

    int64_t getRank(int a, int b) const
    {
        auto first = row_entries.begin() + row_start[a], last = row_entries.begin() + row_start[a + 1];
        auto at = lower_bound(first, last, pair(b, 0));
        return at != last && at->first == b ? at->second : -1;
    }

    // the vertex that a place in the planes stands for
    int getName(int a) const
    {
        if constexpr (Rows)
        {
            return names[a];
        }
        return a;
    }

    // an edge ab, by its vertices, enters or leaves a plane of live edges
    void mark(vector<uint64_t> &plane, vector<uint64_t> &flags, int a, int b, bool on)
    {
        if constexpr (Rows)
        {
            int64_t rank = getRank(a, b);
            uint64_t bit = uint64_t(1) << (rank & 63);
            flags[rank >> 6] = on ? flags[rank >> 6] | bit : flags[rank >> 6] & ~bit;
            a = places[a];
            b = places[b];
            if (a < 0 || b < 0)
            {
                return;
            }
        }
        if (on)
        {
            setBit(plane, a, b);
        }
        else
        {
            clearBit(plane, a, b);
        }
    }

    const uint64_t *getRow(const vector<uint64_t> &bits, int a) const
    {
        return bits.data() + static_cast<size_t>(a) * words;
    }

    bool getBit(const vector<uint64_t> &bits, int a, int b) const
    {
        return (bits[static_cast<size_t>(a) * words + (b >> 6)] >> (b & 63)) & 1;
    }

    void setBit(vector<uint64_t> &bits, int a, int b)
    {
        bits[static_cast<size_t>(a) * words + (b >> 6)] |= uint64_t(1) << (b & 63);
        bits[static_cast<size_t>(b) * words + (a >> 6)] |= uint64_t(1) << (a & 63);
    }

    void clearBit(vector<uint64_t> &bits, int a, int b)
    {
        bits[static_cast<size_t>(a) * words + (b >> 6)] &= ~(uint64_t(1) << (b & 63));
        bits[static_cast<size_t>(b) * words + (a >> 6)] &= ~(uint64_t(1) << (a & 63));
    }

    uint64_t *getCandidates(int d)
    {
        return candidates.data() + static_cast<size_t>(d) * words;
    }

    double getValue(int64_t key) const
    {
        if (key >= first_key)
        {
            return value;
        }
        auto after = upper_bound(starts.begin(), starts.end(), key);
        assert(after != starts.begin());
        return edges[start_ranks[after - starts.begin() - 1]].first;
    }

    // the colex index of chain[0 .. d] and of each of its facets, facets[p] without sorted[p]; a simplex above the
    // top has only its facets', as its own may not fit (-1)
    template <class D>
    int64_t getIndices(D d)
    {
        // by insertion: the vertices after the edge's come in descending order
        for (int i = 0; i <= d; i++)
        {
            int a = getName(chain[d - i]);
            int k = i;
            for (; k > 0 && sorted[k - 1] > a; k--)
            {
                sorted[k] = sorted[k - 1];
            }
            sorted[k] = a;
        }
        prefix[0] = 0;
        for (int i = 0; i <= min<int>(d, getTop()); i++)
        {
            prefix[i + 1] = prefix[i] + table.getCoefficient(sorted[i], i + 1);
        }
        suffix[d + 1] = 0;
        for (int i = d; i >= 0; i--)
        {
            suffix[i] = suffix[i + 1] + (i > 0 ? table.getCoefficient(sorted[i], i) : 0);
        }
        for (int p = 0; p <= d; p++)
        {
            facets[p] = prefix[p] + suffix[p + 1];
        }
        return d <= getTop() ? prefix[d + 1] : -1;
    }

    // the simplex at depth d is a live class from now on
    void store(int d)
    {
        reduced[d].assign(indices[d], {keys[d]});
        inverse[d].add(keys[d], indices[d], reduced[d]);
        fresh[d] = false;
        stored = true;
        projectLower(d, indices[d], 1);
    }

    // idea from: Boissonnat and Pritam (2020), edge domination, and Dey, Fan and Wang (2014), annotation transfer; the
    // star of the fresh edge uv without its reduction, whose earlier link C is the candidates of depth 1
    // (math.md): if no live set of dimension 2 to top touches an edge uw, vw with w in C, and C is dismantled to
    // a vertex or, for h2 alone, connected, every new simplex past the first triangle has an empty set (M11); if one
    // does and C is dismantled, the sets are written down by its contraction (M16, M18; the same rule before: Bertrand
    // and Najman (2024), Morse frames), and every later bar is the reduction's, its sets maybe not; whether it was done
    bool addStar(int u, int v, vector<Interval> &intervals)
    {
#if defined(HOMOLOGY_NO_STARS)
        // the checked build without stars, whose tests still see the masks
        if (true)
#else
        if (getTop() < 2)
#endif
        {
            return false;
        }
        const uint64_t *link = getCandidates(1);
        int start = 0;
        while (start < words && !link[start])
        {
            start++;
        }
        int64_t size = 0;
        for (int k = start; k < words; k++)
        {
            size += popcount(link[k]);
        }
        if (size < STAR_MIN)
        {
            return false;
        }
        // only now, as most links of a thin graph end here
        uint64_t alive_sides = 0;
        for (int k = start; k < words; k++)
        {
            alive_sides |= link[k] & (getAlive(u, k) | getAlive(v, k));
        }
        bool clear = !alive_sides;
        int first = start * 64 + countr_zero(link[start]);
        int anchor = -1;
        // h2 alone, with nothing to write, needs only a connected link
        if (getTop() == 2 && clear)
        {
            if (!isConnected(first, start))
            {
                return false;
            }
        }
        else
        {
            anchor = getContraction(u, v, start, size);
            if (anchor < 0)
            {
                return false;
            }
        }
        // the first triangle kills the new h1 class and leaves R[uv] = R[uw] + R[vw], the same for every w
        chain[2] = first;
        addSimplex(getDepth<2>(), intervals);
        assert(!fresh[1]);
        stars++;
        if (!clear)
        {
            int64_t had = installed;
            writeStar(u, v, anchor);
            written += installed > had;
        }
#if defined(HOMOLOGY_SHADOW_SKIP)
        checkStar(u, v);
#endif
        return true;
    }

    // the word k of the row of a: the edges at a of the live sets of dimensions 2 to top
    uint64_t getAlive(int a, int k) const
    {
        uint64_t row = getRow(projected, a)[k];
        return getTop() > 2 ? row | getRow(lower, a)[k] : row;
    }

    // connectivity of the link, by covering it from at most STAR_ANCHORS anchors
    bool isConnected(int first, int start)
    {
        const uint64_t *link = getCandidates(1);
        fill(star_reached.begin() + start, star_reached.end(), 0);
        int anchor = first;
        for (int round = 0; round < STAR_ANCHORS; round++)
        {
            const uint64_t *rowA = getRow(before, anchor);
            star_reached[anchor >> 6] |= uint64_t(1) << (anchor & 63);
            bool joined = round == 0;
            int next = -1;
            for (int k = start; k < words; k++)
            {
                joined = joined || (rowA[k] & star_reached[k]);
                star_reached[k] |= rowA[k] & link[k];
                uint64_t left = link[k] & ~star_reached[k];
                if (next < 0 && left)
                {
                    next = k * 64 + countr_zero(left);
                }
            }
            if (!joined || next < 0)
            {
                return joined;
            }
            anchor = next;
        }
        return false;
    }

    // a vertex of the link joined to all its others, or -1: such a vertex is a neighbour of every vertex x that some
    // candidate misses, so only the neighbours of x stay candidates (math.md M55)
    int getApex(int start)
    {
        const uint64_t *link = getCandidates(1);
        copy(link + start, link + words, star_reached.begin() + start);
        for (int k = start; k < words; k++)
        {
            while (star_reached[k])
            {
                int a = k * 64 + countr_zero(star_reached[k]);
                const uint64_t *rowA = getRow(before, a);
                int x = -1;
                for (int m = start; m < words && x < 0; m++)
                {
                    uint64_t missed = link[m] & ~rowA[m];
                    if (m == k)
                    {
                        missed &= ~(uint64_t(1) << (a & 63));
                    }
                    if (missed)
                    {
                        x = m * 64 + countr_zero(missed);
                    }
                }
                if (x < 0)
                {
                    return a;
                }
                const uint64_t *rowX = getRow(before, x);
                for (int m = k; m < words; m++)
                {
                    star_reached[m] &= rowX[m];
                }
            }
        }
        return -1;
    }

    // a vertex the link folds onto, with star_steps the order in which its other vertices are added to that vertex's
    // neighbours, or -1 if none was found
    int getContraction(int u, int v, int start, int64_t size)
    {
        const uint64_t *link = getCandidates(1);
        star_steps.clear();
        auto getDegree = [&](int w)
        {
            const uint64_t *rowW = getRow(before, w);
            int64_t degree = 0;
            for (int k = start; k < words; k++)
            {
                degree += popcount(rowW[k] & link[k]);
            }
            return degree;
        };
        int anchor = -1;
        int64_t most = -1;
        // at h2 few stars come here, and most graphs have none
        if (star_apex.empty())
        {
            star_apex.assign(n, -1);
        }
        int &apexU = star_apex[getName(u)], &apexV = star_apex[getName(v)];
        for (int hint : {apexU, apexV})
        {
            if constexpr (Rows)
            {
                hint = hint < 0 ? -1 : places[hint];
            }
            if (hint >= 0 && ((link[hint >> 6] >> (hint & 63)) & 1) && getDegree(hint) == size - 1)
            {
                apexU = apexV = getName(hint);
                return hint;
            }
        }
        int apex = getApex(start);
        if (apex >= 0)
        {
            apexU = apexV = getName(apex);
            return apex;
        }
        for (int k = start; k < words; k++)
        {
            for (uint64_t bits = link[k]; bits; bits &= bits - 1)
            {
                int w = k * 64 + countr_zero(bits);
                int64_t degree = getDegree(w);
                if (degree > most)
                {
                    most = degree;
                    anchor = w;
                }
            }
        }
        const uint64_t *rowA = getRow(before, anchor);
        for (int k = start; k < words; k++)
        {
            star_reached[k] = rowA[k] & link[k];
        }
        star_reached[anchor >> 6] |= uint64_t(1) << (anchor & 63);
        int last = anchor;
        int64_t left = size - 1 - most;
        for (int pass = 0; pass < STAR_PASSES; pass++)
        {
            bool progress = false;
            for (int k = start; k < words; k++)
            {
                for (uint64_t bits = link[k] & ~star_reached[k]; bits; bits &= bits - 1)
                {
                    int w = k * 64 + countr_zero(bits);
                    int s = getDominating(w, start, anchor, last);
                    if (s >= 0)
                    {
                        last = s;
                        star_steps.emplace_back(w, s);
                        star_reached[k] |= uint64_t(1) << (w & 63);
                        progress = true;
                        left--;
                    }
                }
            }
            if (left == 0)
            {
                return anchor;
            }
            if (!progress)
            {
                return -1;
            }
        }
        return -1;
    }

    // a reached neighbour of w joined to all its other reached neighbours: the anchor, the last one that dominated,
    // or one of the first few in order; -1 if none of them is
    int getDominating(int w, int start, int anchor, int last) const
    {
        const uint64_t *rowW = getRow(before, w);
        auto dominates = [&](int s)
        {
            if (!getBit(before, w, s))
            {
                return false;
            }
            const uint64_t *rowS = getRow(before, s);
            for (int k = start; k < words; k++)
            {
                uint64_t rest = rowW[k] & star_reached[k] & ~rowS[k];
                if (k == (s >> 6))
                {
                    rest &= ~(uint64_t(1) << (s & 63));
                }
                if (rest)
                {
                    return false;
                }
            }
            return true;
        };
        if (dominates(anchor))
        {
            return anchor;
        }
        if (last != anchor && dominates(last))
        {
            return last;
        }
        int tried = 0;
        for (int k = start; k < words; k++)
        {
            for (uint64_t bits = rowW[k] & star_reached[k]; bits; bits &= bits - 1)
            {
                int s = k * 64 + countr_zero(bits);
                if (tried++ == STAR_TRIES)
                {
                    return -1;
                }
                if (s != anchor && s != last && dominates(s))
                {
                    return s;
                }
            }
        }
        return -1;
    }

    // the sets of the new simplices uv + tau, in the order the link grows back from the anchor a: R[uv + tau] =
    // R[ua + tau] + R[va + tau] for tau without a inside its neighbours, and empty with a; then for a vertex w added
    // with dominating s, R[uvw + tau] = R[uws + tau] + R[vws + tau] + R[uvs + tau] without s, and empty with s
    void writeStar(int u, int v, int anchor)
    {
        const uint64_t *link = getCandidates(1);
        star_written.clear();
        fill(star_reached.begin(), star_reached.end(), 0);
        const uint64_t *rowA = getRow(before, anchor);
        for (int k = 0; k < words; k++)
        {
            star_reached[k] = rowA[k] & link[k];
        }
        star_simplex.clear();
        spread(u, v, anchor, -1);
        star_reached[anchor >> 6] |= uint64_t(1) << (anchor & 63);
        for (auto [w, s] : star_steps)
        {
            // the ones that R[uvs + tau] alone or with the others gives
            size_t count = star_written.size();
            for (size_t i = 0; i < count; i++)
            {
                star_simplex = star_written[i];
                auto at = find(star_simplex.begin(), star_simplex.end(), s);
                if (at == star_simplex.end())
                {
                    continue;
                }
                star_simplex.erase(at);
                if (!all_of(star_simplex.begin(), star_simplex.end(), [&](int z)
                            {
                                return getBit(before, w, z);
                            }))
                {
                    continue;
                }
                star_set.clear();
                addSet(u, v, s, -1);
                addSet(u, s, w, -1);
                addSet(v, s, w, -1);
                write(u, v, w);
            }
            // then those where R[uvs + tau] is empty
            star_simplex.clear();
            spread(u, v, s, w);
            star_reached[w >> 6] |= uint64_t(1) << (w & 63);
        }
    }

    // star_set += R[a, b, c (if any), star_simplex]; whether that set is not empty
    bool addSet(int a, int b, int c, int d)
    {
        star_vertices.assign({a, b});
        for (int z : {c, d})
        {
            if (z >= 0)
            {
                star_vertices.push_back(z);
            }
        }
        star_vertices.insert(star_vertices.end(), star_simplex.begin(), star_simplex.end());
        int dim = static_cast<int>(star_vertices.size()) - 1;
        if (dim > getTop())
        {
            return false;
        }
        int64_t index = getIndex(star_vertices);
        if (!reduced[dim].contains(index))
        {
            return false;
        }
        RankSets::toggle(star_set, reduced[dim].at(index), buffer);
        return true;
    }

    // vertices are places, and become names
    int64_t getIndex(vector<int> &vertices) const
    {
        if constexpr (Rows)
        {
            for (int &a : vertices)
            {
                a = names[a];
            }
        }
        sort(vertices.begin(), vertices.end());
        int64_t index = 0;
        for (size_t i = 0; i < vertices.size(); i++)
        {
            index += table.getCoefficient(vertices[i], static_cast<int>(i) + 1);
        }
        return index;
    }

    // gives uv, w (if any) and star_simplex the set star_set, unless it is empty
    void write(int u, int v, int w)
    {
        if (star_set.empty())
        {
            return;
        }
        star_vertices.assign({u, v});
        star_vertices.insert(star_vertices.end(), star_simplex.begin(), star_simplex.end());
        if (w >= 0)
        {
            star_vertices.push_back(w);
        }
        // only a later step of the dismantling reads them
        if (!star_steps.empty())
        {
            star_written.emplace_back(star_vertices.begin() + 2, star_vertices.end());
        }
        int dim = static_cast<int>(star_vertices.size()) - 1;
        int64_t index = getIndex(star_vertices);
        assert(!reduced[dim].contains(index));
        reduced[dim].assign(index, star_set);
        installed++;
        for (int64_t y : star_set)
        {
            inverse[dim].add(y, index, reduced[dim]);
        }
        if (dim == getTop())
        {
            listed.emplace(index, 1);
            project(index, 1);
        }
        else
        {
            projectLower(dim, index, 1);
        }
    }

    // every tau in the reached part of the link with R[u, s, w, tau] or R[v, s, w, tau] not empty (w = -1 for none): all
    // edges of such a simplex are alive, so tau is grown over the live rows; tau = star_simplex so far
    void spread(int u, int v, int s, int w)
    {
        // uws, vws: the new simplex uvw itself, with the empty tau
        if (w >= 0)
        {
            star_set.clear();
            if (!reduced[2].contains(getTriangle(u, v, s)))
            {
                addSet(u, s, w, -1);
                addSet(v, s, w, -1);
                write(u, v, w);
            }
        }
        int dim = w >= 0 ? 3 : 2;
        if (dim > getTop())
        {
            return;
        }
        uint64_t *row = star_rows.data();
        bool sideU = (getAlive(u, s >> 6) >> (s & 63)) & 1;
        bool sideV = (getAlive(v, s >> 6) >> (s & 63)) & 1;
        if (!sideU && !sideV)
        {
            return;
        }
        for (int k = 0; k < words; k++)
        {
            uint64_t ends = (sideU ? getAlive(u, k) : 0) | (sideV ? getAlive(v, k) : 0);
            row[k] = star_reached[k] & ends & getAlive(s, k) & (w >= 0 ? getAlive(w, k) : ~uint64_t(0));
        }
        row[s >> 6] &= ~(uint64_t(1) << (s & 63));
        grow(u, v, s, w, dim, 0);
    }

    // dim is the dimension of the simplices uvw + tau with one more vertex in tau; an edge of a live simplex is in the
    // graph, so what grows over live rows is a simplex of the link
    void grow(int u, int v, int s, int w, int dim, int level)
    {
        const uint64_t *row = star_rows.data() + static_cast<size_t>(level) * words;
        for (int k = 0; k < words; k++)
        {
            for (uint64_t bits = row[k]; bits; bits &= bits - 1)
            {
                int z = k * 64 + countr_zero(bits);
                star_simplex.push_back(z);
                star_set.clear();
                // with a set on uvs + tau it was written before
                if (w < 0 || !holds(u, v, s))
                {
                    addSet(u, s, w, -1);
                    addSet(v, s, w, -1);
                    write(u, v, w);
                }
                if (dim < getTop())
                {
                    uint64_t *next = star_rows.data() + static_cast<size_t>(level + 1) * words;
                    for (int m = 0; m < words; m++)
                    {
                        next[m] = m < k ? 0 : row[m] & getAlive(z, m);
                    }
                    next[k] &= z % 64 == 63 ? 0 : ~uint64_t(0) << (z % 64 + 1);
                    grow(u, v, s, w, dim + 1, level + 1);
                }
                star_simplex.pop_back();
            }
        }
    }

    // whether the new simplex uvs + star_simplex has a set
    bool holds(int u, int v, int s)
    {
        star_vertices.assign({u, v, s});
        star_vertices.insert(star_vertices.end(), star_simplex.begin(), star_simplex.end());
        int dim = static_cast<int>(star_vertices.size()) - 1;
        return reduced[dim].contains(getIndex(star_vertices));
    }

    int64_t getTriangle(int a, int b, int c)
    {
        star_vertices.assign({a, b, c});
        return getIndex(star_vertices);
    }

#if defined(HOMOLOGY_SHADOW_SKIP)
    // the checked build reads the star after all: the sets of the facets of every new simplex must cancel (M10, M16)
    void checkStar(int u, int v)
    {
        star_simplex.clear();
        checks_left = 20000;
        checkFrom(u, v, getCandidates(1));
        checkState(u, v);
    }

    // every set is in the lists of its keys and, below the top, counted on each of its edges; small states only
    void checkState(int u, int v)
    {
        size_t held = 0;
        for (int d = 1; d <= getTop(); d++)
        {
            held += reduced[d].size();
        }
        if (held > 400)
        {
            return;
        }
        vector<uint64_t> below(lower.size(), 0), above(projected.size(), 0), alone(sides.size(), 0);
        vector<uint64_t> below_of(lower_of.size(), 0), above_of(projected_of.size(), 0), alone_of(sides_of.size(), 0);
        for (int d = 1; d <= getTop(); d++)
        {
            vector<int64_t> indexes, holders;
            reduced[d].forEachKey([&](int64_t index)
                                  {
                                      indexes.push_back(index);
                                  });
            for (int64_t index : indexes)
            {
                for (int64_t y : reduced[d].at(index))
                {
                    if (!inverse[d].contains(y))
                    {
                        throw logic_error("a key has no list of its simplices");
                    }
                    inverse[d].collect(y, holders, reduced[d]);
                    if (count(holders.begin(), holders.end(), index) != 1)
                    {
                        throw logic_error("a simplex is not once in the list of its key");
                    }
                }
                vector<int> vertices = table.decode(index, d);
                for (size_t a = 0; a < vertices.size(); a++)
                {
                    for (size_t b = a + 1; b < vertices.size(); b++)
                    {
                        int x = vertices[a], z = vertices[b];
                        if (!isThere(x, z, u, v))
                        {
                            throw logic_error("a set on a simplex that is not there");
                        }
                        mark(d == getTop() ? above : (d == 1 ? alone : below),
                             d == getTop() ? above_of : (d == 1 ? alone_of : below_of), x, z, true);
                    }
                }
            }
        }
        // a top simplex may be listed late, when its set is not empty after its own cofacets
        if (below != lower || above != projected || alone != sides || below_of != lower_of || above_of != projected_of ||
            alone_of != sides_of)
        {
            throw logic_error("the live edges are not those of the sets");
        }
    }

    // whether the vertices x and z are joined by the edge uv of the star, given by places, or by one before it
    bool isThere(int x, int z, int u, int v) const
    {
        if constexpr (Rows)
        {
            int64_t rank = getRank(x, z);
            return rank >= 0 && rank <= getRank(names[u], names[v]);
        }
        return getBit(before, x, z) || (min(x, z) == min(u, v) && max(x, z) == max(u, v));
    }

    // a complete graph of 68 points would take minutes: the first simplices of a star only
    int64_t checks_left = 0;

    void checkFrom(int u, int v, const uint64_t *row)
    {
        vector<uint64_t> next(words);
        for (int k = 0; k < words; k++)
        {
            for (uint64_t bits = row[k]; bits; bits &= bits - 1)
            {
                if (checks_left-- <= 0)
                {
                    return;
                }
                int z = k * 64 + countr_zero(bits);
                star_simplex.push_back(z);
                int dim = static_cast<int>(star_simplex.size()) + 1;
                vector<int> all = {u, v};
                all.insert(all.end(), star_simplex.begin(), star_simplex.end());
                vector<int64_t> sum;
                for (size_t p = 0; p < all.size(); p++)
                {
                    vector<int> facet = all;
                    facet.erase(facet.begin() + static_cast<ptrdiff_t>(p));
                    int64_t index = getIndex(facet);
                    if (reduced[dim - 1].contains(index))
                    {
                        RankSets::toggle(sum, reduced[dim - 1].at(index), buffer);
                    }
                }
                if (!sum.empty())
                {
                    throw logic_error("a star written down has a boundary with a set");
                }
                if (dim <= getTop())
                {
                    for (int m = 0; m < words; m++)
                    {
                        next[m] = m > k ? 0 : row[m] & getRow(before, z)[m];
                    }
                    next[k] &= (uint64_t(1) << (z & 63)) - 1;
                    vector<uint64_t> copy = next;
                    checkFrom(u, v, copy.data());
                }
                star_simplex.pop_back();
            }
        }
    }
#endif

    // the same counts as project, for a simplex of dimension 2 to top - 1 that gains or loses its set
    void projectLower(int d, int64_t index, int change)
    {
        if (d == 1 && getTop() > 1)
        {
            Edge edge = Edge::fromIndex(index, 0.0);
            mark(sides, sides_of, edge.u, edge.v, change > 0);
        }
        else if (d >= 2 && d < getTop())
        {
            projectEdges(index, d, change, lower, lower_of, lower_count);
        }
    }

    // the children of the simplex s at depth d < top, in ascending order of their new vertex; at depth top - 1, the
    // top simplices certified to change nothing are masked, a word at a time, after the first child
    template <class D>
    void walk(D d, vector<Interval> &intervals)
    {
        const uint64_t *common = getCandidates(d);
        int limit = limits[d];
        // a first child is never masked, so one child alone needs no mask
        const bool masks = d == getTop() - 1 && hasTwo(common, limit);
        bool started = false;
        if (masks)
        {
            fill(witnessed.begin(), witnessed.begin() + limit, 0);
            fill(obstructed.begin(), obstructed.begin() + limit, 0);
            alive_stale = true;
        }
        for (int k = 0; k < limit; k++)
        {
            uint64_t bits = common[k];
            while (bits)
            {
                uint64_t identities = masks && started && (bits & witnessed[k]) ? getIdentities(k, bits) : 0;
#if defined(HOMOLOGY_SHADOW_SKIP)
                bool expected = (identities >> countr_zero(bits)) & 1;
                masked += expected;
#else
                uint64_t ordinary = bits & ~identities;
                uint64_t skipped = identities & (ordinary ? (ordinary & (~ordinary + 1)) - 1 : ~uint64_t(0));
                masked += popcount(skipped);
                bits &= ~skipped;
                if (!bits)
                {
                    break;
                }
#endif
                int z = k * 64 + countr_zero(bits);
                bits &= bits - 1;
                chain[d + 1] = z;
                listed_last = false;
                bool identity = addSimplex(getNext(d), intervals);
#if defined(HOMOLOGY_SHADOW_SKIP)
                if (expected && !identity)
                {
                    throw logic_error("a masked simplex changed the reduction");
                }
                // a masked simplex is no witness in the fast build
                if (masks && !expected)
#else
                (void)identity;
                if (masks)
#endif
                {
                    started = true;
                    const uint64_t *rowZ = getRow(before, z);
                    for (int m = bits ? k : k + 1; m < limit; m++)
                    {
                        witnessed[m] |= rowZ[m];
                        obstructed[m] |= listed_last ? rowZ[m] : 0;
                    }
                }
            }
        }
        if (fresh[d])
        {
            store(d);
        }
    }

    static bool hasTwo(const uint64_t *row, int limit)
    {
        uint64_t seen_one = 0;
        for (int k = 0; k < limit; k++)
        {
            if ((row[k] & (row[k] - 1)) || (row[k] && seen_one))
            {
                return true;
            }
            seen_one |= row[k];
        }
        return false;
    }

    // the vertices a of s = chain[0 .. size - 1] for which every edge of s - a is projected: all of them, or those that
    // are an end of every edge of s that is not (math.md M52); their number, with their places in ends
    int findEnds(int size, Levels<int> &ends) const
    {
        int first = -1, second = -1;
        bool all = true;
        for (int b = 0; b < size && (all || first >= 0 || second >= 0); b++)
        {
            for (int c = b + 1; c < size; c++)
            {
                if (getBit(projected, chain[b], chain[c]))
                {
                    continue;
                }
                if (all)
                {
                    all = false;
                    first = b;
                    second = c;
                    continue;
                }
                first = first == b || first == c ? first : -1;
                second = second == b || second == c ? second : -1;
            }
        }
        int count = 0;
        for (int a = 0; a < size; a++)
        {
            if (all || a == first || a == second)
            {
                ends[count++] = a;
            }
        }
        return count;
    }

    // idea from: Bauer, Ripser (2021), apparent pairs, here found a word at a time
    // the children z in the word k of s = chain[0 .. top - 1] for which s + z changes nothing
    // (math.md M22 to M24): an earlier child y with yz before x makes it a birth with a child of its own; it is
    // killed at once, and no other set changes, if no other facet of any of its children is live: a facet s + y' only
    // for a listed y' (obstructed), and one without a vertex a of s only if all its edges are projected, those of s - a
    // and those from z to it; or, whatever was listed, if every facet of s + z itself holds an edge that is not
    // only the run of identities that the unvisited children (bits) begin with is asked for, and is always right
    uint64_t getIdentities(int k, uint64_t bits)
    {
        uint64_t met = bits & witnessed[k];
        // the edge uv and the edge from z to the last vertex of s, disjoint
        uint64_t sure = getTop() >= 3 && !getBit(projected, chain[0], chain[1])
                            ? met & ~getRow(projected, chain[getTop() - 1])[k]
                            : 0;
        // whether the run of certified children stops at one that the next test could still certify
        uint64_t asked = met & ~obstructed[k];
        auto goesOn = [&](uint64_t certified)
        {
            uint64_t open = bits & ~certified;
            return (open & -open & asked) != 0;
        };
        if (!goesOn(sure))
        {
            return sure;
        }
        // joined in the projection to all of s, or to all but one: a child with two such edges missing is in no live
        // facet of this kind, whichever of them are
        uint64_t joined = ~uint64_t(0), missed = 0;
        for (int b = 0; b < getTop(); b++)
        {
            uint64_t row = getRow(projected, chain[b])[k];
            missed = (missed & row) | (joined & ~row);
            joined &= row;
        }
        sure |= asked & ~(joined | missed);
        if (!goesOn(sure))
        {
            return sure;
        }
        if (alive_stale)
        {
            alive_count = findEnds(getTop(), alive_facets);
            alive_stale = false;
        }
        if (alive_count == getTop())
        {
            return sure;
        }
        uint64_t refused = 0;
        for (int i = 0; i < alive_count; i++)
        {
            joined = ~uint64_t(0);
            for (int b = 0; b < getTop(); b++)
            {
                joined &= b == alive_facets[i] ? ~uint64_t(0) : getRow(projected, chain[b])[k];
            }
            refused |= joined;
        }
        return sure | (asked & ~refused);
    }

    // the reduction step for the simplex chain[0 .. e], then its children: the walk below the top, active
    // enumeration at it; whether it changed nothing (born in the top dimension and killed at once, nothing stored)
    template <class D>
    bool addSimplex(D e, vector<Interval> &intervals)
    {
        KeySets &sets = reduced[e - 1];
        // most simplices touch no set and are gone at once, so their index is found only when something needs it
        int64_t index = -1;
        int parent = -1;
        bool others = false;
        if (sets.size() > 0 && mayTouch(e, e == 2 ? sides : lower))
        {
            index = getIndices(e);
            parent = static_cast<int>(find(sorted.begin(), sorted.begin() + e + 1, getName(chain[e])) - sorted.begin());
            assert(facets[parent] == indices[e - 1]);
            for (int p = 0; p <= e && !others; p++)
            {
                others = p != parent && sets.contains(facets[p]);
            }
        }
        if (fresh[e - 1])
        {
            fresh[e - 1] = false;
            if (!others)
            {
                // the first child kills the new class at its own value, so nothing is stored; a death has no
                // children
                return false;
            }
            // with other live facets too, as the new key is the pivot of {key} + S: R = S at once
            bar.clear();
            for (int p = 0; p <= e; p++)
            {
                if (p != parent && sets.contains(facets[p]))
                {
                    RankSets::toggle(bar, sets.at(facets[p]), buffer);
                }
            }
            if (!bar.empty())
            {
                sets.assign(indices[e - 1], bar);
                projectLower(e - 1, indices[e - 1], 1);
                for (int64_t y : bar)
                {
                    inverse[e - 1].add(y, indices[e - 1], sets);
                }
            }
            return false;
        }
        if (others || sets.contains(indices[e - 1]))
        {
            if (index < 0)
            {
                index = getIndices(e);
            }
            bar.clear();
            for (int p = 0; p <= e; p++)
            {
                if (sets.contains(facets[p]))
                {
                    RankSets::toggle(bar, sets.at(facets[p]), buffer);
                }
            }
            if (!bar.empty())
            {
                resolve(e - 1, index, intervals);
                return false;
            }
        }
        // born: its children, which hold candidates below its newest vertex joined to it
        keys[e] = next_key++;
        // a top simplex that dies at once is never looked up
        indices[e] = index < 0 && e < getTop() ? getIndices(e) : index;
        fresh[e] = true;
        int z = chain[e];
        const uint64_t *from = getCandidates(e - 1);
        const uint64_t *rowZ = getRow(before, z);
        uint64_t *into = getCandidates(e);
        int limit = (z >> 6) + 1;
        for (int k = 0; k < limit; k++)
        {
            into[k] = from[k] & rowZ[k];
        }
        into[limit - 1] &= (uint64_t(1) << (z & 63)) - 1;
        limits[e] = limit;
        return descend(e, intervals);
    }

    // the facets without a vertex a of s = chain[0 .. e - 1] can hold a set only if all their edges are in the plane
    // of the sets' edges; whether some can (math.md M52, M54)
    template <class D>
    bool mayTouch(D e, const vector<uint64_t> &plane) const
    {
        const uint64_t *row = getRow(plane, chain[e]);
        int missing = -1;
        for (int b = 0; b < e; b++)
        {
            if (!((row[chain[b] >> 6] >> (chain[b] & 63)) & 1))
            {
                if (missing >= 0)
                {
                    return false;
                }
                missing = b;
            }
        }
        // the vertices of s on every edge of s that is not in the plane
        int first = missing, second = -1;
        bool all = missing < 0;
        for (int b = 0; b < e; b++)
        {
            for (int c = b + 1; c < e; c++)
            {
                if (getBit(plane, chain[b], chain[c]))
                {
                    continue;
                }
                if (all)
                {
                    all = false;
                    first = b;
                    second = c;
                    continue;
                }
                first = first == b || first == c ? first : -1;
                second = second == b || second == c ? second : -1;
                if (first < 0 && second < 0)
                {
                    return false;
                }
            }
        }
        return true;
    }

    // below the birth at depth d: the walk under the top, active enumeration at it
    template <class D>
    bool descend(D d, vector<Interval> &intervals)
    {
        if constexpr (Top == 0)
        {
            if (d < top)
            {
                walk(d, intervals);
                return false;
            }
            return enumerate(intervals);
        }
        else if constexpr (D::value < Top)
        {
            walk(d, intervals);
            return false;
        }
        else
        {
            return enumerate(intervals);
        }
    }

    // active enumeration for the top simplex x = chain[0 .. top], just born: step 1, its children with another
    // live facet; step 2, if x is still live, one more child kills it; the others are births above the top
    bool enumerate(vector<Interval> &intervals)
    {
        const int topDegree = getTop();
        const int above = topDegree + 1;
        const uint64_t *children = getCandidates(topDegree);
        int limit = limits[topDegree];
        KeySets &sets = reduced[topDegree];
        auto getSelf = [&]()
        {
            if (indices[topDegree] < 0)
            {
                indices[topDegree] = getIndices(topDegree);
            }
            return indices[topDegree];
        };
        for (int k = 0; k < limit; k++)
        {
            seen[k] = 0;
        }
        if (sets.size() > 0)
        {
            // a live top facet x - a + z holds every edge of x but those at a, and every edge from z to x but za
            suspect_count = findEnds(topDegree + 1, suspects);
            for (int k = 0; k < limit && suspect_count > 0; k++)
            {
                uint64_t most = 0;
                if (suspect_count > topDegree)
                {
                    uint64_t all = ~uint64_t(0);
                    for (int i = 0; i <= topDegree; i++)
                    {
                        uint64_t row = getRow(projected, chain[i])[k];
                        most = (most & row) | all;
                        all &= row;
                    }
                }
                else if (children[k])
                {
                    for (int a = 0; a < suspect_count; a++)
                    {
                        uint64_t all = children[k];
                        for (int i = 0; i <= topDegree; i++)
                        {
                            all &= i == suspects[a] ? ~uint64_t(0) : getRow(projected, chain[i])[k];
                        }
                        most |= all;
                    }
                }
                for (uint64_t bits = children[k] & most; bits; bits &= bits - 1)
                {
                    int z = k * 64 + countr_zero(bits);
                    chain[above] = z;
                    getIndices(getLast());
                    // each facet is looked up once, x itself last: most children have no other live facet
                    bool others = false;
                    int own = above;
                    bar.clear();
                    for (int p = 0; p <= above; p++)
                    {
                        if (sorted[p] == getName(z))
                        {
                            own = p;
                        }
                        else if (const vector<int64_t> *set = sets.find(facets[p]))
                        {
                            others = true;
                            RankSets::toggle(bar, *set, buffer);
                        }
                    }
                    if (!others)
                    {
                        continue;
                    }
                    seen[k] |= uint64_t(1) << (z & 63);
                    // a fresh x is not stored, so bar is S, and the first child installs R = S
                    if (const vector<int64_t> *set = fresh[topDegree] ? nullptr : sets.find(facets[own]))
                    {
                        RankSets::toggle(bar, *set, buffer);
                    }
                    if (fresh[topDegree])
                    {
                        fresh[topDegree] = false;
                        if (!bar.empty())
                        {
                            int64_t self = getSelf();
                            sets.assign(self, bar);
                            for (int64_t y : bar)
                            {
                                inverse[topDegree].add(y, self, sets);
                            }
                        }
                        continue;
                    }
                    if (!bar.empty())
                    {
                        resolve(topDegree, -1, intervals);
                    }
                }
            }
        }
        if (fresh[topDegree] || sets.contains(getSelf()))
        {
            for (int k = 0; k < limit; k++)
            {
                uint64_t left = children[k] & ~seen[k];
                if (!left)
                {
                    continue;
                }
                if (fresh[topDegree])
                {
                    // x is still the singleton {x}, so it simply dies at its own value
                    fresh[topDegree] = false;
                    return true;
                }
                chain[above] = k * 64 + countr_zero(left);
                bar = sets.at(getSelf());
                resolve(topDegree, getIndices(getLast()), intervals);
                break;
            }
        }
        if (fresh[topDegree])
        {
            getSelf();
            store(topDegree);
        }
        if (sets.contains(getSelf()))
        {
            listed.emplace(getSelf(), 1);
            listed_last = true;
            project(getSelf(), 1);
        }
        return false;
    }

    // the simplex of colex index death kills the youngest class of dimension d in bar; every set holding it absorbs
    // bar
    void resolve(int d, int64_t death, vector<Interval> &intervals)
    {
        KeySets &sets = reduced[d];
        InverseSets &holders = inverse[d];
        int64_t j = bar.back();
        holders.collect(j, touched, sets);
        for (int64_t z : touched)
        {
            vector<int64_t> &set = sets.at(z);
            RankSets::toggle(set, bar, buffer);
            for (int64_t y : bar)
            {
                if (y != j)
                {
                    if (binary_search(set.begin(), set.end(), y))
                    {
                        holders.add(y, z, sets);
                    }
                    else
                    {
                        holders.remove(y, sets);
                    }
                }
            }
            if (set.empty())
            {
                sets.erase(z);
                projectLower(d, z, -1);
                if (d == top && listed.contains(z))
                {
                    listed.erase(z);
                    project(z, -1);
                }
            }
        }
        holders.erase(j);
        double birth = getValue(j);
        if (birth != value)
        {
            intervals.emplace_back(d, birth, value, -1, -1, -1, death);
        }
    }

    // the edges of a listed top simplex, counted as it is listed and as its set empties
    void project(int64_t index, int change)
    {
        projectEdges(index, top, change, projected, projected_of, projected_count);
    }

    void projectEdges(int64_t index, int d, int change, vector<uint64_t> &plane, vector<uint64_t> &flags,
                      PivotMap<uint64_t> &counts)
    {
        vector<int> vertices = table.decode(index, d);
        for (size_t a = 0; a < vertices.size(); a++)
        {
            for (size_t b = a + 1; b < vertices.size(); b++)
            {
                int64_t edge = static_cast<int64_t>(vertices[a]) * n + vertices[b];
                uint64_t &count = *counts.emplace(edge, 0).first;
                count += change;
                if (count == 0)
                {
                    counts.erase(edge);
                    mark(plane, flags, vertices[a], vertices[b], false);
                }
                else if (count == 1 && change > 0)
                {
                    mark(plane, flags, vertices[a], vertices[b], true);
                }
            }
        }
    }
};

// idea from: Boissonnat and Pritam (2020), edge collapse of flag complexes, here certified by dismantled links
// in a forward sweep: an edge whose link among the edges before it is
// dismantled is withheld; each insertion, one at a time, is checked against the withheld edges whose link it may
// change, in H_j, the edges before them and the inserted ones after them: a link that gains a vertex dominated
// there, or an edge whose own link there is a cone, keeps its homotopy type, and one that does not is certified
// again from scratch, or its edge inserted at this length; the edges inserted, at the lengths that inserted them,
// give the same bars in every degree, as each withheld link stays contractible
class EdgeWithholding
{
public:
    explicit EdgeWithholding(int n)
    {
        this->n = n;
        words = (n + 63) / 64;
        all.assign(static_cast<size_t>(n) * words, 0);
        withheld.assign(static_cast<size_t>(n) * words, 0);
        fragile.assign(static_cast<size_t>(n) * words, 0);
        lists.resize(n);
        row_a.assign(words, 0);
        row_b.assign(words, 0);
        link.assign(words, 0);
        reached.assign(words, 0);
        common.assign(words, 0);
        part.assign(words, 0);
        rows.reserve(64);
        hints.assign(n, -1);
        stale.assign(n, 0);
    }

    // moves each candidate of h0 to the length that inserts it, or drops it, and returns the number dropped; a tree
    // edge is never withheld, and never changes a withheld link, as its ends have no common neighbour; a withheld
    // candidate keeps its length and has its index complemented until it comes back
    int64_t run(H0Result &h0)
    {
        vector<pair<double, int64_t>> &candidates = h0.candidates;
        edges = &candidates;
#if !defined(NDEBUG)
        original = candidates;
#endif
        size_t next = 0;
        int64_t count = 0;
        for (size_t c = 0; c < candidates.size(); c++)
        {
            auto [value, index] = candidates[c];
            int64_t rank = static_cast<int64_t>(c);
            // past the budget no edge is withheld any more, and one withheld is inserted as soon as its link needs
            // more than the local tests; inserting them all at once instead puts a block at one length, which slows
            // the passes (torus4 500: 1.05 s against 0.08 s); links that cost this much rarely stay withheld
            // (torus4 500 kept none of 123,243)
            stopped = stopped || work > WORK_PER_EDGE * static_cast<int64_t>(c + 1) + WORK_SLACK;
            // more edges come back than stay withheld: the input's ties or shape defeat it, and the edges that
            // came back, out of their order, cost the passes more than it saves (grid 6^4 to h3: 2.0 s against 3.2
            // s; R64 200, the T3 torus and the S3 sphere likewise), so the input's own order is put back
            if (c >= GIVE_UP_CHECK && (c & (c - 1)) == 0 && returned > count)
            {
                return giveUp(c);
            }
            // the scans of the cascade read held edges even past the budget, as on a complete graph at one length
            // past the cap, whose links all keep their apex: twice the budget, and it gives up
            if (work > 2 * (WORK_PER_EDGE * static_cast<int64_t>(c + 1) + WORK_SLACK))
            {
                return giveUp(c);
            }
            while (next < h0.merges.size() &&
                   pair(h0.merges[next].edge.value, h0.merges[next].edge.index) < pair(value, index))
            {
                setBit(all, h0.merges[next].edge.u, h0.merges[next].edge.v);
                next++;
            }
            Edge edge = Edge::fromIndex(index, value);
            // no edge after it has come yet, so its H_j is every edge before it; past the cap on withheld edges an
            // arrival is inserted, as past the budget (a complete graph of 8,192 vertices would hold 33 million)
            int apex = -1;
            bool certified = !stopped && count < MAX_HELD && isCertified(edge.u, edge.v, rank, apex);
            setBit(all, edge.u, edge.v);
            if (certified)
            {
                hold(edge.u, edge.v, rank, apex);
                lists[edge.u].emplace_back(static_cast<int>(rank), edge.v);
                lists[edge.v].emplace_back(static_cast<int>(rank), edge.u);
                candidates[c].second = ~index;
                count++;
                continue;
            }
            // with nothing withheld an insertion changes no link
            if (count > 0)
            {
                insert(edge.u, edge.v, rank, value, count);
            }
        }
        // the same at the end, on as many candidates as the first check; fewer cost little either way
        if (candidates.size() >= GIVE_UP_CHECK && returned > count)
        {
            return giveUp(candidates.size());
        }
        // nothing withheld and nothing moved: every candidate is where it was, already in order
        if (count == 0 && !changed)
        {
            return 0;
        }
        size_t kept = 0;
        for (size_t c = 0; c < candidates.size(); c++)
        {
            if (candidates[c].second >= 0)
            {
                candidates[kept++] = candidates[c];
            }
        }
        candidates.resize(kept);
        sort(candidates.begin(), candidates.end());
        changed = changed || count > 0;
        return count;
    }

    // puts every candidate back as it came, at its own length and place, and withholds nothing
    int64_t giveUp(size_t at)
    {
        vector<pair<double, int64_t>> &candidates = *edges;
        for (pair<double, int64_t> &edge : candidates)
        {
            edge.second = edge.second < 0 ? ~edge.second : edge.second;
        }
        for (auto [c, length] : moved)
        {
            candidates[c].first = length;
        }
        assert(candidates == original);
        changed = false;
        given_up = at;
        return 0;
    }

    // whether any edge was dropped or moved to a later length, so that the lengths are no longer the input's
    bool isChanged() const
    {
        return changed;
    }

    // the withheld edges inserted again later
    int64_t getReturned() const
    {
        return returned;
    }

    // the candidates given up at, or 0
    size_t getGivenUp() const
    {
        return given_up;
    }

private:
    class Held
    {
    public:
        int rank = -1;
        // a vertex of the link joined to all its other vertices, -1 when the link was only dismantled, or PENDING
        // when the edge failed and waits in the cascade, still out of every H_j of rank j below its own
        int apex = -1;
    };
    static constexpr int PENDING = -2;
    // a heuristic budget, sampled between arrivals: the rows read per edge, on average, before withholding
    // gives up: o3, R16 and the cubes read 15 to 48, torus4
    // 500, which keeps nothing withheld, about 280
    static constexpr int64_t WORK_PER_EDGE = 96;
    static constexpr int64_t WORK_SLACK = 1 << 18;
    // withheld edges at once: about 40 bytes each in the map and the two lists, so 128 MiB, and about twice that
    // while the map grows into a new table
    static constexpr int64_t MAX_HELD = (int64_t(128) << 20) / 40;
    // the first candidate count at which withheld and returned edges are compared, then every power of two: the
    // inputs it pays on hold back ten times more than come back at 4,096 (cube, o3, R16), the others hold back
    // fewer (the grid 3 against 516, R64 576 against 1,291) or fall behind by 32,768 (T3 4,600 against 24,171)
    static constexpr size_t GIVE_UP_CHECK = 4096;
    size_t given_up = 0;
    // the candidates that came back, with the lengths they had
    vector<pair<size_t, double>> moved;
#if !defined(NDEBUG)
    // the checked builds keep the input's candidates, which giving up must restore exactly
    vector<pair<double, int64_t>> original;
#endif
    vector<pair<double, int64_t>> *edges = nullptr;
    bool changed = false;
    int64_t returned = 0;
    int64_t work = 0;
    bool stopped = false;
    int64_t fragile_count = 0;

    // a dismantled link is tried with the vertex of most neighbours in it as the anchor, then the last vertex that
    // dominated, then the first few reached neighbours, over a few passes, as the star tests do
    static constexpr int TRIES = 2;
    static constexpr int PASSES = 8;
    int n;
    int words;
    // every edge come so far, the withheld ones, and the withheld ones whose link has no apex
    vector<uint64_t> all, withheld, fragile;
    // the withheld edges at each vertex, (rank, other end), in the order they came, so by rank; an entry stays when
    // its edge is inserted, and the withheld plane tells
    vector<vector<pair<int, int>>> lists;
    PivotMap<Held> held_edges;
    vector<uint64_t> row_a, row_b, link, reached, common, part, filtered;
    vector<int> members;
    // the apex of the last link certified at each vertex, tried first on its next edge
    vector<int> hints;
    // the entries of inserted edges in each list
    vector<int64_t> stale;
    vector<const uint64_t *> rows;
    vector<array<int64_t, 3>> cascade;

    static int64_t getKey(int a, int b)
    {
        return Edge::getKey(min(a, b), max(a, b));
    }

    void setBit(vector<uint64_t> &bits, int a, int b)
    {
        bits[static_cast<size_t>(a) * words + (b >> 6)] |= uint64_t(1) << (b & 63);
        bits[static_cast<size_t>(b) * words + (a >> 6)] |= uint64_t(1) << (a & 63);
    }

    void clearBit(vector<uint64_t> &bits, int a, int b)
    {
        bits[static_cast<size_t>(a) * words + (b >> 6)] &= ~(uint64_t(1) << (b & 63));
        bits[static_cast<size_t>(b) * words + (a >> 6)] &= ~(uint64_t(1) << (a & 63));
    }

    bool getBit(const vector<uint64_t> &bits, int a, int b) const
    {
        return (bits[static_cast<size_t>(a) * words + (b >> 6)] >> (b & 63)) & 1;
    }

    const uint64_t *getRow(const vector<uint64_t> &bits, int a) const
    {
        return bits.data() + static_cast<size_t>(a) * words;
    }

    // an arrival, never held before, so its fragile bit is clear; one probe sequence stores rank and apex
    void hold(int a, int b, int64_t rank, int apex)
    {
        setBit(withheld, a, b);
        Held *held = held_edges.emplace(getKey(a, b), Held()).first;
        held->rank = static_cast<int>(rank);
        held->apex = apex;
        assert(!getBit(fragile, a, b));
        if (apex == -1)
        {
            setBit(fragile, a, b);
            fragile_count++;
        }
    }

    void setApex(int a, int b, int apex)
    {
        const_cast<Held *>(held_edges.find(getKey(a, b)))->apex = apex;
        bool was = getBit(fragile, a, b);
        if (apex == -1)
        {
            setBit(fragile, a, b);
        }
        else
        {
            clearBit(fragile, a, b);
        }
        fragile_count += static_cast<int64_t>(getBit(fragile, a, b)) - was;
    }

    // whether the edge pq is in H_j: come, and inserted or withheld before rank j
    bool isEarlier(int p, int q, int64_t j) const
    {
        if (!getBit(all, p, q))
        {
            return false;
        }
        return !getBit(withheld, p, q) || held_edges.find(getKey(p, q))->rank < j;
    }

    // the row of x in H_j: its row of every edge come, unless a withheld edge after rank j is there to take out; then
    // a copy in the buffer, of n/64 words, from the shorter side of x's list: every edge come without the withheld
    // ones after j, or the inserted edges with the withheld ones before j
    const uint64_t *getEarlierRow(int x, int64_t j, uint64_t *buffer)
    {
        const vector<pair<int, int>> &list = lists[x];
        const uint64_t *row = getRow(all, x);
        if (list.empty() || list.back().first <= j)
        {
            return row;
        }
        const uint64_t *held = getRow(withheld, x);
        auto split = upper_bound(list.begin(), list.end(), pair(static_cast<int>(j), numeric_limits<int>::max()));
        bool after = list.end() - split <= split - list.begin();
        work += 1 + min(list.end() - split, split - list.begin()) / 16;
        for (int w = 0; w < words; w++)
        {
            buffer[w] = after ? row[w] : row[w] & ~held[w];
        }
        for (auto entry = after ? split : list.begin(); entry != (after ? list.end() : split); entry++)
        {
            int y = entry->second;
            uint64_t bit = uint64_t(1) << (y & 63);
            if (held[y >> 6] & bit)
            {
                buffer[y >> 6] = after ? buffer[y >> 6] & ~bit : buffer[y >> 6] | bit;
            }
        }
        return buffer;
    }

    // drops the entries of inserted edges from a list once they are half of it
    void release(int x)
    {
        if (++stale[x] * 2 > static_cast<int64_t>(lists[x].size()))
        {
            const uint64_t *held = getRow(withheld, x);
            erase_if(lists[x], [&](const pair<int, int> &entry)
                     {
                         return !((held[entry.second >> 6] >> (entry.second & 63)) & 1);
                     });
            stale[x] = 0;
        }
    }

    // the insertions, one at a time: each withheld edge whose link the insertion may change is checked against that
    // one change, so its link before it is certified; an edge that fails waits in the cascade, out of every H_j
    // below its rank, until its own turn (each check sees the H_j of its moment)
    void insert(int u, int v, int64_t rank, double value, int64_t &count)
    {
        cascade.push_back({u, v, rank});
        while (!cascade.empty())
        {
            auto [first, second, k] = cascade.back();
            cascade.pop_back();
            int x = static_cast<int>(first);
            int y = static_cast<int>(second);
            if (getBit(withheld, x, y))
            {
                clearBit(withheld, x, y);
                held_edges.erase(getKey(x, y));
                release(x);
                release(y);
            }
            // a withheld edge pb at an end p of the inserted edge pq gains q in its link if bq is in H_j; a cone
            // stays one if q is joined to its apex
            for (auto [p, q] : {pair(x, y), pair(y, x)})
            {
                const uint64_t *rowP = getRow(withheld, p);
                const uint64_t *rowQ = getRow(all, q);
                for (int w = 0; w < words; w++)
                {
                    for (uint64_t ends = rowP[w] & rowQ[w]; ends; ends &= ends - 1)
                    {
                        int b = w * 64 + countr_zero(ends);
                        work++;
                        Held held = *held_edges.find(getKey(p, b));
                        if (held.rank >= k || held.apex == PENDING || !isEarlier(b, q, held.rank) ||
                            (held.apex >= 0 && isEarlier(held.apex, q, held.rank)))
                        {
                            continue;
                        }
                        if (!hasDominatedVertex(p, b, held.rank, q))
                        {
                            check(p, b, held.rank, value, count);
                        }
                        else if (held.apex >= 0)
                        {
                            setApex(p, b, -1);
                        }
                    }
                }
            }
            // a withheld edge ab off the inserted one gains xy as an edge of its link if x and y are both in it,
            // which leaves a cone a cone, so only the links with no apex are checked
            if (fragile_count == 0)
            {
                continue;
            }
            const uint64_t *rowX = getRow(all, x);
            const uint64_t *rowY = getRow(all, y);
            for (int w = 0; w < words; w++)
            {
                common[w] = rowX[w] & rowY[w];
            }
            for (int w = 0; w < words; w++)
            {
                for (uint64_t ends = common[w]; ends; ends &= ends - 1)
                {
                    int a = w * 64 + countr_zero(ends);
                    const uint64_t *rowA = getRow(fragile, a);
                    for (int q = a >> 6; q < words; q++)
                    {
                        uint64_t others = rowA[q] & common[q];
                        if (q == (a >> 6))
                        {
                            others &= ~((uint64_t(2) << (a & 63)) - 1);
                        }
                        for (; others; others &= others - 1)
                        {
                            int b = q * 64 + countr_zero(others);
                            work++;
                            int64_t j = held_edges.find(getKey(a, b))->rank;
                            if (j >= k || !isEarlier(a, x, j) || !isEarlier(a, y, j) || !isEarlier(b, x, j) ||
                                !isEarlier(b, y, j) || hasConeLink(a, b, j, x, y))
                            {
                                continue;
                            }
                            check(a, b, j, value, count);
                        }
                    }
                }
            }
        }
    }

    // the link of pb in H_j, with q just joined: q is dominated there if some s among q's neighbours in it is joined
    // to all the others, and then removing q is a strong collapse back to the certified link (Barmak and Minian)
    bool hasDominatedVertex(int p, int b, int64_t j, int q)
    {
        const uint64_t *rowP = getEarlierRow(p, j, row_a.data());
        const uint64_t *rowB = getEarlierRow(b, j, row_b.data());
        const uint64_t *rowQ = getEarlierRow(q, j, reached.data());
        for (int w = 0; w < words; w++)
        {
            part[w] = rowP[w] & rowB[w] & rowQ[w];
        }
        return isCone(j);
    }

    // the link of ab in H_j, with the edge xy just joined between two of its vertices: the link keeps its homotopy
    // type if the link of xy within it (their common neighbours there) is a cone (1.24, Lemma 1 one degree down)
    bool hasConeLink(int a, int b, int64_t j, int x, int y)
    {
        const uint64_t *rowA = getEarlierRow(a, j, row_a.data());
        const uint64_t *rowB = getEarlierRow(b, j, row_b.data());
        for (int w = 0; w < words; w++)
        {
            part[w] = rowA[w] & rowB[w];
        }
        const uint64_t *rowX = getEarlierRow(x, j, row_a.data());
        for (int w = 0; w < words; w++)
        {
            part[w] &= rowX[w];
        }
        const uint64_t *rowY = getEarlierRow(y, j, row_a.data());
        for (int w = 0; w < words; w++)
        {
            part[w] &= rowY[w];
        }
        return isCone(j);
    }

    // whether some vertex of the set in part is joined in H_j to all its others, trying the first few
    bool isCone(int64_t j)
    {
        work += TRIES + 4;
        int tried = 0;
        for (int w = 0; w < words; w++)
        {
            for (uint64_t bits = part[w]; bits && tried <= TRIES; bits &= bits - 1)
            {
                int s = w * 64 + countr_zero(bits);
                tried++;
                const uint64_t *rowS = getEarlierRow(s, j, row_b.data());
                bool joined = true;
                for (int q = 0; q < words && joined; q++)
                {
                    uint64_t rest = part[q] & ~rowS[q];
                    if (q == w)
                    {
                        rest &= ~(uint64_t(1) << (s & 63));
                    }
                    joined = !rest;
                }
                if (joined)
                {
                    return true;
                }
            }
        }
        return false;
    }

    // certifies the withheld edge ab of rank j from scratch, or marks it to be inserted at this length
    void check(int a, int b, int64_t j, double value, int64_t &count)
    {
        int apex = -1;
        if (!stopped && isCertified(a, b, j, apex))
        {
            setApex(a, b, apex);
            return;
        }
        const_cast<Held *>(held_edges.find(getKey(a, b)))->apex = PENDING;
        fragile_count -= getBit(fragile, a, b);
        clearBit(fragile, a, b);
        pair<double, int64_t> &edge = (*edges)[j];
        changed = changed || edge.first != value;
        moved.emplace_back(static_cast<size_t>(j), edge.first);
        edge = {value, ~edge.second};
        returned++;
        count--;
        cascade.push_back({a, b, j});
    }

    // whether the flag complex of the link of ab in H_j is dismantled, so contractible (Lemma 3);
    // apex receives a vertex of the link joined to all its others, if the anchor is one
    bool isCertified(int a, int b, int64_t j, int &apex)
    {
        const uint64_t *rowA = getEarlierRow(a, j, row_a.data());
        const uint64_t *rowB = getEarlierRow(b, j, row_b.data());
        int first = words;
        int last = 0;
        for (int k = 0; k < words; k++)
        {
            link[k] = rowA[k] & rowB[k];
            if (link[k])
            {
                first = min(first, k);
                last = k + 1;
            }
        }
        if (last == 0)
        {
            return false;
        }
        // the apex last certified at a or b, when it is in this link and joined to all of it
        for (int hint : {hints[a], hints[b]})
        {
            if (hint >= 0 && ((link[hint >> 6] >> (hint & 63)) & 1))
            {
                work++;
                const uint64_t *rowH = getEarlierRow(hint, j, filtered.data());
                bool joined = true;
                for (int k = first; k < last && joined; k++)
                {
                    uint64_t rest = link[k] & ~rowH[k];
                    if (k == (hint >> 6))
                    {
                        rest &= ~(uint64_t(1) << (hint & 63));
                    }
                    joined = !rest;
                }
                if (joined)
                {
                    apex = hint;
                    return true;
                }
            }
        }
        // each member's row in H_j, read in the link's words, only now that no hint was an apex; the copies,
        // if any, take n/64 words each; the members are listed as their rows are read, and a member is an apex if it
        // misses no other, mostly told at its first word, so degrees are counted only for a dismantling (
        // cube 1,000: the apex 13 members into 134)
        size_t size = 0;
        for (int k = first; k < last; k++)
        {
            size += popcount(link[k]);
        }
        work += static_cast<int64_t>(size);
        rows.resize(size);
        if (filtered.size() < size * words)
        {
            filtered.resize(size * words);
        }
        members.clear();
        int word = first;
        uint64_t bits = link[first];
        for (size_t m = 0; m < size; m++)
        {
            while (!bits)
            {
                bits = link[++word];
            }
            int x = word * 64 + countr_zero(bits);
            bits &= bits - 1;
            members.push_back(x);
            rows[m] = getEarlierRow(x, j, filtered.data() + m * words);
            bool joined = true;
            for (int k = first; k < last && joined; k++)
            {
                uint64_t rest = link[k] & ~rows[m][k];
                if (k == (x >> 6))
                {
                    rest &= ~(uint64_t(1) << (x & 63));
                }
                joined = !rest;
            }
            // an apex ends the search: the rest of the rows are read only for a dismantling
            if (joined)
            {
                apex = x;
                hints[a] = apex;
                hints[b] = apex;
                return true;
            }
        }
        // no apex: the anchor is the first member of most neighbours, as before
        int centre = 0;
        int most = -1;
        for (size_t m = 0; m < size; m++)
        {
            int degree = 0;
            for (int k = first; k < last; k++)
            {
                degree += popcount(rows[m][k] & link[k]);
            }
            if (degree > most)
            {
                most = degree;
                centre = static_cast<int>(m);
            }
        }
        return isDismantled(centre, first, last);
    }

    int getMember(int x) const
    {
        return static_cast<int>(lower_bound(members.begin(), members.end(), x) - members.begin());
    }

    bool isDismantled(int anchor, int first, int last)
    {
        for (int k = first; k < last; k++)
        {
            reached[k] = rows[anchor][k] & link[k];
        }
        int vertex = members[anchor];
        reached[vertex >> 6] |= uint64_t(1) << (vertex & 63);
        int recent = anchor;
        for (int pass = 0; pass < PASSES; pass++)
        {
            bool progress = false;
            bool left = false;
            // a pass tries up to TRIES + 2 rows for each vertex not yet reached
            work += static_cast<int64_t>(members.size());
            for (size_t m = 0; m < members.size(); m++)
            {
                int x = members[m];
                if ((reached[x >> 6] >> (x & 63)) & 1)
                {
                    continue;
                }
                if (isDominated(static_cast<int>(m), first, last, anchor, recent))
                {
                    reached[x >> 6] |= uint64_t(1) << (x & 63);
                    progress = true;
                }
                else
                {
                    left = true;
                }
            }
            // a vertex refused early in a pass may be reached later in it, so only an unreached vertex counts
            if (left)
            {
                left = false;
                for (int k = first; k < last && !left; k++)
                {
                    left = (link[k] & ~reached[k]) != 0;
                }
            }
            if (!left)
            {
                return true;
            }
            if (!progress)
            {
                return false;
            }
        }
        return false;
    }

    // whether some s joined to x among the vertices reached is joined to all of x's other reached neighbours; s is
    // the anchor, the last s that dominated, then the first few in order (members, by position)
    bool isDominated(int x, int first, int last, int anchor, int &recent) const
    {
        const uint64_t *rowX = rows[x];
        auto dominates = [&](int s)
        {
            int vertex = members[s];
            int k = vertex >> 6;
            if (!((rowX[k] >> (vertex & 63)) & 1) || !((reached[k] >> (vertex & 63)) & 1))
            {
                return false;
            }
            const uint64_t *rowS = rows[s];
            for (int q = first; q < last; q++)
            {
                uint64_t rest = rowX[q] & reached[q] & ~rowS[q];
                if (q == k)
                {
                    rest &= ~(uint64_t(1) << (vertex & 63));
                }
                if (rest)
                {
                    return false;
                }
            }
            return true;
        };
        if (dominates(anchor))
        {
            recent = anchor;
            return true;
        }
        if (recent != anchor && dominates(recent))
        {
            return true;
        }
        int tried = 0;
        for (int q = first; q < last && tried < TRIES; q++)
        {
            for (uint64_t candidates = rowX[q] & reached[q]; candidates && tried < TRIES; candidates &= candidates - 1)
            {
                int s = getMember(q * 64 + countr_zero(candidates));
                tried++;
                if (s != anchor && s != recent && dominates(s))
                {
                    recent = s;
                    return true;
                }
            }
        }
        return false;
    }
};

class Coboundary
{
    // the planes of the h2 and h3 passes: 128 MB covers about 19,000 vertices in h2
    static constexpr size_t ACTIVE_BITSET_BYTES = size_t(128) << 20;
    static constexpr size_t WIDE_EDGES = 16;
    // the most edges one slab of a streamed h1 pass holds, 16 bytes each, and the fewest a memory budget may
    // leave it: below that the passes over the pairs cost more than the memory they save
#if defined(HOMOLOGY_SLAB_EDGES)
    static constexpr size_t SLAB_EDGES = HOMOLOGY_SLAB_EDGES;
    static constexpr size_t MIN_SLAB_EDGES = HOMOLOGY_SLAB_EDGES;
    // the share of the certified prefix planned before the rest streams: the checked build plans half, so
    // every test also resumes past the prefix, which a correct certificate never needs
    static constexpr double PREFIX_FRACTION = 0.5;
    // the checked build tries a shorter prefix on every certified cloud, and on every other cloud from about n
    // edges, and a pair the candidates leave is searched among all the points up to a point read an edge
    static constexpr size_t TRIAL_EDGES = 0;
    static constexpr size_t TRIAL_DEGREE = 1;
    static constexpr size_t RESCUE_SHARE = 1;
#else
    static constexpr size_t SLAB_EDGES = size_t(1) << 24;
    static constexpr size_t MIN_SLAB_EDGES = size_t(1) << 16;
    static constexpr double PREFIX_FRACTION = 1.0;
    // below about a million edges the prefix streams in a fraction of a second, which a trial cannot repay
    static constexpr size_t TRIAL_EDGES = size_t(1) << 20;
    // with no certified end the first trial holds about 64 edges a point: the Stanford dragon (23,000 points)
    // has 1.5 million there, and its last class dies by the fourth step
    static constexpr size_t TRIAL_DEGREE = 64;
    // the points a search past the candidates may read in all, one for every 32 edges: the dragon's 73 pairs
    // without a witness among the candidates need at most 73 n, a thirtieth of its 5.7 million
    static constexpr size_t RESCUE_SHARE = 32;
#endif
    // the shares of the certified end tried before the planned prefix, each going on from the last: on cubes of
    // 64,000 to 256,000 points the last class dies at 0.53 to 0.61 of it, and a step costs one count
    static constexpr array<double, 6> TRIAL_FRACTIONS = {0.6, 0.65, 0.7, 0.75, 0.8, 0.9};
    // with no certified end, each trial a quarter longer than the last, for at most eight, while the edges up to
    // it are at most a quarter of all: a large hole keeps a class alive to the end, and the trial is then
    // overhead
    static constexpr double TRIAL_GROWTH = 1.25;
    static constexpr int TRIAL_STEPS = 8;
    static constexpr size_t TRIAL_SHARE = 4;
    // ranks are ints, so a stream takes fewer edges than this; a test build lowers it, so that small clouds reach it
#if defined(HOMOLOGY_STREAM_EDGES)
    static constexpr size_t STREAM_EDGES = HOMOLOGY_STREAM_EDGES;
#else
    static constexpr size_t STREAM_EDGES = numeric_limits<int>::max();
#endif
    // candidates the landmark radius tries before the pass over all pairs: the Stanford scans took 5 or 6; a test
    // build lowers it, so that the fallback runs
#if defined(HOMOLOGY_RADIUS_ROUNDS)
    static constexpr int RADIUS_ROUNDS = HOMOLOGY_RADIUS_ROUNDS;
#else
    static constexpr int RADIUS_ROUNDS = 64;
#endif
    // the sort's spare buffer and its counts, each freed before it grows, so never held twice
    static constexpr size_t SORT_SPARE_BYTES = Persistence::SORT_SPARE_EDGES * sizeof(pair<double, int64_t>) +
                                               (Persistence::SORT_SPARE_EDGES / 16 + 1) * sizeof(size_t);
    // a generous bound on the per-vertex arrays of the streamed pass: the h0 bars (48 bytes, doubled by growth),
    // union-find, the h1 pass's vertex lists and marks, the row buffers and the h0 flags
    static constexpr size_t VERTEX_BYTES = 256;
    using Entry = pair<double, int64_t>;
#if defined(HOMOLOGY_ALL_BANDS)
    // the tests ask every band
    static constexpr size_t MAX_PAUSE = 0;
#else
    static constexpr size_t MAX_PAUSE = 63;
#endif
    // the least dimension at which whole numbers are looked for
#if defined(HOMOLOGY_WHOLE_DIMENSION)
    static constexpr size_t WHOLE_DIMENSION = HOMOLOGY_WHOLE_DIMENSION;
#else
    static constexpr size_t WHOLE_DIMENSION = 16;
#endif
    // a band of whole numbers holds at most this part of a slab, since its edges may all have to be measured
    static constexpr size_t WHOLE_SHARE = 8;
    // the same for packed edges, whose sort makes up to one part per 8 edges
    static constexpr size_t PACKED_SPARE_BYTES = Persistence::SORT_SPARE_EDGES * sizeof(uint64_t) +
                                                 (Persistence::SORT_SPARE_EDGES / 8 + 1) * sizeof(size_t);
    using Heap = priority_queue<Entry, vector<Entry>, greater<Entry>>;
    // the most vertices whose edges are withheld: three planes of 8 MiB each
    static constexpr int WITHHOLD_VERTICES = 8192;

public:
    static vector<Interval> reduction(DistanceMatrix distanceMatrix, const Options &options,
                                      double &threshold, double &filtrationTime, vector<Cycle> *cycles = nullptr)
    {
        auto start = Clock::now();
        threshold = vietorisRips::getThreshold(distanceMatrix, options);
        auto histogram = Persistence::countEdges(distanceMatrix, threshold);
        if (canStream(distanceMatrix, options, cycles, histogram))
        {
            return streamActive(distanceMatrix, threshold, histogram, nullopt, nullopt,
                                numeric_limits<double>::infinity(), options, 0, start, filtrationTime, cycles,
                                [&]()
                                {
                                    distanceMatrix = DistanceMatrix(0);
                                });
        }
        auto h0 = Persistence::getH0(distanceMatrix, threshold, histogram);
        // withheld edges change lengths, which the dense source would read from the matrix
        bool withheld = withhold(distanceMatrix.size(), h0, options, !distanceMatrix.births.empty());
        bool rows = false;
        if (int pass = getActivePass(distanceMatrix.size(), options, cycles, h0, rows))
        {
            // the active passes read only the sorted edges, so the distances can go
            int n = distanceMatrix.size();
            distanceMatrix = DistanceMatrix(0);
            return runActive(pass, rows, n, std::move(h0), start, filtrationTime, cycles);
        }
        if (withheld || isSparse(distanceMatrix.size(), h0, options))
        {
            // the neighbour lists come from the edges alone
            int n = distanceMatrix.size();
            distanceMatrix = DistanceMatrix(0);
            SparseGraph source(n, h0);
            return reduce(source, std::move(h0), options, start, filtrationTime, cycles);
        }
        if (distanceMatrix.getFloats(0))
        {
            DenseRips<float> source(distanceMatrix, threshold);
            return reduce(source, std::move(h0), options, start, filtrationTime, cycles);
        }
        DenseRips<double> source(distanceMatrix, threshold);
        return reduce(source, std::move(h0), options, start, filtrationTime, cycles);
    }

    // a point cloud: the edges come from distances computed a row at a time, so no matrix is built unless
    // dense cohomology needs it; threshold receives the length the Betti numbers are counted at, the given one or
    // the enclosing radius, or a bound of the radius below it when the h1 pass certifies its end first
    static vector<Interval> reduction(const vector<Point> &points, const Options &options, double &threshold,
                                      double &filtrationTime, vector<Cycle> *cycles = nullptr)
    {
        auto start = Clock::now();
        if (auto intervals = streamWhole(points, options, threshold, filtrationTime, cycles, start))
        {
            return std::move(*intervals);
        }
        PointDistances distances(points);
        // with no threshold and no homology pass the reduction is dense, and computing every distance
        // once into the matrix beats the four passes over the points, unless h2 or h3 may end early
        bool dense = !options.threshold && getActiveDim(distances.size(), options, cycles, true) == 0;
        if (dense && !hasHigherEnd(distances, options, cycles))
        {
            return reduction(DistanceMatrix::fromRows(distances), options, threshold, filtrationTime, cycles);
        }
        // a memory budget trades time for memory, and its planner counts the input before the slabs
        if (!options.memory_budget)
        {
            distances.keepSquares();
        }
        optional<PointGrid> grid;
        double cutoff = numeric_limits<double>::infinity();
        auto stream = [&](optional<EdgeHistogram> histogram, optional<EdgeHistogram> prefix)
        {
            return streamActive(distances, threshold, std::move(histogram), std::move(prefix), std::move(grid),
                                cutoff, options, getPointBytes(points), start, filtrationTime, cycles, [&distances]()
                                {
                                    // read after the last slab only through the coordinates, if at all
                                    distances.dropSquares();
                                });
        };
        // the edges up to the certified end, from the grid; ranks are ints, so a prefix of 2^31 edges or more is
        // left to the passes below, as canStream leaves such a stream
        auto countPrefix = [&]() -> optional<EdgeHistogram>
        {
            EdgeHistogram prefix = Persistence::countEdges(distances, *grid, cutoff * PREFIX_FRACTION);
            size_t limit = STREAM_EDGES;
            // the tests plan a fraction of the prefix and resume, so the whole must fit the ranks too
            if (prefix.count < limit &&
                (PREFIX_FRACTION == 1.0 || Persistence::countEdges(distances, *grid, cutoff).count < limit))
            {
                return prefix;
            }
            // nor can a larger threshold help, or the full stream fit
            cutoff = numeric_limits<double>::infinity();
            grid.reset();
            return nullopt;
        };
        auto certify = [&]() -> optional<EdgeHistogram>
        {
            cutoff = grid->getCutoff(threshold);
            return cutoff < threshold ? countPrefix() : nullopt;
        };
#if defined(HOMOLOGY_NO_CUTOFF)
        bool certifiable = false;
#else
        bool certifiable = getActiveDim(distances.size(), options, cycles, true) == 1 && distances.births.empty() &&
                           (!options.threshold || *options.threshold > 0) && PointGrid::isUseful(distances);
#if defined(HOMOLOGY_GENERAL_ALL)
        certifiable = false;
#endif
#endif
        // a cloud whose h1 pass ends at a certified length before the threshold, or before a bound of the enclosing
        // radius when none is given, needs neither the radius nor a count of every edge (section 1.16); one too
        // wide for that is certified once the count has checked every distance
        bool early = certifiable && PointGrid::isSafe(distances);
        if (early)
        {
            grid.emplace(distances);
            // with a certified end, the Betti numbers are counted at this bound rather than the radius: every bar
            // ends before it, so any length past the end gives the same counts
            threshold = options.threshold ? *options.threshold : grid->getRadiusBound();
            if (auto prefix = certify())
            {
                return stream(nullopt, std::move(prefix));
            }
        }
        // up to h_k with k >= 2 no class of degree k or less is alive past the end of section 1.21, so no edge past it
        // is read and every bar is the same; the Betti numbers are counted at the end, where they are those of the
        // threshold or the radius
        int degree = min(options.max_dim, distances.size() - 1);
        double end = numeric_limits<double>::infinity();
        optional<PointGrid> cover;
        if (hasHigherEnd(distances, options, cycles))
        {
            cover.emplace(distances);
            end = cover->getCutoff(options.threshold ? *options.threshold : cover->getRadiusBound(), degree);
        }
        // getH0 checks every distance it reads, so a given threshold needs no pass of its own
        if (isfinite(end))
        {
            threshold = end;
        }
        else if (options.threshold)
        {
            threshold = *options.threshold;
        }
        else
        {
            // a cloud bound for the matrix unless it ends builds the matrix now, once, and finds the radius there
            optional<DistanceMatrix> matrix;
            if (dense)
            {
                matrix.emplace(DistanceMatrix::fromRows(distances));
                threshold = vietorisRips::getThreshold(*matrix, options);
            }
            else
            {
                threshold = getRadius(distances, early);
                cout << "Enclosing radius " << threshold << endl;
            }
            // the bound may fall short of the radius, which can still certify
            if (grid)
            {
                if (auto prefix = certify())
                {
                    return stream(nullopt, std::move(prefix));
                }
            }
            if (cover)
            {
                end = cover->getCutoff(threshold, degree);
                threshold = min(threshold, end);
            }
            // no end after all: the matrix, as the shortcut above, with the radius as its threshold
            if (matrix && !isfinite(end))
            {
                Options given = options;
                given.threshold = threshold;
                return reduction(std::move(*matrix), given, threshold, filtrationTime, cycles);
            }
        }
        cover.reset();
        bool ended = isfinite(end);
        if (ended)
        {
            cout << "Certified end at length " << end << endl;
        }
        // a failed certificate's grid is not held through the count: a stream of several slabs builds its own,
        // in a pass over the points
        grid.reset();
        auto histogram = Persistence::countEdges(distances, threshold);
        // with no certified end the threshold ends the witness argument instead, and the trial reads the grid;
        // under a budget the trial's lists are not planned for, so the stream goes on as before; no grid is
        // built for a ladder that is empty, as for a cloud of copies; a trial ranks only the edges it
        // takes, so it may start past the ranks of a whole stream, which is refused only if it is needed
        bool streamable = canStream(distances, options, cycles, histogram);
        bool trying = certifiable && !options.memory_budget && histogram.count >= TRIAL_EDGES &&
                      (streamable || histogram.count >= STREAM_EDGES) &&
                      !getTrials(distances.size(), histogram, threshold).empty();
        if (streamable || (trying && histogram.count >= STREAM_EDGES))
        {
            if (certifiable && !early)
            {
                grid.emplace(distances);
                if (auto prefix = certify())
                {
                    return stream(histogram, std::move(prefix));
                }
            }
            if (trying)
            {
                if (!grid)
                {
                    grid.emplace(distances);
                }
            }
            else
            {
                grid.reset();
            }
            if (streamable)
            {
                return stream(histogram, nullopt);
            }
            // a trial past the ranks of a whole stream that would need more of them leaves the cloud to the passes
            // below, as before it; only that refusal is caught, which nothing else throws
            try
            {
                return stream(histogram, nullopt);
            }
            catch (const range_error &)
            {
                cout << "The trial did not stop, and a whole stream would take too many edges" << endl;
            }
            grid.reset();
        }
        auto h0 = Persistence::getH0(distances, threshold, histogram);
        bool withheld = withhold(distances.size(), h0, options, !distances.births.empty());
        bool rows = false;
        if (int pass = getActivePass(distances.size(), options, cycles, h0, rows))
        {
            // these two paths read only the edges, so kept squares go before them
            distances.dropSquares();
            return checkEnd(runActive(pass, rows, distances.size(), std::move(h0), start, filtrationTime, cycles),
                            ended);
        }
        if (withheld || isSparse(distances.size(), h0, options))
        {
            distances.dropSquares();
            SparseGraph source(distances.size(), h0);
            return checkEnd(reduce(source, std::move(h0), options, start, filtrationTime, cycles), ended);
        }
        // the matrix rows come from the same getRow as the edges, so the two agree to the bit
        auto distanceMatrix = DistanceMatrix::fromSquares(distances);
        DenseRips<double> source(distanceMatrix, threshold);
        return checkEnd(reduce(source, std::move(h0), options, start, filtrationTime, cycles), ended);
    }

    static vector<Interval> reduction(int numberOfVertices, vector<Edge> edges, const Options &options,
                                      double &threshold, double &filtrationTime, SparseTimings *timings = nullptr,
                                      vector<Cycle> *cycles = nullptr)
    {
        auto start = Clock::now();
        threshold = options.threshold.value_or(numeric_limits<double>::infinity());
        auto h0 = Persistence::getH0(numberOfVertices, std::move(edges), threshold);
        withhold(numberOfVertices, h0, options, false);
        auto merged = Clock::now();
        if (timings)
        {
            timings->h0 = Milliseconds(merged - start).count();
            timings->neighbours = 0.0;
            timings->dim_one = 0.0;
        }
        bool rows = false;
        if (int pass = getActivePass(numberOfVertices, options, cycles, h0, rows))
        {
            // the active passes build what they need from the sorted edges
            return runActive(pass, rows, numberOfVertices, std::move(h0), start, filtrationTime, cycles,
                             timings);
        }
        SparseGraph source(numberOfVertices, h0);
        if (timings)
        {
            timings->neighbours = Milliseconds(Clock::now() - merged).count();
        }
        return reduce(source, std::move(h0), options, start, filtrationTime, cycles, timings);
    }

private:
    // the edges a pass past h2 needs, withheld or moved later; the h2 pass with its stars is cheaper
    // than withholding (torus4 500: 0.08 s against 0.73 s to withhold); vertex births change which edges come with a
    // vertex, and cycle representatives would change, so both keep every edge; the planes are three bits a
    // pair, so a cloud of more vertices keeps them too
    static bool withhold(int n, H0Result &h0, const Options &options, bool born)
    {
#if defined(HOMOLOGY_NO_WITHHOLD)
        return false;
#endif
        if (min(options.max_dim, n - 1) < 3 || options.want_cycles || born || n > WITHHOLD_VERTICES ||
            h0.candidates.empty() || h0.candidates.size() >= static_cast<size_t>(numeric_limits<int>::max()))
        {
            return false;
        }
        size_t edges = h0.candidates.size() + h0.merges.size();
        h0.withheld_from = edges;
        EdgeWithholding withholding(n);
        int64_t held = withholding.run(h0);
        if (withholding.getGivenUp())
        {
            cout << "Withholding gave up after " << withholding.getGivenUp() << " of " << edges << " edges" << endl;
        }
        else
        {
            cout << "Withheld " << held << " of " << edges << " edges, " << withholding.getReturned()
                 << " came back later" << endl;
        }
        // an unchanged filtration may still take the dense path
        return withholding.isChanged();
    }

    // a cloud asked for h2 or h3 has the end of section 1.21 when its grid bounds the cover, as for the h1 end, which
    // a run with cycles keeps out of too
    static bool hasHigherEnd(const PointDistances &distances, const Options &options, vector<Cycle> *cycles)
    {
#if defined(HOMOLOGY_NO_CUTOFF)
        return false;
#endif
        return min(options.max_dim, distances.size() - 1) >= 2 && !(options.want_cycles && cycles) &&
               distances.births.empty() && (!options.threshold || *options.threshold > 0) &&
               PointGrid::isUseful(distances) && PointGrid::isSafe(distances);
    }

    // past an end of section 1.21 the points are connected and no class of higher degree is alive, so a bar left
    // open means the cover or its rounding is wrong, and is refused rather than reported as infinite
    static vector<Interval> checkEnd(vector<Interval> intervals, bool ended)
    {
        if (ended)
        {
            int components = 0;
            for (const Interval &interval : intervals)
            {
                if (isinf(interval.death) && (interval.dimension > 0 || ++components > 1))
                {
                    throw logic_error("a class outlived the certified end");
                }
            }
        }
        return intervals;
    }

    // idea from: Bauer, Ripser (2021), sparse distance matrix below the threshold
    // a dense coface search reads every vertex, a sparse one only the shortest neighbour list
    static bool isSparse(int n, const H0Result &h0, const Options &options)
    {
#if defined(HOMOLOGY_FORCE_SPARSE)
        // lets the tests run every input through one path or the other
        return true;
#elif defined(HOMOLOGY_FORCE_DENSE)
        return false;
#endif
        size_t edges = h0.candidates.size() + h0.merges.size();
        // measured crossover: sparse wins below about 40% of all pairs
        // h0 alone never searches cofaces, so the graph would be built for nothing
        return options.max_dim >= 1 && edges < 0.35 * n * (n - 1.0) / 2;
    }

    // the top dimension a homology pass could take before the edges are known, or 0
    // streamed: for the streamed h1 pass, whose plane replaces the edge list of a dense input
    static int getActiveDim(int n, const Options &options, vector<Cycle> *cycles, bool streamed = false)
    {
#if defined(HOMOLOGY_NO_ACTIVE)
        return 0;
#endif
        // cycle representatives come from the cohomology pivots
        int lastDim = min(options.max_dim, n - 1);
        if ((options.want_cycles && cycles) || lastDim < 1)
        {
            return 0;
        }
        // from h2 on, the general pass while every simplex index fits; past the cap its planes
        // do not fit, and getActivePass takes neighbour rows
        if (lastDim > 1)
        {
            return ActiveHk<0>::fits(n, lastDim) ? lastDim : 0;
        }
        // the streamed h1 pass has one plane of n^2 bits, a thirty-second of the distance matrix that dense
        // cohomology would build instead, so it has no cap of its own (canStream weighs it against the edges);
        // a sparse input past the cap keeps sparse cohomology, whose search starts from the shorter neighbour
        // list where active h1 would scan the live lists of both ends
        if (streamed)
        {
            return 1;
        }
        return getBitsetBytes(n, 1) > ACTIVE_BITSET_BYTES ? 0 : 1;
    }

    // one adjacency bit per vertex pair in each plane
    static size_t getBitsetBytes(int n, int lastDim)
    {
        // the general pass holds the edges before, and those of its live simplices: the top ones, from h2 on the edges
        // with a set themselves, and from h3 on the ones between
        size_t planes = lastDim == 1 ? 1 : min(lastDim + 1, 4);
#if defined(HOMOLOGY_GENERAL_ALL)
        planes = min(lastDim + 1, 4);
#endif
        return planes * static_cast<size_t>(n) * ((n + 63) / 64) * 8;
    }

    // 0 for cohomology, else the top dimension of the homology pass that replaces it; rows says the pass
    // keeps its edges as neighbour rows rather than bit planes
    static int getActivePass(int n, const Options &options, vector<Cycle> *cycles, const H0Result &h0, bool &rows)
    {
        rows = false;
        int lastDim = getActiveDim(n, options, cycles);
        // ranks are ints in the h1 pass and in the rows
        size_t edges = h0.candidates.size() + h0.merges.size();
        if (lastDim == 0 || h0.candidates.empty() || edges >= static_cast<size_t>(numeric_limits<int>::max()))
        {
            return 0;
        }
#if defined(HOMOLOGY_ACTIVE_ROWS)
        // lets the tests run every pass from h2 on on the rows; h1 keeps its usual choice
        if (lastDim >= 2)
        {
            rows = true;
            return lastDim;
        }
#endif
        // on a sparse graph the bits must not dwarf the edge list itself; the pass then reads rows instead; but a
        // graph that withholding thinned keeps the planes while they fit in the edges it held before (
        // cube 1,000 to h3 keeps 5,934 of 375,863 edges, and its 0.5 MB of planes reduce in 2.7 ms, not 19.5)
        size_t bits = getBitsetBytes(n, lastDim);
        if (bits > ACTIVE_BITSET_BYTES || (bits > 4 * sizeof(Entry) * edges && bits > sizeof(Entry) * h0.withheld_from))
        {
            rows = lastDim >= 2 && fitsStars(n, lastDim, h0);
            return rows ? lastDim : 0;
        }
        return lastDim;
    }

    // whether the planes of the widest star the general pass could meet on neighbour rows stay within the edge list: a
    // link has at most as many vertices as the smaller degree of its edge's ends; as that is often far too many, a star
    // that could take 16 MiB is let through whatever the edges take, and the links of up to WIDE_EDGES edges past that are
    // counted: two joined hubs can share no neighbour
    static bool fitsStars(int n, int lastDim, const H0Result &h0)
    {
        vector<int> degrees(n, 0);
        auto forEachEdge = [&](auto visit)
        {
            for (auto [value, index] : h0.candidates)
            {
                visit(Edge::fromIndex(index, value));
            }
            for (const H0Merge &merge : h0.merges)
            {
                visit(merge.edge);
            }
        };
        forEachEdge([&](const Edge &edge)
                    {
                        degrees[edge.u]++;
                        degrees[edge.v]++;
                    });
        size_t limit = clamp(4 * sizeof(Entry) * (h0.candidates.size() + h0.merges.size()), size_t(16) << 20,
                             ACTIVE_BITSET_BYTES);
        auto isNarrow = [&](int link)
        {
            return getBitsetBytes(link + 2, lastDim) <= limit;
        };
        vector<Edge> wide;
        forEachEdge([&](const Edge &edge)
                    {
                        if (wide.size() <= WIDE_EDGES && !isNarrow(min(degrees[edge.u], degrees[edge.v])))
                        {
                            wide.push_back(edge);
                        }
                    });
        if (wide.size() > WIDE_EDGES)
        {
            return false;
        }
        vector<char> sides;
        for (const Edge &base : wide)
        {
            sides.assign(n, 0);
            int link = 0;
            auto mark = [&](int end, int other)
            {
                int side = end == base.u ? 1 : (end == base.v ? 2 : 0);
                link += side && (sides[other] | side) == 3;
                sides[other] = static_cast<char>(sides[other] | side);
            };
            forEachEdge([&](const Edge &edge)
                        {
                            mark(edge.u, edge.v);
                            mark(edge.v, edge.u);
                        });
            if (!isNarrow(link))
            {
                return false;
            }
        }
        return true;
    }

    // the h1 pass on a wide cloud of whole numbers over a small scale; nothing if the cloud is none, or if another path
    // suits it better
    static optional<vector<Interval>> streamWhole(const vector<Point> &points, const Options &options, double &threshold,
                                                  double &filtrationTime, vector<Cycle> *cycles, Clock::time_point start)
    {
#if defined(HOMOLOGY_NO_WHOLE) || defined(HOMOLOGY_H1_LISTS) || defined(HOMOLOGY_GENERAL_ALL)
        return nullopt;
#endif
        int n = static_cast<int>(points.size());
        if (n < 2 || n > Edge::PACKED_VERTICES || points.front().coords.size() < WHOLE_DIMENSION ||
            getActiveDim(n, options, cycles, true) != 1)
        {
            return nullopt;
        }
        auto distances = WholeDistances::find(points);
        if (!distances)
        {
            return nullopt;
        }
        // the lists of a sparse graph need no plane
        auto isSparse = [&](size_t edges)
        {
            return 3 * ActiveH1::getListBytes(n, edges) < 2 * getBitsetBytes(n, 1);
        };
        if (!distances->isSharp(Persistence::COARSE_BUCKETS))
        {
            return nullopt;
        }
        // where most lengths are alike, as between the corners of a cube, all of a band may have to be measured; the bound of
        // the longest length can be twice too long, so the guess is let off with twice what countEdges allows
        auto [edges, most] = distances->guessEdges(options.threshold.value_or(numeric_limits<double>::infinity()), Persistence::COARSE_BUCKETS);
        if (most > max(edges / 4, Persistence::SORT_SPARE_EDGES / 8) || (options.threshold && isSparse(edges)))
        {
            return nullopt;
        }
        // four bytes a pair, for clouds whose edges fit one slab, which has half the bytes it has for doubles; a threshold
        // may leave few edges, which would not be worth them
        if (!options.memory_budget && !options.threshold && static_cast<size_t>(n) * (n - 1) / 2 <= SLAB_EDGES)
        {
            distances->keepSquares();
        }
        optional<double> found = options.threshold ? options.threshold : distances->getRadius();
        if (!found)
        {
            return nullopt;
        }
        double length = *found;
        // a threshold far past the longest edge would leave every edge in one bucket
        double greatest = options.threshold ? distances->getGreatest() : length;
        size_t held = getPointBytes(points);
        size_t limit = getSlabLimit(*distances, held, 0, options, getBitsetBytes(n, 1), false, true);
        auto histogram = Persistence::countEdges(*distances, length, greatest, limit / WHOLE_SHARE);
        if (!histogram || !canStream(*distances, options, cycles, *histogram) || isSparse(histogram->count))
        {
            return nullopt;
        }
        threshold = length;
        if (!options.threshold)
        {
            cout << "Enclosing radius " << threshold << endl;
        }
        return streamActive(*distances, threshold, std::move(histogram), nullopt, nullopt,
                            numeric_limits<double>::infinity(), options, held, start, filtrationTime, cycles, []()
                            {
                            });
    }

    // the enclosing radius from a few rows on a cloud whose squares are all finite, or from every pair, which
    // checks each one
    static double getRadius(const PointDistances &distances, bool safe)
    {
        if (safe)
        {
            if (auto radius = distances.getRadiusByLandmarks(RADIUS_ROUNDS))
            {
                return *radius;
            }
        }
        return distances.getRadius();
    }

    // the most edges one slab holds: the default cap, or what a memory budget leaves once the input (and held,
    // what the caller keeps alive beside it), the plane, the sort's spare buffer and the per-vertex arrays are
    // paid for; the live h1 sets are not counted, as nothing bounds them in advance
    template <class Distances>
    static size_t getSlabLimit(const Distances &distances, size_t held, size_t edges, const Options &options,
                               size_t adjacency, bool holdsGrid = false, bool packed = false)
    {
        if (!options.memory_budget)
        {
            return SLAB_EDGES;
        }
        int n = distances.size();
        size_t fixed = distances.getBytes() + held + adjacency +
                       (packed && !is_same_v<Distances, WholeDistances> ? PACKED_SPARE_BYTES : SORT_SPARE_BYTES) +
                       static_cast<size_t>(n) * VERTEX_BYTES;
        size_t record = packed ? sizeof(uint64_t) : sizeof(Entry);
        // the measured edges of a band lie beside its words, and are sorted as pairs
        if constexpr (is_same_v<Distances, WholeDistances>)
        {
            fixed += Persistence::SquareBuckets::getBytes(n);
            record += sizeof(Entry) / WHOLE_SHARE;
        }
        size_t budget = *options.memory_budget;
        auto getLimit = [&]()
        {
            return max(budget > fixed ? (budget - fixed) / record : 0, MIN_SLAB_EDGES);
        };
        // the slab pass builds a grid only for several slabs: charging it when one slab fits would split the
        // edges, and the second pass would cost more than the grid saves; the cutoff's grid is held anyway
        if constexpr (is_same_v<Distances, PointDistances>)
        {
            if (holdsGrid || getLimit() < edges)
            {
                fixed += PointGrid::getBytes(distances);
            }
        }
        return getLimit();
    }

    // the caller's points stay alive beside their flattened copy
    static size_t getPointBytes(const vector<Point> &points)
    {
        size_t bytes = points.capacity() * sizeof(Point);
        for (const Point &point : points)
        {
            bytes += point.coords.capacity() * sizeof(double);
        }
        return bytes;
    }

    // an h1-only homology pass that can take its edges as a stream, so the edge list need not exist
    template <class Distances>
    static bool canStream(const Distances &distances, const Options &options, vector<Cycle> *cycles,
                          const EdgeHistogram &histogram)
    {
        int n = distances.size();
#if defined(HOMOLOGY_GENERAL_ALL)
        // the tests send h1 through the general pass too, not the stream
        return false;
#endif
        return getActiveDim(n, options, cycles, true) == 1 &&
               getBitsetBytes(n, 1) <= 4 * sizeof(Entry) * histogram.count &&
               histogram.count < STREAM_EDGES;
    }

    // the lengths a cloud with no certified end tries (section 1.16): from the end of the bucket by which about
    // TRIAL_DEGREE edges a point are in, each TRIAL_GROWTH longer, below the threshold, while the edges up to it are
    // at most a TRIAL_SHARE of all, and their lists with a slab of them at most what would be held instead: the
    // plane and a slab of the stream, or past the ranks of a stream the edge list of the passes that do not stream
    static vector<double> getTrials(int n, const EdgeHistogram &histogram, double threshold)
    {
        vector<double> trials;
        size_t all = histogram.count;
        double length = Persistence::getLengthAt(histogram, TRIAL_DEGREE * n);
        for (int step = 0; step < TRIAL_STEPS && length < threshold && (trials.empty() || length > trials.back());
             step++)
        {
            size_t edges = Persistence::countUpTo(histogram, length);
            // past the ranks of a whole stream, a trial may take no more than they hold
            if (edges > all / TRIAL_SHARE || edges >= STREAM_EDGES)
            {
                break;
            }
#if !defined(HOMOLOGY_SLAB_EDGES)
            size_t held = all < STREAM_EDGES ? getBitsetBytes(n, 1) + min(all, SLAB_EDGES) * sizeof(Entry)
                                             : all * sizeof(Entry);
            if (ActiveH1::getListBytes(n, edges) + min(edges, SLAB_EDGES) * sizeof(Entry) > held)
            {
                break;
            }
#endif
            trials.push_back(length);
            length *= TRIAL_GROWTH;
        }
        return trials;
    }

    // the edges of a band as lengths and keys, in order
    static void measure(const WholeDistances &distances, span<const uint64_t> band, vector<Entry> &measured)
    {
        array<pair<int, int>, 256> pairs;
        array<double, 256> lengths;
        measured.resize(band.size());
        for (size_t start = 0; start < band.size(); start += pairs.size())
        {
            size_t count = min(pairs.size(), band.size() - start);
            for (size_t k = 0; k < count; k++)
            {
                uint64_t word = band[start + k];
                pairs[k] = {static_cast<int>(word >> 16 & 0xffff), static_cast<int>(word & 0xffff)};
            }
            distances.getLengths(pairs.data(), count, lengths.data());
            for (size_t k = 0; k < count; k++)
            {
                measured[start + k] = {lengths[k], Edge::getKey(pairs[k].second, pairs[k].first)};
            }
        }
        vector<size_t> counts;
        vector<Entry> spare;
        Persistence::sortBucket(measured.data(), measured.data() + measured.size(), counts, spare);
    }

    // Kruskal's loop and the h1 pass run together over the sorted edges, one slab at a time, holding a
    // record only for each birth that owns a set
    // release is called once the last slab is consumed, so an owned matrix can go before the output grows
    // held is what the caller keeps alive beside the distances, for the budget
    // a point cloud can end early: past the certified length cutoff, from the caller's grid, once no class is alive,
    // every edge closes a triangle with two earlier ones, so it neither joins two components nor leaves a cycle
    // (section 1.16); the caller then counts only the prefix, the edges up to the certified end (or a fraction of
    // it, in the tests), and the threshold is the radius bound until a resumed stream needs the radius itself
    template <class Distances, class Release>
    static vector<Interval> streamActive(Distances &distances, double &threshold,
                                         optional<EdgeHistogram> histogram, optional<EdgeHistogram> prefix,
                                         optional<PointGrid> grid, double cutoff, const Options &options, size_t held,
                                         Clock::time_point start, double &filtrationTime, vector<Cycle> *cycles,
                                         Release release)
    {
        if (cycles)
        {
            cycles->clear();
        }
        int n = distances.size();
        vector<double> births = distances.births;
        if (histogram)
        {
            cout << "Filtration done, took " << histogram->count << " edges" << endl;
        }
        // the pass keeps its earlier edges as lists when they save at least a third of the plane, as the certified
        // prefix of a cloud does (about 135 edges a point where the plane has n bits); a smaller saving is not
        // worth a move to the plane, which holds both for a moment
        auto useLists = [&]([[maybe_unused]] size_t edges, [[maybe_unused]] bool resumed)
        {
#if defined(HOMOLOGY_H1_LISTS)
            // the tests take every stream on the lists, and move every resumed one to the plane
            return !resumed;
#else
            return 3 * ActiveH1::getListBytes(n, edges) < 2 * getBitsetBytes(n, 1);
#endif
        };
        auto getAdjacency = [&](size_t edges, bool lists)
        {
            return lists ? ActiveH1::getListBytes(n, edges) : getBitsetBytes(n, 1);
        };
        if (cutoff < threshold)
        {
            cout << "Certified end at length " << cutoff << endl;
        }
        // with a cutoff, only the edges up to it are planned and filled, from the grid: no class is alive there
        // (section 1.16), so nothing follows; should one be, the rest streams as without one
        double end = prefix ? cutoff * PREFIX_FRACTION : threshold;
        if (prefix)
        {
            cout << "Filtration done, took " << prefix->count << " edges up to length " << end << endl;
        }
        size_t first = prefix ? prefix->count : histogram->count;
        // the lengths tried before the rest streams, and the end of the witness argument (section 1.16): the
        // certified end, or with none the threshold, past which nothing enters (or, at the enclosing radius,
        // every complex is a cone)
        vector<double> trials;
        double last = prefix ? cutoff : threshold;
        if constexpr (is_same_v<Distances, PointDistances>)
        {
            if (prefix && prefix->count >= TRIAL_EDGES)
            {
                trials.assign(TRIAL_FRACTIONS.begin(), TRIAL_FRACTIONS.end());
                for (double &trial : trials)
                {
                    // of the certified end, so the checked build, which plans half, tries the same lengths
                    trial *= cutoff;
                }
            }
            else if (!prefix && grid && histogram->count >= TRIAL_EDGES)
            {
                trials = getTrials(n, *histogram, threshold);
            }
        }
        // a trial needs the lists, whose first entries are the witness candidates
        bool lists = useLists(first, false) || (!prefix && !trials.empty());
        constexpr bool whole = is_same_v<Distances, WholeDistances>;
        bool packed = whole;
        if constexpr (is_same_v<Distances, DistanceMatrix>)
        {
            packed = n > 1 && n <= Edge::PACKED_VERTICES && distances.getFloats(1);
        }
        size_t slabLimit = getSlabLimit(distances, held, first, options, getAdjacency(first, lists),
                                        grid.has_value(), packed);
        vector<Interval> intervals;
        vector<Interval> h0;
        {
            DisjointSet dsu(n, births);
            vector<bool> killed(n, false);
            // a length costs a load an axis where a mark costs one: past three axes a hub's step 1 could cost far
            // more than the marks it saves (K(2, 958) in 959 dimensions)
            const PointDistances *points = nullptr;
            if constexpr (is_same_v<Distances, PointDistances>)
            {
                points = births.empty() && distances.getDimension() <= PointGrid::MAX_DIMENSION ? &distances : nullptr;
            }
            ActiveH1 pass(n, lists, !options.memory_budget, points);
            // building and sorting the slabs is the filtration, Kruskal's loop and the h1 pass the reduction
            double consuming = 0.0;
            size_t slabs = 0;
            size_t taken = 0;
            bool stopped = false;
            // the edges up to here were taken from the certified prefix
            double skipped = -numeric_limits<double>::infinity();
            // where the bands of an unsorted slab end; none if it is sorted
            span<const size_t> bounds;
            size_t unsorted = 0;
            size_t unsortedPlanar = 0;
            // the bands sorted with their spare buffer in the slab, past class planes that lie there
            size_t beside = 0;
            // a band that keeps over half its edges costs more to ask than to sort: the next are only sorted, twice as
            // many each time it happens again
            size_t pause = 0;
            size_t waiting = 0;
            // the lengths of a band's edges that are not safe, where the slab holds squares of whole numbers
            vector<Entry> measured;
            [[maybe_unused]] double reached = 0.0;
            auto consume = [&](auto &slab)
            {
                auto started = Clock::now();
                slabs++;
                // under a budget the planes get no credit for the bytes packing saves
                size_t saved = options.memory_budget ? 0 : slab.size() * (sizeof(Entry) - sizeof(slab[0]));
                size_t words = sizeof(slab[0]) / sizeof(uint64_t);
                // the edges taken since the pass last saw the slab, which it does once a block, however the bands fall
                size_t unseen = ActiveH1::PLANE_BLOCK;
                [[maybe_unused]] size_t offset = 0;
                // where the last band starts: the last time a pass that waits for room in the slab is sure to ask
                size_t last = 0;
                size_t before = 0;
                for (size_t end : bounds)
                {
                    last = end > before ? before : last;
                    before = end;
                }
                auto take = [&](size_t start, size_t end)
                {
                    while (start < end && !stopped)
                    {
                        if (unseen == ActiveH1::PLANE_BLOCK)
                        {
                            pass.lend(slab.getBytes(), start * words, slab.size() - start, saved, last - min(start, last));
                            unseen = 0;
                        }
                        size_t count = min(ActiveH1::PLANE_BLOCK - unseen, end - start);
                        auto records = [&]()
                        {
                            if constexpr (whole)
                            {
                                return span<const Entry>(measured).subspan(start - offset, count);
                            }
                            else
                            {
                                return slab.renew(start).first(count);
                            }
                        }();
                        for (const auto &record : records)
                        {
                            auto [value, key] = Edge::unpack(record);
                            if (value <= skipped)
                            {
                                continue;
                            }
                            // every later edge is at least as long, so certified too
                            if (value > cutoff && pass.isEmpty())
                            {
                                stopped = true;
                                break;
                            }
                            taken++;
                            Edge edge = Edge::fromKey(key, value);
                            int birth = dsu.unite(edge.u, edge.v);
                            if (birth == -1)
                            {
                                pass.addBirth(value, edge.u, edge.v, intervals);
                                continue;
                            }
                            killed[birth] = true;
                            double time = births.empty() ? 0.0 : births[birth];
                            h0.emplace_back(0, time, value, birth, -1, birth, edge.index);
                            pass.addTree(edge.u, edge.v);
                        }
                        unseen += count;
                        start += count;
                    }
                };
                // only packed edges come in bands: the others, sorted already, keep a loop of their own
                if constexpr (!is_same_v<remove_cvref_t<decltype(slab[0])>, uint64_t>)
                {
                    take(0, slab.size());
                }
                else
                {
                    size_t begin = 0;
                    for (size_t end : bounds)
                    {
                        if (end == begin)
                        {
                            continue;
                        }
                        size_t kept = end - begin;
                        if (pass.isWaiting())
                        {
                            pass.lendAgain(slab.getBytes(), begin * words, saved, last - begin);
                        }
                        // the planes lie before begin, so the band is made again before it is read
                        auto band = slab.renew(begin).first(kept);
                        if (waiting > 0)
                        {
                            waiting--;
                        }
                        else
                        {
                            kept = pass.takeSafe(band.data(), band.data() + band.size());
                            // a length costs more than to ask
                            pause = 2 * kept > end - begin && !whole ? min(2 * pause + 1, MAX_PAUSE) : 0;
                            waiting = pause;
                        }
                        unsorted += end - begin - kept;
                        unsortedPlanar += pass.isPlanar() ? end - begin - kept : 0;
                        taken += end - begin - kept;
                        if constexpr (whole)
                        {
                            measure(distances, band.first(kept), measured);
                            // the bands follow each other, whatever their ranges said (M73)
                            assert(measured.empty() || measured.front().first >= reached);
                            reached = measured.empty() ? reached : measured.back().first;
                            offset = begin;
                            take(begin, begin + kept);
                            begin = end;
                            continue;
                        }
                        // the edges before the band are taken: the sort's spare buffer may lie there, past the planes;
                        // else it goes before the pass runs
                        {
                            bool roomy = kept <= begin && (begin - kept) * words >= pass.getSlabWords();
                            auto *item = roomy ? slab.renew(begin - kept).data() + kept : band.data();
                            vector<size_t> counts;
                            vector<uint64_t> spare;
                            bool spared = Persistence::sortBucket(item, item + kept, counts, spare, roomy ? item - kept : nullptr);
                            beside += spared && roomy && pass.getSlabWords() > 0;
                        }
                        take(begin, begin + kept);
                        begin = end;
                    }
                }
                if (pass.isPlanar())
                {
                    pass.lend(slab.getBytes(), (stopped ? 0 : slab.size()) * words, 0, saved);
                }
                pass.giveBack();
                consuming += Milliseconds(Clock::now() - started).count();
                return !stopped;
            };
            if constexpr (is_same_v<Distances, PointDistances>)
            {
                if (prefix || !trials.empty())
                {
                    // the edges up to the given length not taken yet, counted from the grid unless given
                    auto extend = [&](double to, optional<EdgeHistogram> edges)
                    {
                        if (!edges)
                        {
                            edges = Persistence::countEdges(distances, *grid, to, skipped);
                        }
                        Persistence::fillEdges(distances, to, *edges, slabLimit, consume, &*grid);
                        // the longest edge taken rather than the end: the same edges, and a resumed stream then
                        // meets equal lengths at the boundary, which the tests need to see each taken once
                        if (edges->count > 0)
                        {
                            skipped = max(skipped, edges->largest);
                        }
                    };
                    // the trial: if no class is alive at a shorter length b and every pair in
                    // (b, last] has a witness, a point strictly nearer to both ends, the stream may stop at b;
                    // the witnesses are checked in no order, but each closes a triangle with two edges earlier in
                    // the true order, so by induction no such pair joins two components or leaves a cycle;
                    // a pair without a witness among the few candidates is searched among all
                    // the points, and one without any stays unresolved: the ordered stream then resumes up to the
                    // longest of them, every edge on the way
                    size_t rescue = (prefix ? prefix->count : histogram->count) / RESCUE_SHARE;
                    for (double trial : trials)
                    {
                        if (!pass.canWitness())
                        {
                            // a hub can move the pass to the plane mid-stream, and the lists with the candidates go
                            break;
                        }
                        EdgeHistogram edges = Persistence::countEdges(distances, *grid, trial, skipped);
                        cout << "Trial prefix up to length " << trial << ", " << edges.count << " more edges" << endl;
                        extend(trial, edges);
                        if (!pass.isEmpty())
                        {
                            continue;
                        }
                        if (!pass.canWitness())
                        {
                            break;
                        }
                        double unresolved = -numeric_limits<double>::infinity();
                        size_t pairs = 0;
                        size_t failed = 0;
                        size_t rescued = 0;
                        double above = nextafter(trial, numeric_limits<double>::infinity());
                        // only the longest pair without a witness matters, so shorter ones are not searched
                        size_t reads = 0;
                        auto check = [&](double value, int i, int j)
                        {
                            pairs++;
                            if (value <= unresolved)
                            {
                                return;
                            }
                            // a check that gives up leaves every pair to the stream, as without a trial
                            if (reads > ActiveH1::WITNESS_WORK * (pairs + n))
                            {
                                unresolved = last;
                                failed++;
                            }
                            else if (!pass.hasWitness(i, j, value, reads))
                            {
                                // a few pairs near the end can have no witness among the candidates, and the
                                // longest would resume the stream almost to the end (the dragon)
                                if (pass.findWitness(i, j, value, rescue))
                                {
                                    rescued++;
                                    return;
                                }
                                unresolved = value;
                                failed++;
                            }
                        };
                        Persistence::forEachPair(distances, *grid, above, last, check);
                        cout << "Checked " << pairs << " pairs up to length " << last << ", " << rescued
                             << " with a witness past the candidates, " << failed
                             << " raised the longest without a witness to " << unresolved << endl;
                        if (unresolved > trial)
                        {
                            // the resume can take most of the edges, which the lists may not be the smaller for
                            EdgeHistogram edges = Persistence::countEdges(distances, *grid, unresolved, skipped);
                            // a trial past the ranks of a whole stream may not take more than they hold
                            if (taken + edges.count >= STREAM_EDGES)
                            {
                                throw range_error("too many edges to stream");
                            }
                            if (!useLists(taken + edges.count, true))
                            {
                                pass.usePlane();
                            }
                            extend(unresolved, edges);
                        }
                        stopped = pass.isEmpty();
                        break;
                    }
                    if (prefix && !stopped)
                    {
                        // the planned prefix itself, unless a trial took some or all of it
                        if (skipped < end)
                        {
                            extend(end, skipped < 0.0 ? optional(*prefix) : nullopt);
                        }
                        stopped = end >= cutoff && pass.isEmpty();
                    }
                }
            }
            if (!stopped)
            {
                if constexpr (is_same_v<Distances, PointDistances>)
                {
                    // a trial past the ranks of a whole stream cannot go on to it
                    if (!prefix && histogram->count >= STREAM_EDGES)
                    {
                        throw range_error("too many edges to stream");
                    }
                    if (prefix || !trials.empty())
                    {
                        // the radius, which a certified prefix put off: its threshold was a bound of it
                        if (!histogram && !options.threshold)
                        {
                            threshold = getRadius(distances, PointGrid::isSafe(distances));
                            cout << "Enclosing radius " << threshold << endl;
                        }
                        // only the edges past those taken, so that the prefix is not filled and sorted again
                        histogram = Persistence::countEdges(distances, *grid, threshold, skipped);
                        size_t all = taken + histogram->count;
                        cout << "Resumed past the prefix, " << all << " edges in all" << endl;
                        // a resumed stream takes every edge, which the lists may no longer be the smaller for
                        if (lists && !useLists(all, true))
                        {
                            pass.usePlane();
                        }
                        slabLimit = getSlabLimit(distances, held, histogram->count, options,
                                                 getAdjacency(all, lists && useLists(all, true)), grid.has_value());
                    }
                }
                if constexpr (whole)
                {
                    // once, as growing would hold the old lengths and the new
                    measured.reserve(*max_element(histogram->sizes.begin(), histogram->sizes.end()));
                    Persistence::fillBands(distances, threshold, *histogram, slabLimit, consume, bounds);
                    cout << "Measured " << taken - unsorted << " of " << taken << " edges between whole numbers" << endl;
                }
                if constexpr (is_same_v<Distances, DistanceMatrix>)
                {
                    if (packed)
                    {
                        // without a certified end nothing stops the stream early, so every band is taken
                        Persistence::fillEdges<uint64_t>(distances, threshold, *histogram, slabLimit, consume, nullptr,
                                                         &bounds);
                        cout << "Took " << unsorted << " edges without sorting them, " << unsortedPlanar
                             << " on class planes, and sorted " << beside << " bands beside planes in the slab" << endl;
                    }
                }
                if constexpr (!whole)
                {
                    if (!packed)
                    {
                        Persistence::fillEdges(distances, threshold, *histogram, slabLimit, consume, grid ? &*grid : nullptr);
                    }
                }
            }
            // the grid goes before the output grows
            grid.reset();
            filtrationTime = Milliseconds(Clock::now() - start).count() - consuming;
            cout << "Streamed in " << slabs << " slabs of at most " << slabLimit << " edges" << endl;
            if (stopped)
            {
                cout << "Stopped after " << taken << " edges" << endl;
            }
            release();
            for (int i = 0; i < n; i++)
            {
                double time = births.empty() ? 0.0 : births[i];
                if (!killed[i] && time <= threshold)
                {
                    h0.emplace_back(0, time, numeric_limits<double>::infinity(), i, -1, i, -1);
                }
            }
            pass.finish(intervals);
        }
        // h0 bars first, as the other passes give them; the h1 bars can be many, so the few h0 bars move
        size_t cycleCount = intervals.size();
        intervals.insert(intervals.end(), h0.begin(), h0.end());
        rotate(intervals.begin(), intervals.begin() + cycleCount, intervals.end());
        return intervals;
    }

    static vector<Interval> runActive(int pass, bool rows, int n, H0Result h0, Clock::time_point start,
                                      double &filtrationTime, vector<Cycle> *cycles,
                                      SparseTimings *timings = nullptr)
    {
        if (cycles)
        {
            cycles->clear();
        }
        cout << "Filtration done, took " << h0.candidates.size() + h0.merges.size() << " edges" << endl;
        vector<Interval> intervals = std::move(h0.intervals);
        filtrationTime = Milliseconds(Clock::now() - start).count();
        auto started = Clock::now();
        // timed before the pass is destroyed, as the cohomology path is
        auto record = [&]()
        {
            if (timings)
            {
                timings->dim_one = Milliseconds(Clock::now() - started).count();
            }
        };
#if defined(HOMOLOGY_GENERAL_ALL)
        // the tests send every pass through the general one
        if (true)
#else
        if (pass > 1)
#endif
        {
            auto runGeneral = [&](auto degree, auto sparse)
            {
                ActiveHk<degree.value, sparse.value> general(n, pass, std::move(h0.candidates), h0.merges);
                general.run(intervals);
                record();
            };
            if (rows && pass == 3)
            {
                runGeneral(integral_constant<int, 3>(), true_type());
            }
            else if (rows && pass == 2)
            {
                runGeneral(integral_constant<int, 2>(), true_type());
            }
            else if (rows)
            {
                runGeneral(integral_constant<int, 0>(), true_type());
            }
            else
            {
                switch (pass)
                {
#if defined(HOMOLOGY_GENERAL_ALL)
                case 1:
                    runGeneral(integral_constant<int, 1>(), false_type());
                    break;
#endif
                case 2:
                    runGeneral(integral_constant<int, 2>(), false_type());
                    break;
                case 3:
                    runGeneral(integral_constant<int, 3>(), false_type());
                    break;
                case 4:
                    runGeneral(integral_constant<int, 4>(), false_type());
                    break;
                case 5:
                    runGeneral(integral_constant<int, 5>(), false_type());
                    break;
                case 6:
                    runGeneral(integral_constant<int, 6>(), false_type());
                    break;
                case 7:
                    runGeneral(integral_constant<int, 7>(), false_type());
                    break;
                case 8:
                    runGeneral(integral_constant<int, 8>(), false_type());
                    break;
                default:
                    runGeneral(integral_constant<int, 0>(), false_type());
                }
            }
        }
        else
        {
            ActiveH1 h1(n);
            size_t next = 0;
            size_t taken = 0;
            for (auto [value, index] : h0.candidates)
            {
                if (taken++ % ActiveH1::PLANE_BLOCK == 0)
                {
                    // no slab: the planes have only what the sets give back, and stay to the end
                    h1.lend(nullptr, 0, numeric_limits<int>::max());
                }
                while (next < h0.merges.size() &&
                       pair(h0.merges[next].edge.value, h0.merges[next].edge.index) < pair(value, index))
                {
                    h1.addTree(h0.merges[next].edge.u, h0.merges[next].edge.v);
                    next++;
                }
                Edge edge = Edge::fromIndex(index, value);
                h1.addBirth(value, edge.u, edge.v, intervals);
            }
            h1.finish(intervals);
            record();
        }
        return intervals;
    }

    template <class F>
    static vector<Interval> reduce(const F &source, H0Result h0, const Options &options, Clock::time_point start,
                                   double &filtrationTime, vector<Cycle> *cycles, SparseTimings *timings = nullptr)
    {
        if (cycles)
        {
            cycles->clear();
        }
        if (!options.want_cycles)
        {
            cycles = nullptr;
        }

        int maxDim = options.max_dim;
        if (maxDim < 0)
        {
            throw invalid_argument("invalid maxdim");
        }

        BinomialTable table(source.size(), maxDim + 1LL);
        vector<Entry> columns;
        vector<Entry> mergeEdges;
        int lastDim = min(maxDim, source.size() - 1);
        size_t edgeCount = h0.candidates.size() + h0.merges.size();

        if (lastDim >= 1)
        {
            columns = std::move(h0.candidates);
        }

        if (lastDim > 1)
        {
            for (const H0Merge &merge : h0.merges)
            {
                mergeEdges.emplace_back(merge.edge.value, merge.edge.index);
            }
        }

        cout << "Filtration done, took " << edgeCount << " edges" << endl;
        vector<Interval> intervals = std::move(h0.intervals);
        auto merges = cycles && lastDim >= 1 ? std::move(h0.merges) : vector<H0Merge>();
        h0 = H0Result();
        if constexpr (is_same_v<F, SparseGraph>)
        {
            if (lastDim == 1)
            {
                // at most one more bar per edge column
                intervals.reserve(intervals.size() + columns.size());
            }
        }
        filtrationTime = Milliseconds(Clock::now() - start).count();

        // simplices of this dimension that are not columns, kept only to generate the next one
        vector<Entry> others;
        for (int dim = 1; dim <= lastDim; dim++)
        {
            auto started = Clock::now();
            auto pivots = reduceDimension(source, table, columns, dim, intervals);
            if (dim == 1 && timings)
            {
                timings->dim_one = Milliseconds(Clock::now() - started).count();
            }
            if (dim == 1 && cycles)
            {
                getCycles(source, table, pivots, merges, intervals, *cycles, options.short_rings);
                merges = vector<H0Merge>();
            }
            if (dim == lastDim)
            {
                break;
            }

            vector<Entry> next;
            vector<Entry> nextOthers;
            // the top dimension generates nothing, so its non-columns need not be kept
            bool keep = dim + 1 < lastDim;
            auto generate = [&](const vector<Entry> &faces)
            {
                getNext(source, table, faces, dim, pivots, next, nextOthers, keep);
            };
            generate(columns);
            generate(others);
            if (dim == 1)
            {
                generate(mergeEdges);
                mergeEdges = vector<Entry>();
            }

            sort(next.begin(), next.end());
            columns = std::move(next);
            others = std::move(nextOthers);
        }

        return intervals;
    }

    static void getSums(const BinomialTable &table, const vector<int> &vertices,
                        vector<int64_t> &prefix, vector<int64_t> &suffix)
    {
        int count = vertices.size();
        prefix.resize(count + 1);
        suffix.resize(count + 1);
        prefix[0] = 0;
        suffix[count] = 0;
        for (int i = 0; i < count; i++)
        {
            prefix[i + 1] = prefix[i] + table.getCoefficient(vertices[i], i + 1);
            int j = count - i - 1;
            suffix[j] = suffix[j + 1] + table.getCoefficient(vertices[j], j + 2);
        }
    }

    template <class F, class Visit>
    static void getCofaces(const F &source, const BinomialTable &table, const vector<int> &vertices,
                           double birth, vector<int64_t> &prefix, vector<int64_t> &suffix, Visit visit)
    {
        int count = vertices.size();
        if (count == source.size())
        {
            return;
        }

        getSums(table, vertices, prefix, suffix);
        int position = 0;
        source.getCofaces(vertices, birth, false, [&](int v, double value)
                          {
                              while (position < count && vertices[position] < v)
                              {
                                  position++;
                              }
                              int64_t index = prefix[position] + table.getCoefficient(v, position + 1) + suffix[position];
                              return visit(Entry(value, index), v, position);
                          });
    }

    // idea from: Bauer, Ripser (2021), apparent pairs
    template <class F>
    static int64_t getApparentDeath(const F &source, const BinomialTable &table,
                                    const vector<int> &vertices, double birth,
                                    vector<int64_t> &prefix, vector<int64_t> &suffix)
    {
        int64_t death = -1;
        getCofaces(source, table, vertices, birth, prefix, suffix, [&](const Entry &coface, int vertex, int position)
                   {
                       if (coface.first != birth)
                       {
                           return true;
                       }

                       // removing a smaller vertex gives a larger face index
                       for (int i = 0; i < position; i++)
                       {
                           if (getFaceValue(source, vertices, vertex, i) == birth)
                           {
                               return false;
                           }
                       }
                       death = coface.second;
                       return false;
                   });
        return death;
    }

    template <class F>
    static double getFaceValue(const F &source, const vector<int> &vertices, int vertex, int removed)
    {
        double value = -numeric_limits<double>::infinity();
        int count = vertices.size();
        for (int i = 0; i < count; i++)
        {
            if (i == removed)
            {
                continue;
            }

            value = max(value, source.getEdge(vertex, vertices[i]));
            for (int j = 0; j < i; j++)
            {
                if (j != removed)
                {
                    value = max(value, source.getEdge(vertices[i], vertices[j]));
                }
            }
        }
        return value;
    }

    // sorts each new simplex into a column to reduce or, if it is cleared or in an apparent pair, a
    // simplex kept only to generate the dimension above
    // idea from: Bauer, Ripser (2021), apparent pairs recomputed rather than stored
    template <class F>
    static void getNext(const F &source, const BinomialTable &table, const vector<Entry> &faces, int dim,
                        const PivotMap<int> &pivots, vector<Entry> &next, vector<Entry> &others, bool keep)
    {
        vector<int64_t> prefix, suffix;
        vector<int> facet;
        for (const Entry &entry : faces)
        {
            auto vertices = table.decode(entry.second, dim);
            auto extended = vertices;
            extended.push_back(0);
            auto visit = [&](int v, double value)
            {
                // appending the largest vertex leaves all other terms in place
                Entry coface(value, entry.second + table.getCoefficient(v, dim + 2));
                extended.back() = v;
                // a pivot or an apparent death of this dimension is cleared; in dimension one
                // apparent deaths are already pivots, as emergent pairs
                // the cheaper apparent-birth test goes first: about half of all simplices are births
                bool column = !pivots.contains(coface.second) &&
                              getApparentDeath(source, table, extended, value, prefix, suffix) == -1 &&
                              (dim == 1 || getApparentFacet(source, table, extended, value, facet, prefix, suffix) == -1);
                if (column)
                {
                    next.push_back(coface);
                }
                else if (keep)
                {
                    others.push_back(coface);
                }
                return true;
            };
            source.getCofaces(vertices, entry.first, true, visit);
        }
    }

    // the facet that pairs apparently with this simplex, or -1
    // idea from: Bauer, Matuszewski, Vejdemo-Johansson (2024), Prop. 5, a facet keeps the diameter
    // exactly when it keeps a longest edge
    template <class F>
    static int64_t getApparentFacet(const F &source, const BinomialTable &table, const vector<int> &vertices,
                                    double value, vector<int> &facet,
                                    vector<int64_t> &prefix, vector<int64_t> &suffix)
    {
        int count = vertices.size();
        // vertex pairs of the longest edges, read once rather than once per facet
        array<pair<int, int>, 64> longest;
        int found = 0;
        for (int i = 0; i < count && found < 64; i++)
        {
            for (int j = 0; j < i && found < 64; j++)
            {
                if (source.getEdge(vertices[i], vertices[j]) == value)
                {
                    longest[found++] = {j, i};
                }
            }
        }
        if (found == 64)
        {
            // too many ties to track: fall back to computing each facet's diameter
            found = -1;
        }

        // removing a smaller vertex gives a larger face index, so the first equal facet is the youngest
        for (int removed = 0; removed < count; removed++)
        {
            bool keeps = false;
            if (found >= 0)
            {
                for (int k = 0; k < found && !keeps; k++)
                {
                    keeps = longest[k].first != removed && longest[k].second != removed;
                }
            }
            facet.clear();
            for (int i = 0; i < count; i++)
            {
                if (i != removed)
                {
                    facet.push_back(vertices[i]);
                }
            }
            if (found < 0)
            {
                keeps = getDiameter(source, facet) == value;
            }
            if (!keeps)
            {
                continue;
            }

            int64_t index = 0;
            for (int i = 0; i < count - 1; i++)
            {
                index += table.getCoefficient(facet[i], i + 1);
            }
            int64_t self = 0;
            for (int i = 0; i < count; i++)
            {
                self += table.getCoefficient(vertices[i], i + 1);
            }
            return getApparentDeath(source, table, facet, value, prefix, suffix) == self ? index : -1;
        }
        return -1;
    }

    template <class F>
    static double getDiameter(const F &source, const vector<int> &vertices)
    {
        double value = -numeric_limits<double>::infinity();
        int count = vertices.size();
        for (int i = 0; i < count; i++)
        {
            for (int j = 0; j < i; j++)
            {
                value = max(value, source.getEdge(vertices[i], vertices[j]));
            }
        }
        return value;
    }

    // leave the first odd entry on the heap so the next addition can cancel it
    template <class Column>
    static Entry getPivot(Column &column)
    {
        while (!column.empty())
        {
            Entry entry = column.top();
            column.pop();
            bool odd = true;
            while (!column.empty() && column.top() == entry)
            {
                column.pop();
                odd = !odd;
            }

            if (odd)
            {
                column.push(entry);
                return entry;
            }
        }

        return {0.0, -1};
    }

    // idea from: Cufar and Virk (2023), involuted persistent homology
    template <class F>
    static void getCycles(const F &source, const BinomialTable &table,
                          const PivotMap<int> &deaths, const vector<H0Merge> &merges,
                          const vector<Interval> &intervals, vector<Cycle> &cycles, int shortRings)
    {
        // the cohomology pivot map also includes the zero-length pairs
        vector<Entry> triangles;
        triangles.reserve(deaths.size());
        deaths.forEach([&](int64_t death, int)
                       {
                           auto v = table.decode(death, 2);
                           double value = max({source.getEdge(v[0], v[1]), source.getEdge(v[0], v[2]),
                                               source.getEdge(v[1], v[2])});
                           triangles.emplace_back(value, death);
                       });
        sort(triangles.begin(), triangles.end());

        PivotMap<size_t> pivotOwner;
        vector<int64_t> records;
        vector<size_t> offsets{0};
        for (const Entry &triangle : triangles)
        {
            auto v = table.decode(triangle.second, 2);
            priority_queue<Entry> column;
            for (int i = 1; i < 3; i++)
            {
                for (int j = 0; j < i; j++)
                {
                    column.emplace(source.getEdge(v[j], v[i]), v[j] + table.getCoefficient(v[i], 2));
                }
            }

            Entry pivot = getPivot(column);
            auto owner = pivotOwner.find(pivot.second);
            while (owner)
            {
                size_t row = *owner;
                for (size_t k = offsets[row]; k < offsets[row + 1]; k++)
                {
                    auto edge = table.decode(records[k], 1);
                    column.emplace(source.getEdge(edge[0], edge[1]), records[k]);
                }
                pivot = getPivot(column);
                owner = pivotOwner.find(pivot.second);
            }

            assert(pivot.second != -1);
            pivotOwner.emplace(pivot.second, offsets.size() - 1);
            while (pivot.second != -1)
            {
                records.push_back(pivot.second);
                column.pop();
                pivot = getPivot(column);
            }
            offsets.push_back(records.size());
        }

        int forestRings = 0;
        vector<int> searchParent, queue;
        if (shortRings > 0)
        {
            // h1 bars were appended from latest to earliest birth
            forestRings = count_if(intervals.begin(), intervals.end(), [](const Interval &bar)
                                  {
                                      return bar.dimension == 1 && bar.death_index == -1;
                                  }) - shortRings;
            searchParent.assign(source.size(), -1);
            queue.reserve(source.size());
        }

        vector<int> parent, depth;
        for (const Interval &bar : intervals)
        {
            if (bar.dimension != 1)
            {
                continue;
            }

            Cycle &cycle = cycles.emplace_back(bar);
            if (bar.death_index == -1)
            {
                if (shortRings > 0 && forestRings <= 0)
                {
                    getOpenCycle(source, table, bar, cycle, searchParent, queue);
                    continue;
                }
                forestRings--;
                if (parent.empty())
                {
                    rootForest(source.size(), merges, parent, depth);
                }
                auto edge = table.decode(bar.birth_index, 1);
                int u = edge[0], v = edge[1];
                cycle.edges.push_back({u, v});

                // the endpoints were already joined at birth, and the final tree path is unique
                while (u != v)
                {
                    if (depth[u] < depth[v])
                    {
                        swap(u, v);
                    }
                    int next = parent[u];
                    cycle.edges.push_back({min(u, next), max(u, next)});
                    u = next;
                }
                continue;
            }

            size_t row = pivotOwner.at(bar.birth_index);
            assert(triangles[row].second == bar.death_index && records[offsets[row]] == bar.birth_index);
            cycle.death_vertices = table.decode(bar.death_index, 2);
            for (size_t k = offsets[row]; k < offsets[row + 1]; k++)
            {
                auto edge = table.decode(records[k], 1);
                cycle.edges.push_back({edge[0], edge[1]});
            }
        }
    }

    template <class F>
    static void getOpenCycle(const F &source, const BinomialTable &table, const Interval &bar,
                             Cycle &cycle, vector<int> &parent, vector<int> &queue)
    {
        auto edge = table.decode(bar.birth_index, 1);
        int u = edge[0], v = edge[1];
        cycle.edges.push_back({u, v});

        // earlier edges close the ring while leaving the birth edge last in the filtration
        parent[u] = u;
        queue.push_back(u);
        for (int i = 0; parent[v] == -1; i++)
        {
            int current = queue[i];
            source.visitNeighbours(current, [&](int next, double value)
                                   {
                                       if (parent[next] != -1 || value > bar.birth)
                                       {
                                           return true;
                                       }
                                       if (value == bar.birth &&
                                           min(current, next) + table.getCoefficient(max(current, next), 2) >= bar.birth_index)
                                       {
                                           return true;
                                       }

                                       parent[next] = current;
                                       queue.push_back(next);
                                       return next != v;
                                   });
        }

        while (v != u)
        {
            int next = parent[v];
            cycle.edges.push_back({min(v, next), max(v, next)});
            v = next;
        }
        for (int vertex : queue)
        {
            parent[vertex] = -1;
        }
        queue.clear();
    }

    static void rootForest(int n, const vector<H0Merge> &merges, vector<int> &parent, vector<int> &depth)
    {
        vector<vector<int>> neighbours(n);
        for (const H0Merge &merge : merges)
        {
            neighbours[merge.edge.u].push_back(merge.edge.v);
            neighbours[merge.edge.v].push_back(merge.edge.u);
        }

        parent.assign(n, -1);
        depth.resize(n);
        vector<int> queue;
        for (int root = 0; root < n; root++)
        {
            if (parent[root] != -1)
            {
                continue;
            }

            parent[root] = root;
            queue.assign(1, root);
            for (int i = 0; i < static_cast<int>(queue.size()); i++)
            {
                int u = queue[i];
                for (int v : neighbours[u])
                {
                    if (v != parent[u])
                    {
                        parent[v] = u;
                        depth[v] = depth[u] + 1;
                        queue.push_back(v);
                    }
                }
            }
        }
    }

    static void saveRecord(vector<int> &record, vector<int> &records)
    {
        // two copies of the same simplex add to zero
        sort(record.begin(), record.end());
        auto first = record.begin();
        while (first != record.end())
        {
            auto end = upper_bound(first, record.end(), *first);
            if ((end - first) % 2 != 0)
            {
                records.push_back(*first);
            }
            first = end;
        }
    }

    // idea from: de Silva, Morozov and Vejdemo-Johansson (2011), dualities in persistent (co)homology
    // idea from: Bauer (2021), implicit coboundary reduction
    template <class F>
    static PivotMap<int> reduceDimension(const F &source, const BinomialTable &table,
                                         const vector<Entry> &columns, int dim, vector<Interval> &intervals)
    {
        PivotMap<int> pivotOwner;
        // apparent facets added to some column, referred to by negative records; one id per facet so
        // that two additions of it cancel in saveRecord
        vector<Entry> apparent;
        PivotMap<int> apparentId;
        vector<int> facet;
        if (columns.size() > static_cast<size_t>(numeric_limits<int>::max()))
        {
            throw length_error("too many columns in one dimension");
        }

        vector<int> records;
        vector<size_t> offsets{0};
        vector<int> record;
        vector<Entry> scanned;
        vector<int64_t> prefix, suffix;

        for (int i = static_cast<int>(columns.size()) - 1; i >= 0; i--)
        {
            const Entry &birth = columns[i];
            auto vertices = table.decode(birth.second, dim);
            Entry earliest(numeric_limits<double>::infinity(), -1);
            bool stopped = false;
            if constexpr (is_same_v<F, SparseGraph>)
            {
                scanned.clear();
            }

            // idea from: Bauer, Ripser (2021), emergent pairs
            getCofaces(source, table, vertices, birth.first, prefix, suffix, [&](const Entry &coface, int, int)
                       {
                           if (earliest.second == -1 || coface < earliest)
                           {
                               earliest = coface;
                           }
                           if constexpr (is_same_v<F, SparseGraph>)
                           {
                               // reuse the intersection when this column needs a heap
                               scanned.push_back(coface);
                           }

                           // coface indices grow with the added vertex
                           stopped = coface.first == birth.first;
                           return !stopped;
                       });
            // an apparent death is owned by its facet, so it cannot pair with this column
            auto isApparent = [&](const Entry &death)
            {
                return dim > 1 && getApparentFacet(source, table, table.decode(death.second, dim + 1),
                                                   death.first, facet, prefix, suffix) != -1;
            };
            // in dimension one nothing is apparent, so one insertion both tests and claims the pivot
            int owner = offsets.size() - 1;
            if (earliest.second != -1 && earliest.first == birth.first &&
                (dim == 1 ? pivotOwner.emplace(earliest.second, owner).second
                          : !pivotOwner.contains(earliest.second) && !isApparent(earliest) &&
                                pivotOwner.emplace(earliest.second, owner).second))
            {
                records.push_back(i);
                offsets.push_back(records.size());
                continue;
            }

            Heap column;
            auto add = [&](const vector<int> &face, double value)
            {
                getCofaces(source, table, face, value, prefix, suffix, [&](const Entry &coface, int, int)
                           {
                               column.push(coface);
                               return true;
                           });
            };

            record.assign(1, i);
            // an early stop leaves the scan incomplete
            if (is_same_v<F, SparseGraph> && !stopped)
            {
                for (const Entry &coface : scanned)
                {
                    column.push(coface);
                }
            }
            else
            {
                add(vertices, birth.first);
            }
            while (true)
            {
                auto [value, pivot] = getPivot(column);
                if (pivot == -1)
                {
                    intervals.emplace_back(dim, birth.first, numeric_limits<double>::infinity(),
                                           -1, -1, birth.second, -1);
                    break;
                }

                const int *owner = pivotOwner.find(pivot);
                if (!owner)
                {
                    int64_t paired = dim > 1 ? getApparentFacet(source, table, table.decode(pivot, dim + 1), value,
                                                                facet, prefix, suffix)
                                             : -1;
                    if (paired != -1)
                    {
                        if (apparent.size() == static_cast<size_t>(numeric_limits<int>::max()))
                        {
                            throw length_error("too many apparent pairs in one dimension");
                        }
                        auto [id, added] = apparentId.emplace(paired, static_cast<int>(apparent.size()));
                        if (added)
                        {
                            apparent.emplace_back(value, paired);
                        }
                        // the apparent facet has the pivot's value and its column is its coboundary
                        add(table.decode(paired, dim), value);
                        record.push_back(-1 - *id);
                        continue;
                    }
                }
                if (!owner)
                {
                    pivotOwner.emplace(pivot, offsets.size() - 1);
                    if (value > birth.first)
                    {
                        intervals.emplace_back(dim, birth.first, value, -1, -1, birth.second, pivot);
                    }

                    saveRecord(record, records);
                    offsets.push_back(records.size());
                    break;
                }

                int j = *owner;
                for (size_t k = offsets[j]; k < offsets[j + 1]; k++)
                {
                    int simplex = records[k];
                    const Entry &entry = simplex < 0 ? apparent[-1 - simplex] : columns[simplex];
                    add(table.decode(entry.second, dim), entry.first);
                    record.push_back(records[k]);
                }
            }
        }

        return pivotOwner;
    }
};

#ifndef HOMOLOGY_NO_MAIN

struct CommandLine
{
    Options options;
    string format = "points";
    bool boundary = false;
    optional<string> weights_file;
};

static CommandLine parseOptions(int argc, char **argv)
{
    if (argc < 2)
    {
        throw invalid_argument("missing input file");
    }

    CommandLine command;
    Options &options = command.options;
    for (int i = 2; i < argc; i++)
    {
        string arg = argv[i];
        if (arg == "--cycles")
        {
            options.want_cycles = true;
            continue;
        }

        if (++i == argc)
        {
            throw invalid_argument("missing option value");
        }

        string value = argv[i];
        size_t end = 0;

        if (arg == "--format" && (value == "points" || value == "distance" || value == "binary" ||
                                    value == "edges"))
        {
            command.format = value;
        }
        else if (arg == "--engine" && (value == "cohomology" || value == "boundary"))
        {
            command.boundary = value == "boundary";
        }
        else if (arg == "--weights")
        {
            command.weights_file = value;
        }
        else if (arg == "--maxdim")
        {
            options.max_dim = stoi(value, &end);
            if (end != value.size() || options.max_dim < 0 || options.max_dim == numeric_limits<int>::max())
            {
                throw invalid_argument("invalid maxdim");
            }
        }
        else if (arg == "--short-rings")
        {
            options.short_rings = stoi(value, &end);
            if (end != value.size() || options.short_rings < 0)
            {
                throw invalid_argument("invalid short-rings");
            }
        }
        else if (arg == "--threshold")
        {
            double threshold = stod(value, &end);
            if (end != value.size() || isnan(threshold) || threshold < 0)
            {
                throw invalid_argument("invalid threshold");
            }
            options.threshold = threshold;
        }
        else if (arg == "--memory")
        {
            // in mebibytes, digits only: stoull would skip a leading space and wrap a minus sign
            unsigned long long mebibytes = 0;
            auto [last, error] = from_chars(value.data(), value.data() + value.size(), mebibytes);
            if (error != errc() || last != value.data() + value.size() || mebibytes == 0 ||
                mebibytes > (numeric_limits<size_t>::max() >> 20))
            {
                throw invalid_argument("invalid memory");
            }
            options.memory_budget = static_cast<size_t>(mebibytes) << 20;
        }
        else
        {
            throw invalid_argument("invalid option");
        }
    }
    if (command.weights_file && command.format == "edges")
    {
        throw invalid_argument("--weights requires points or distance format");
    }
    return command;
}

static ofstream openOutput(const char *name, ios::openmode mode = ios::out)
{
    ofstream file;
    file.exceptions(ios::failbit | ios::badbit);
    file.open(name, mode);
    return file;
}

static void printTimings(initializer_list<pair<const char *, double>> stages, ios::openmode mode = ios::out)
{
    auto file = openOutput("timings", mode);
    for (ostream *out : {&cout, static_cast<ostream *>(&file)})
    {
        for (auto [stage, time] : stages)
        {
            *out << stage << " took " << time << " ms\n";
        }
    }
    file.close();
}

static void printResults(const vector<Interval> &intervals, const vector<Cycle> &cycles,
                         const Options &options, double threshold)
{
    auto all = openOutput("all_intervals");
    Persistence::printIntervals(intervals, all);
    all.close();
    auto useful = openOutput("useful_intervals");
    Persistence::printIntervals(intervals, useful, true);
    useful.close();
    auto betti = openOutput("betti_numbers");
    Persistence::printBettiNumbers(intervals, options.max_dim, threshold, betti);
    betti.close();
    if (options.want_cycles)
    {
        auto file = openOutput("cycles");
        Persistence::printCycles(cycles, file);
        file.close();
    }
}

int main(int argc, char **argv)
{
    try
    {
        auto [options, format, boundary, weightsFile] = parseOptions(argc, argv);
        double threshold;
        double loadTime = 0.0;
        double filtrationTime = 0.0;
        double boundaryTime = 0.0;
        SparseTimings timings;
        vector<Cycle> cycles;
        vector<Interval> intervals;
        vector<Simplex> filtration;
        BinomialTable table;

        auto loading = Clock::now();
        ifstream input(argv[1], format == "binary" ? ios::in | ios::binary : ios::in);
        if (!input)
        {
            throw runtime_error("file could not be opened");
        }
        input.exceptions(ios::badbit);
        Clock::time_point start;

        if (format == "edges")
        {
            int numberOfVertices;
            auto edges = Input::loadEdges(input, numberOfVertices);
            start = Clock::now();
            if (boundary)
            {
                filtration = vietorisRips::filter(numberOfVertices, std::move(edges), options, threshold, &table);
            }
            else
            {
                loadTime = Milliseconds(start - loading).count();
                intervals = Coboundary::reduction(numberOfVertices, std::move(edges), options, threshold,
                                                  filtrationTime, &timings, &cycles);
            }
        }
        else if (format == "points" && !weightsFile && !boundary && options.max_dim >= 1)
        {
            auto points = Input::loadFromFile(input);
            start = Clock::now();
            intervals = Coboundary::reduction(points, options, threshold, filtrationTime, &cycles);
        }
        else
        {
            double distanceTime = 0.0;
            auto distances = [&]()
            {
                if (format == "distance" || format == "binary")
                {
                    auto matrix = format == "binary" ? DistanceMatrix::loadFromBinary(input)
                                                     : DistanceMatrix::loadFromFile(input);
                    start = Clock::now();
                    return matrix;
                }

                auto points = Input::loadFromFile(input);
                start = Clock::now();
                auto matrix = DistanceMatrix::fromPoints(points);
                distanceTime = Milliseconds(Clock::now() - start).count();
                return matrix;
            }();

            if (weightsFile)
            {
                ifstream file(*weightsFile);
                if (!file)
                {
                    throw runtime_error("weights file could not be opened");
                }
                file.exceptions(ios::badbit);
                auto weights = Input::loadWeights(file);
                auto weighting = Clock::now();
                distances.applyWeights(weights);
                distanceTime += Milliseconds(Clock::now() - weighting).count();
            }

            if (boundary)
            {
                filtration = vietorisRips::filter(distances, options, threshold, &table);
            }
            else
            {
                intervals = Coboundary::reduction(std::move(distances), options, threshold, filtrationTime, &cycles);
                filtrationTime += distanceTime;
            }
        }

        if (boundary)
        {
            auto filtered = Clock::now();
            auto B = BoundaryMatrix::getBoundaryMatrix(filtration, options.want_cycles, &table);
            auto built = Clock::now();
            intervals = Persistence::reduction(B, filtration, options, cycles);
            filtrationTime = Milliseconds(filtered - start).count();
            boundaryTime = Milliseconds(built - filtered).count();
        }

        double totalTime = Milliseconds(Clock::now() - start).count();
        printTimings({{"Filtration", filtrationTime}, {"Boundary", boundaryTime},
                      {"Reduction", totalTime - filtrationTime - boundaryTime}});
        filtration = vector<Simplex>();
        table = BinomialTable();

        auto writing = Clock::now();
        printResults(intervals, cycles, options, threshold);
        if (!boundary && format == "edges")
        {
            double writeTime = Milliseconds(Clock::now() - writing).count();
            printTimings({{"Load", loadTime}, {"H0", timings.h0}, {"Neighbours", timings.neighbours},
                          {"Dim 1", timings.dim_one}, {"Writing", writeTime}}, ios::app);
        }
    }
    catch (const exception &error)
    {
        cout << error.what() << '\n';
        cout << "Usage: ph_cli <input> [--format points|distance|binary|edges] [--weights FILE] [--maxdim N] [--threshold T] [--engine cohomology|boundary] [--cycles] [--short-rings K] [--memory MiB]\n";
        return 1;
    }

    return 0;
}

#endif
