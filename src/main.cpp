// the command line program ph_cli
#include "engine.hpp"

#include <exception>
#include <fstream>
#include <initializer_list>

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
