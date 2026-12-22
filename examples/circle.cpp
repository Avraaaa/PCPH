// the barcode of points on a circle: one long bar in degree 1
#include <cmath>
#include <iostream>
#include <numbers>

#include "pcph/pcph.hpp"

int main()
{
    std::vector<std::vector<double>> points;
    for (int i = 0; i < 40; i++)
    {
        double angle = 2 * std::numbers::pi * i / 40;
        points.push_back({std::cos(angle), std::sin(angle)});
    }

    pcph::Options options;
    options.max_dim = 1;
    for (const pcph::Interval &interval : pcph::fromPoints(points, options))
    {
        if (interval.dimension == 1)
        {
            std::cout << "H" << interval.dimension << " [" << interval.birth << ", " << interval.death << ")\n";
        }
    }
    return 0;
}
