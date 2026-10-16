// Synthetic, data-free checks for the anisotropic free-line fit.
// Build using the existing ROOT test convention:
//   g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//       tests/efficiencyMTMulti_weightedSpatialFit_test.cc \
//       $(root-config --libs) -o /tmp/s234_spatial_fit_test && /tmp/s234_spatial_fit_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

Candidate triplet()
{
    Candidate candidate;
    candidate.s2Indices = {0};
    candidate.s3Indices = {1};
    candidate.s4Indices = {2};
    return candidate;
}

Hits points(const std::array<Axis, 3>& positions)
{
    Hits hits(3);
    for (std::size_t i = 0; i < hits.size(); ++i) {
        hits[i].sectorType = static_cast<int>(i + 2);
        hits[i].pos = XYZVectorF(positions[i][0], positions[i][1], positions[i][2]);
    }
    return hits;
}

void useAxes(Axis s2, Axis s3, Axis s4)
{
    selectionOptions.s2LongAxis = s2;
    selectionOptions.s3LongAxis = s3;
    selectionOptions.s4LongAxis = s4;
}

void testFitProperties()
{
    useAxes({1,0,0}, {1,0,0}, {1,0,0});
    auto hits = points({Axis{0,0,-300}, Axis{0,0,0}, Axis{0,0,300}});
    auto fit = fitS234WeightedLine(triplet(), hits);
    CHECK(fit.valid && fit.converged);
    CHECK(fit.status == SpatialFitStatus::valid);
    CHECK(fit.chi2 < 1e-10 && fit.ndof == 2.0);
    CHECK(std::fabs(norm3(fit.direction) - 1.0) < 1e-12);
    CHECK(std::fabs(std::fabs(fit.direction[2]) - 1.0) < 1e-7);
    CHECK(fit.projections[0] < fit.projections[1] &&
          fit.projections[1] < fit.projections[2]);

    Matrix3 identity{};
    for (int i = 0; i < 3; ++i) identity[i][i] = 1.0;
    const std::array<Matrix3, 3> unitPrecision{identity, identity, identity};
    const auto forward = profileDirection(fit.direction,
        {Axis{0,0,-300}, Axis{0,0,0}, Axis{0,0,300}},
        unitPrecision);
    const auto reverse = profileDirection(scale3(fit.direction, -1.0),
        {Axis{0,0,-300}, Axis{0,0,0}, Axis{0,0,300}},
        unitPrecision);
    CHECK(forward.valid && reverse.valid);
    CHECK(std::fabs(forward.objective - reverse.objective) < 1e-12);
    for (std::size_t i = 0; i < 3; ++i)
        CHECK(std::fabs(forward.projections[i] + reverse.projections[i]) < 1e-9);

    hits = points({Axis{0,0,-300}, Axis{80,0,0}, Axis{0,0,300}});
    const auto poorlyMeasured = fitS234WeightedLine(triplet(), hits);
    hits = points({Axis{0,0,-300}, Axis{0,80,0}, Axis{0,0,300}});
    const auto wellMeasured = fitS234WeightedLine(triplet(), hits);
    CHECK(poorlyMeasured.valid && wellMeasured.valid);
    CHECK(poorlyMeasured.chi2 < wellMeasured.chi2);

    // In the isotropic limit, the weighted objective is the ordinary
    // orthogonal least-squares sum of squared distances.
    hits = points({Axis{0,0,0}, Axis{80,40,150}, Axis{250,-5,330}});
    const auto& candidate = triplet();
    const double distance = s234ResidualMM(candidate, hits);
    const double qMM2 = s234LineFitQMM2(candidate, hits, distance);
    const std::array<Axis, 3> p{
        Axis{0,0,0}, Axis{80,40,150}, Axis{250,-5,330}};
    const auto minimum = minimizeDirectionChart({1,0,0}, p, unitPrecision);
    CHECK(minimum.converged);
    const Axis seed{1,0,0};
    const Axis e1{0,-1,0};
    const Axis e2{0,0,-1};
    const Axis isotropicDirection = add3(seed, add3(scale3(e1, minimum.x),
                                                    scale3(e2, minimum.y)));
    const auto isotropic = profileDirection(isotropicDirection, p, unitPrecision);
    CHECK(isotropic.valid);
    CHECK(std::fabs(isotropic.objective - qMM2) < 1e-7);

    useAxes({1,0,0}, {0,1,0}, {1,0,0});
    hits = points({Axis{-20,10,-300}, Axis{45,60,5}, Axis{270,-15,340}});
    const auto original = fitS234WeightedLine(candidate, hits);
    const double angle = 0.63, c = std::cos(angle), s = std::sin(angle);
    const auto rotate = [&](const Axis& p0) {
        return Axis{c*p0[0]-s*p0[1], s*p0[0]+c*p0[1], p0[2]};
    };
    std::array<Axis, 3> rotatedPoints{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& p0 = hits[i].pos;
        rotatedPoints[i] = rotate({p0.x(), p0.y(), p0.z()});
    }
    useAxes(rotate({1,0,0}), rotate({0,1,0}), rotate({1,0,0}));
    const auto rotated = fitS234WeightedLine(candidate, points(rotatedPoints));
    CHECK(original.valid && rotated.valid);
    CHECK(std::fabs(original.chi2 - rotated.chi2) < 1e-5);
    const Axis shift{1.2e4, -3.4e4, 5.6e4};
    for (auto& p0 : rotatedPoints) p0 = add3(p0, shift);
    const auto translated = fitS234WeightedLine(candidate, points(rotatedPoints));
    CHECK(translated.valid);
    CHECK(std::fabs(rotated.chi2 - translated.chi2) < 1e-4);
}

void testInvalidInputsAndCLI()
{
    Matrix3 precision{};
    CHECK(!buildInverseCovariance({0,0,0}, precision));
    CHECK(!buildInverseCovariance(
        {std::numeric_limits<double>::quiet_NaN(), 0, 1}, precision));

    selectionOptions = SelectionOptions{};
    auto hits = points({Axis{0,0,0}, Axis{0,0,100}, Axis{0,0,200}});
    CHECK(fitS234WeightedLine(triplet(), hits).status ==
          SpatialFitStatus::notConfigured);
    useAxes({1,0,0}, {1,0,0}, {1,0,0});
    hits[1].pos = XYZVectorF(std::numeric_limits<float>::quiet_NaN(), 0, 100);
    auto invalid = fitS234WeightedLine(triplet(), hits);
    CHECK(!invalid.valid && invalid.status == SpatialFitStatus::invalidCoordinates);
    CHECK(std::isnan(invalid.chi2) && std::isnan(invalid.ndof) &&
          std::isnan(invalid.chi2NDoF));

    hits = points({Axis{0,0,0}, Axis{0,0,100}, Axis{0,0,0}});
    invalid = fitS234WeightedLine(triplet(), hits);
    CHECK(!invalid.valid && invalid.status == SpatialFitStatus::degenerate);
    CHECK(std::isnan(invalid.chi2));

    selectionOptions = SelectionOptions{};
    char program[] = "fit-test";
    char distance[] = "--distance-mm";
    char hundred[] = "100";
    char axes2[] = "--s2-long-axis";
    char axes3[] = "--s3-long-axis";
    char axes4[] = "--s4-long-axis";
    char x[] = "x";
    char y[] = "y";
    char* validArgs[]{program, distance, hundred, axes2, x, axes3, y, axes4, x};
    CHECK(parseArguments(9, validArgs));
    CHECK(selectionOptions.distanceMM && *selectionOptions.distanceMM == 100.0);
    CandidateDiagnostic record;
    record.quality = CandidateQuality::valid;
    record.residualMM = 100.0;
    CHECK(passesCommandLineSelection(record));
    selectionOptions.distanceMM = 99.0;
    CHECK(!passesCommandLineSelection(record));

    selectionOptions = SelectionOptions{};
    CHECK(passesCommandLineSelection(record));
    selectionOptions.freeRMS = 7.5;
    record.time.valid = true;
    record.time.fixedSpeedValid = true;
    record.time.rms = 7.5;
    record.time.fixedSpeedBestRMS = 9.5;
    record.time.deltaRMS = 2.0;
    CHECK(passesCommandLineSelection(record));
    selectionOptions.deltaRMS = 1.99;
    CHECK(!passesCommandLineSelection(record));
    selectionOptions = SelectionOptions{};
    record.time.valid = false;
    CHECK(passesCommandLineSelection(record));
    selectionOptions.freeRMS = 1.0;
    CHECK(!passesCommandLineSelection(record));
    selectionOptions.deltaRMS = 1.0;
    record.time.valid = true;
    record.time.fixedSpeedValid = true;
    record.time.rms = 0;
    record.time.fixedSpeedBestRMS = 1;
    record.time.deltaRMS = -1e-10;
    CHECK(passesCommandLineSelection(record));
    record.time.deltaRMS = -1e-3;
    bool negativeDeltaRejected = false;
    try { passesCommandLineSelection(record); }
    catch (const std::runtime_error&) { negativeDeltaRejected = true; }
    CHECK(negativeDeltaRejected);

    char duplicateArgs[]{program, distance, hundred, distance, hundred};
    bool duplicateRejected = false;
    try { parseArguments(5, duplicateArgs); }
    catch (const std::invalid_argument&) { duplicateRejected = true; }
    CHECK(duplicateRejected);
    char partialArgs[]{program, "--spatial-chi2-ndof", hundred};
    bool fitCutRejected = false;
    try { parseArguments(3, partialArgs); }
    catch (const std::invalid_argument&) { fitCutRejected = true; }
    CHECK(fitCutRejected);
}

void testEfficiency8PELabels()
{
    Counts passes{};
    ResponseSeries series{"nominal", MIN_LAYERS, -1, 0, &passes, "sample"};
    CHECK(efficiency8PELabel(series, 0).find("NA") != std::string::npos);
    CHECK(efficiency8PELabel(series, 10).find("0.0%") != std::string::npos);
    passes[0] = 10;
    const auto label = efficiency8PELabel(series, 10);
    CHECK(label.find("100.0%") != std::string::npos);
    CHECK(label.find("CP68 [") != std::string::npos);
}
} // namespace

int main()
{
    testFitProperties();
    testInvalidInputsAndCLI();
    testEfficiency8PELabels();
    if (failures) return 1;
    std::cout << "All S234 weighted spatial-fit checks passed\n";
}
