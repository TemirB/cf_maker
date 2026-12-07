#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH3D.h>
#include <TList.h>
#include <TMemFile.h>
#include <TMultiGraph.h>
#include <TPaveText.h>
#include <TROOT.h>
#include <TText.h>

#include "analysis/dependency.h"
#include "analysis/graphs.h"
#include "draw/draw.h"
#include "io/input.h"

namespace
{
void require(bool condition, const std::string& message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

Config make_config()
{
    Config cfg;
    cfg.input.type = "kt";
    cfg.output.dir = "graphs_test_output";
    cfg.general.images.need = false;
    cfg.selection.charges = {0};
    cfg.selection.centralities = {0};
    cfg.binning.count = 7;
    cfg.binning.values = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
    cfg.binning.names = {"0", "1", "2", "3", "4", "5", "6"};
    cfg.fit_results = FitGrid(1, std::vector<std::vector<FitResult>>(1, std::vector<FitResult>(7)));

    FitResult successful;
    successful.ok = true;
    successful.status = 0;
    successful.cov_status = 3;
    successful.attempts = 1;
    // These values deliberately fall outside the removed radius/lambda heuristic.
    successful.r = {12.0, 0.5, 6.0, 0.0, 0.0, 0.0};
    successful.e_r.fill(0.1);
    successful.lambda = 1.0;
    successful.e_lambda = 0.01;
    successful.chi2 = 4.0;
    successful.ndf = 2;
    successful.p_value = 0.2;
    auto& fits = cfg.fit_results[0][0];
    fits[1] = successful;
    fits[2] = successful;
    fits[2].ok = false;
    fits[2].status = 4;
    fits[3] = successful;
    fits[3].e_r[4] = std::numeric_limits<double>::infinity();
    fits[4] = successful;
    fits[4].at_limit = true;
    fits[5] = successful;
    fits[5].ndf = 0;
    fits[6] = successful;
    fits[6].r[0] = 13.0;
    fits[6].chi2 = 8.0;
    fits[6].p_value = 0.4;
    return cfg;
}

void check_two_points(const TGraphErrors& graph, double first_y, double second_y)
{
    require(graph.GetN() == 2, "Unavailable fits were retained or valid fits were rejected");
    double x = 0.0;
    double y = 0.0;
    graph.GetPoint(0, x, y);
    require(x == 1.5 && std::abs(y - first_y) < 1e-12, "Wrong first point or placeholder point");
    graph.GetPoint(1, x, y);
    require(x == 6.5 && std::abs(y - second_y) < 1e-12, "Wrong second point or placeholder point");
}

TMultiGraph& read_multigraph(TMemFile& file, const char* name)
{
    auto* canvas = dynamic_cast<TCanvas*>(file.Get(name));
    require(canvas != nullptr, std::string("Missing dependency canvas: ") + name);
    for (TObject* object : *canvas->GetListOfPrimitives()) {
        if (auto* graph = dynamic_cast<TMultiGraph*>(object)) {
            return *graph;
        }
    }
    throw std::runtime_error("Dependency canvas does not contain a multigraph");
}

void check_empty_canvas(TMemFile& file, const char* name)
{
    auto* canvas = dynamic_cast<TCanvas*>(file.Get(name));
    require(canvas != nullptr, std::string("Missing empty dependency canvas: ") + name);
    bool message_found = false;
    for (TObject* object : *canvas->GetListOfPrimitives()) {
        if (auto* graph = dynamic_cast<TMultiGraph*>(object)) {
            for (TObject* component : *graph->GetListOfGraphs()) {
                const auto* points = dynamic_cast<TGraph*>(component);
                require(!points || points->GetN() == 0, "Empty canvas contains physical points");
            }
        }
        const auto* message = dynamic_cast<TPaveText*>(object);
        if (!message) {
            continue;
        }
        for (TObject* line : *message->GetListOfLines()) {
            const auto* text = dynamic_cast<TText*>(line);
            message_found |= text && std::string(text->GetTitle()) == "No usable fits";
        }
    }
    require(message_found, "Empty graph has no unavailable-fit annotation");
}

void check_axis_ranges()
{
    TMemFile output("axis_ranges.root", "RECREATE");
    TMultiGraph radii;
    auto* first = new TGraphErrors();
    first->SetPoint(0, 0.2, 12.);
    first->SetPointError(0, 0., 0.3);
    auto* second = new TGraphErrors();
    second->SetPoint(0, 0.5, 16.);
    second->SetPointError(0, 0., 2.);
    radii.Add(first, "LP");
    radii.Add(second, "LP");
    write_mg_with_legend(&output, &radii, "radii_auto", "k_{T} (GeV/c)", "R (fm)", {},
                         draw::GraphKind::Radii, 0.15, 0.6);
    auto& saved = read_multigraph(output, "radii_auto");
    require(saved.GetHistogram()->GetMinimum() < 11.7 && saved.GetHistogram()->GetMaximum() > 18.,
            "Radius range did not include every centrality and its error bars");
    require(std::abs(saved.GetXaxis()->GetXmin() - 0.15) < 1e-6 &&
                std::abs(saved.GetXaxis()->GetXmax() - 0.6) < 1e-6,
            "Graph X range does not cover the configured bins");
    require(first->GetPointY(0) == 12. && second->GetPointY(0) == 16.,
            "Axis formatting changed physical graph values");

    TMultiGraph lambda;
    auto* amplitudes = new TGraphErrors();
    amplitudes->SetPoint(0, 0.2, 0.65);
    amplitudes->SetPointError(0, 0., 0.01);
    amplitudes->SetPoint(1, 0.5, 0.67);
    amplitudes->SetPointError(1, 0., 0.01);
    lambda.Add(amplitudes, "LP");
    write_mg_with_legend(&output, &lambda, "lambda_auto", "k_{T} (GeV/c)", "#lambda", {},
                         draw::GraphKind::Lambda, 0.15, 0.6);
    auto& saved_lambda = read_multigraph(output, "lambda_auto");
    require(saved_lambda.GetHistogram()->GetMinimum() < 0.64 &&
                saved_lambda.GetHistogram()->GetMaximum() > 0.68,
            "Lambda below the former hardcoded 0.7 boundary was clipped");

    TMultiGraph chi2;
    auto* values = new TGraphErrors();
    values->SetPoint(0, 0.2, 1.);
    values->SetPoint(1, 0.5, 100.);
    chi2.Add(values, "LP");
    write_mg_with_legend(&output, &chi2, "chi2_auto", "k_{T} (GeV/c)", "#chi^{2}/ndf", {},
                         draw::GraphKind::chi2_ndf, 0.15, 0.6);
    auto* log_canvas = dynamic_cast<TCanvas*>(output.Get("chi2_auto"));
    auto& saved_chi2 = read_multigraph(output, "chi2_auto");
    require(log_canvas && log_canvas->GetLogy() && saved_chi2.GetHistogram()->GetMinimum() > 0. &&
                saved_chi2.GetHistogram()->GetMinimum() < 1. &&
                saved_chi2.GetHistogram()->GetMaximum() > 100.,
            "Positive chi-square data produced an invalid or clipped logarithmic range");

    values->Set(1);
    write_mg_with_legend(&output, &chi2, "chi2_single", "k_{T} (GeV/c)", "#chi^{2}/ndf", {},
                         draw::GraphKind::chi2_ndf, 0.15, 0.6);
    auto& single = read_multigraph(output, "chi2_single");
    require(
        single.GetHistogram()->GetMinimum() > 0. && single.GetHistogram()->GetMinimum() < 1. &&
            single.GetHistogram()->GetMaximum() > 1. && single.GetXaxis()->GetXmin() >= 0.,
        "A singleton chi-square value produced zero/negative bounds or a fictitious negative kT");

    values->SetPoint(0, 0.2, 0.);
    write_mg_with_legend(&output, &chi2, "chi2_zero", "k_{T} (GeV/c)", "#chi^{2}/ndf", {},
                         draw::GraphKind::chi2_ndf, 0.15, 0.6);
    auto* zero_canvas = dynamic_cast<TCanvas*>(output.Get("chi2_zero"));
    require(zero_canvas && !zero_canvas->GetLogy(),
            "A valid zero chi-square was hidden on an impossible logarithmic axis");

    values->SetPoint(0, 0.2, 0.99);
    values->SetPoint(1, 0.5, 1.01);
    write_mg_with_legend(&output, &chi2, "chi2_near_unity", "k_{T} (GeV/c)", "#chi^{2}/ndf", {},
                         draw::GraphKind::chi2_ndf, 0.15, 0.6);
    auto* near_unity = dynamic_cast<TCanvas*>(output.Get("chi2_near_unity"));
    require(near_unity && !near_unity->GetLogy(),
            "A narrow chi-square range became unreadable around a single logarithmic tick");
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    check_axis_ranges();
    Config cfg = make_config();
    for (int bin = 0; bin < cfg.binning.count; ++bin) {
        require(is_usable_fit(cfg.fit_results[0][0][bin]) == (bin == 1 || bin == 6),
                "Unexpected fit eligibility policy");
    }
    TMemFile cf_file("graphs_cf.root", "RECREATE");
    for (int bin = 0; bin < cfg.binning.count; ++bin) {
        TH3D cf(get_cf_name(0, 0, "kt", cfg.binning.names[bin]).c_str(), "", 1, -0.01, 0.01, 1,
                -0.01, 0.01, 1, -0.01, 0.01);
        cf.SetBinContent(1, 1, 1, 2.0);
        cf.Write();
    }
    {
        std::unique_ptr<TGraphErrors> chi2(build_chi2_ndf_graph(cfg, 0, 0));
        std::unique_ptr<TGraphErrors> pvalue(build_pvalue_graph(cfg, 0, 0));
        std::unique_ptr<TGraphErrors> ratio(build_fit_over_cf_graph(cfg, &cf_file, 0, 0));
        check_two_points(*chi2, 2.0, 4.0);
        check_two_points(*pvalue, 0.2, 0.4);
        check_two_points(*ratio, 1.0, 1.0);
    }
    {
        TMemFile output("graphs_output.root", "RECREATE");
        Config comparison_cfg = cfg;
        for (int bin = 1; bin <= 5; ++bin) {
            comparison_cfg.fit_results[0][0][bin].chi2_comparison =
                Chi2Comparison{4.0 * bin, 2, 4.0, 2};
        }
        comparison_cfg.fit_results[0][0][6].chi2_comparison = Chi2Comparison{0, 2, 0, 2};
        std::unique_ptr<TGraphErrors> comparison(
            build_chi2_root_over_manual_graph(comparison_cfg, 0, 0));
        require(comparison->GetN() == 5,
                "Diagnostic comparison dropped failed/boundary fits or plotted undefined 0/0");
        for (int point = 0; point < comparison->GetN(); ++point) {
            double x{}, y{};
            comparison->GetPoint(point, x, y);
            require(x == point + 1.5 && y == point + 1,
                    "Chi-square diagnostic did not use independently saved values");
        }
        make_dependency(comparison_cfg, &cf_file, &output);
        auto& radii = read_multigraph(output, "mg_R_out_pos");
        auto* graph = dynamic_cast<TGraphErrors*>(radii.GetListOfGraphs()->At(0));
        require(graph != nullptr, "Missing radius graph");
        check_two_points(*graph, 12.0, 13.0);
        auto& lambda = read_multigraph(output, "mg_L_pos");
        graph = dynamic_cast<TGraphErrors*>(lambda.GetListOfGraphs()->At(0));
        require(graph != nullptr, "Missing lambda graph");
        check_two_points(*graph, 1.0, 1.0);
        auto& comparison_plot = read_multigraph(output, "mg_chi2_root_over_manual_pos");
        graph = dynamic_cast<TGraphErrors*>(comparison_plot.GetListOfGraphs()->At(0));
        require(graph && graph->GetN() == 5, "Missing native ROOT/manual diagnostic graph");
        require(cfg.fit_results[0][0][4].at_limit, "Boundary fit metadata was discarded");
        require(!cfg.fit_results[0][0][2].ok, "Failure metadata was discarded");
    }
    for (FitResult& result : cfg.fit_results[0][0]) {
        result.ok = false;
    }
    {
        std::unique_ptr<TGraphErrors> chi2(build_chi2_ndf_graph(cfg, 0, 0));
        std::unique_ptr<TGraphErrors> comparison(build_chi2_root_over_manual_graph(cfg, 0, 0));
        std::unique_ptr<TGraphErrors> pvalue(build_pvalue_graph(cfg, 0, 0));
        std::unique_ptr<TGraphErrors> ratio(build_fit_over_cf_graph(cfg, &cf_file, 0, 0));
        require(chi2->GetN() == 0 && pvalue->GetN() == 0 && ratio->GetN() == 0 &&
                    comparison->GetN() == 0,
                "Entirely unavailable data produced graph points");
        TMemFile output("graphs_empty_output.root", "RECREATE");
        make_dependency(cfg, &cf_file, &output);
        check_empty_canvas(output, "mg_R_out_pos");
        check_empty_canvas(output, "mg_L_pos");
        check_empty_canvas(output, "mg_chi2_ndf_pos");
        check_empty_canvas(output, "mg_FitOverCF_pos");
    }
    std::filesystem::remove_all(cfg.output.dir);
    std::cout << "All graph tests passed\n";
}
