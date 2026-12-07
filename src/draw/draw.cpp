#include "draw/draw.h"
#include "io/output.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include <TAxis.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>
#include <TList.h>
#include <TMultiGraph.h>
#include <TPad.h>
#include <TPaveText.h>

namespace
{

inline constexpr std::array<Color_t, 4> kCentralityColors = {kRed, kBlue, kMagenta, kGreen};
inline constexpr std::array<Style_t, 4> kCentralityMarkers = {20, 21, 22, 23};

} // namespace

bool set_range_with_errors(TMultiGraph* mg, double pad_fraction, bool logarithmic)
{
    if (!mg) {
        return false;
    }

    const TList* list = mg->GetListOfGraphs();
    if (!list || list->GetSize() == 0) {
        return false;
    }

    double xmin = std::numeric_limits<double>::infinity();
    double xmax = -std::numeric_limits<double>::infinity();
    double ymin = std::numeric_limits<double>::infinity();
    double ymax = -std::numeric_limits<double>::infinity();

    for (TObject* obj : *list) {
        auto* graph = dynamic_cast<TGraphErrors*>(obj);
        if (!graph) {
            continue;
        }

        const int n = graph->GetN();
        for (int i = 0; i < n; ++i) {
            double x, y;
            graph->GetPoint(i, x, y);
            const double ex =
                std::isfinite(graph->GetErrorX(i)) ? std::abs(graph->GetErrorX(i)) : 0.;
            const double ey =
                std::isfinite(graph->GetErrorY(i)) ? std::abs(graph->GetErrorY(i)) : 0.;

            if (!std::isfinite(x) || !std::isfinite(y)) {
                continue;
            }

            xmin = std::min(xmin, x - ex);
            xmax = std::max(xmax, x + ex);
            ymin = std::min(ymin, y - ey);
            ymax = std::max(ymax, y + ey);
        }
    }

    if (!std::isfinite(xmin) || !std::isfinite(xmax) || !std::isfinite(ymin) ||
        !std::isfinite(ymax)) {
        return false;
    }

    const double dx = (xmax - xmin);
    const double dy = (ymax - ymin);
    const double padx = dx > 0 ? dx * pad_fraction : std::max(std::abs(xmin) * pad_fraction, 0.01);

    xmin -= padx;
    xmax += padx;
    const bool log_y = logarithmic && ymin > 0 && std::log(ymax) - std::log(ymin) >= std::log(10.);
    if (log_y) {
        const double log_span = std::log(ymax) - std::log(ymin);
        const double padding = log_span > 0 ? log_span * pad_fraction : std::log(1.1);
        ymin = std::max(std::numeric_limits<double>::min(), std::exp(std::log(ymin) - padding));
        ymax = std::min(std::numeric_limits<double>::max(), std::exp(std::log(ymax) + padding));
    } else {
        const double pady =
            dy > 0 ? dy * pad_fraction : std::max(std::abs(ymin) * pad_fraction, 0.01);
        ymin -= pady;
        ymax += pady;
    }

    mg->GetXaxis()->SetLimits(xmin, xmax);
    mg->GetYaxis()->UnZoom();
    mg->SetMinimum(ymin);
    mg->SetMaximum(ymax);
    return log_y;
}

bool draw_mg_or_report(TMultiGraph* mg, const char* option, const char* empty_message)
{
    if (mg && mg->GetListOfGraphs()) {
        for (TObject* object : *mg->GetListOfGraphs()) {
            const auto* graph = dynamic_cast<TGraph*>(object);
            if (graph && graph->GetN() > 0) {
                mg->Draw(option);
                return true;
            }
        }
    }
    TPaveText message(0.15, 0.42, 0.85, 0.6, "NDC");
    message.SetBorderSize(0);
    message.SetFillStyle(0);
    message.AddText(empty_message);
    message.DrawClone();
    return false;
}

void write_mg_with_legend(TFile* file, TMultiGraph* mg, const char* canvasName, const char* xTitle,
                          const char* yTitle,
                          const std::vector<std::pair<TObject*, std::string>>& legendEntries,
                          draw::GraphKind kind, double x_min, double x_max)
{
    file->cd();

    TCanvas c(canvasName, canvasName, 1000, 800);
    fix_margin(&c, 0);
    c.SetLogy(set_range_with_errors(mg, 0.1, kind == draw::GraphKind::chi2_ndf) ? 1 : 0);
    const char* empty_message = kind == draw::GraphKind::Chi2RootOverManual
                                    ? "No comparable ROOT/manual chi-square values"
                                    : "No usable fits";
    if (!draw_mg_or_report(mg, "A", empty_message)) {
        write_output_object(*file, c, canvasName);
        return;
    }
    mg->GetXaxis()->SetTitle(xTitle);
    mg->GetYaxis()->SetTitle(yTitle);
    if (std::isfinite(x_min) && std::isfinite(x_max) && x_min < x_max) {
        mg->GetXaxis()->SetLimits(x_min, x_max);
    }
    for (auto* axis : {mg->GetXaxis(), mg->GetYaxis()}) {
        axis->CenterTitle();
        axis->SetLabelSize(0.045f);
        axis->SetTitleSize(0.05f);
    }
    mg->GetXaxis()->SetTitleOffset(1.1f);
    mg->GetYaxis()->SetTitleOffset(1.3f);

    switch (kind) {
    case draw::GraphKind::Radii:
    case draw::GraphKind::Cross:
    case draw::GraphKind::Lambda:
    case draw::GraphKind::chi2_ndf:
    case draw::GraphKind::FitOverCF:
        break;
    case draw::GraphKind::Chi2RootOverManual: {
        // Keep unity visible without magnifying machine-precision noise.
        mg->GetYaxis()->CenterTitle();
        double minimum = 0.99, maximum = 1.01;
        for (TObject* object : *mg->GetListOfGraphs()) {
            const auto* graph = dynamic_cast<TGraph*>(object);
            if (!graph) {
                continue;
            }
            for (int point = 0; point < graph->GetN(); ++point) {
                const double value = graph->GetPointY(point);
                if (std::isfinite(value)) {
                    minimum = std::min(minimum, value);
                    maximum = std::max(maximum, value);
                }
            }
        }
        const double padding = 0.05 * (maximum - minimum);
        mg->SetMinimum(minimum - padding);
        mg->SetMaximum(maximum + padding);
        TLine reference(mg->GetXaxis()->GetXmin(), 1, mg->GetXaxis()->GetXmax(), 1);
        reference.SetLineStyle(2);
        reference.DrawClone();
        break;
    }
    case draw::GraphKind::PValue:
        mg->GetYaxis()->SetRangeUser(0, 1);
        break;
    }

    TLegend leg(0.65, 0.65, 0.88, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextSize(0.03f);
    if (kind == draw::GraphKind::Chi2RootOverManual) {
        leg.SetHeader("All attempted fits");
    }

    for (auto& [obj, label] : legendEntries) {
        leg.AddEntry(obj, label.c_str(), "lp");
    }
    leg.Draw();

    write_output_object(*file, c, canvasName);
}

void write_hist(TFile* file, TH1D* hist, const char* canvasName, const char* xTitle,
                const char* yTitle)
{
    file->cd();

    TCanvas c(canvasName, canvasName, 1000, 800);
    hist->Draw();
    hist->GetXaxis()->SetTitle(xTitle);
    hist->GetYaxis()->SetTitle(yTitle);

    write_output_object(*file, c, canvasName);
    write_output_object(*file, *hist, hist->GetName(), TObject::kOverwrite);
}

void style_1d_cf(TH1* h, const std::string& name, const char* axis, draw::Style style)
{
    h->SetMarkerStyle(style.marker.style);
    h->SetMarkerSize(style.marker.size);
    h->SetMarkerColor(style.marker.color);
    h->SetLineColor(style.marker.color);
    h->SetLineWidth(style.line.width);

    h->SetTitle(name.c_str());

    auto xAxis = h->GetXaxis();
    auto yAxis = h->GetYaxis();

    {
        xAxis->CenterTitle();
        xAxis->SetTitle(Form("q_{%s} (GeV/c)", axis));
        xAxis->SetLabelSize(style.label.size);
        xAxis->SetTitleSize(style.title.size);
        xAxis->SetTitleOffset(1.1f);
    }
    {
        yAxis->CenterTitle();
        yAxis->SetTitle(Form("C_{2}(q_{%s})", axis));
        yAxis->SetLabelSize(style.label.size);
        yAxis->SetTitleSize(style.title.size);
        yAxis->SetTitleOffset(style.title.offset);
    }
}

void style_fit(TH1* h, draw::Style style)
{
    h->SetLineColor(style.line.color);
    h->SetLineWidth(style.line.width + 2);
    h->SetLineStyle(style.line.style);
}

void fix_margin(TCanvas* c, int pads)
{
    for (int i = pads == 0 ? 0 : 1; i <= pads; i++) {
        TPad* pad = pads == 0 ? c : dynamic_cast<TPad*>(c->GetPad(i));
        if (!pad) {
            continue;
        }
        pad->SetLeftMargin(0.17f);
        pad->SetBottomMargin(0.17f);
        pad->SetRightMargin(0.03f);
        pad->SetTopMargin(0.08f);
    }
}

TGraphErrors* make_styled_graph(const char* name, int centr)
{
    auto* graph = new TGraphErrors();
    graph->SetName(name);
    graph->SetLineColor(kCentralityColors[centr]);
    graph->SetMarkerColor(kCentralityColors[centr]);
    graph->SetMarkerStyle(kCentralityMarkers[centr]);
    return graph;
}

draw::Style draw::default_style()
{
    draw::Style style;
    style.marker.style = 20;
    style.marker.size = 0.5f;
    style.marker.color = kBlack;

    style.line.width = 1;
    style.line.color = static_cast<Color_t>(kRed + 1);
    style.line.style = 1;

    style.label.size = 0.045f;

    style.title.size = 0.05f;
    style.title.offset = 1.2f;

    return style;
}
