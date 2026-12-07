#pragma once

#include <string>
#include <utility>
#include <vector>

#include <TH1.h>

class TCanvas;
class TFile;
class TGraphErrors;
class TH1D;
class TMultiGraph;

namespace draw
{
struct Marker
{
    Style_t style;
    Size_t size;
    Color_t color;
};

struct Line
{
    Color_t color;
    Width_t width;
    Style_t style;
};

struct Label
{
    Float_t size;
};

struct Title
{
    std::string main;
    std::string y_axis;
    std::string x_axis;

    Float_t size;
    Float_t offset;
};

struct Style
{
    Marker marker;
    Line line;
    Label label;
    Title title;
};

[[nodiscard]] Style default_style();

enum class GraphKind : char
{
    Radii,
    Cross,
    Lambda,
    chi2_ndf,
    Chi2RootOverManual,
    FitOverCF,
    PValue
};
} // namespace draw

// Bounds include every finite point and its errors. Returns true when a
// logarithmic y scale is useful (positive bounds spanning at least one decade).
// Nearby values and zero/negative bounds use a readable linear scale.
bool set_range_with_errors(TMultiGraph* mg, double pad_fraction = 0.10, bool logarithmic = false);

// Draws a message when a multigraph has no points; returns whether axes exist.
bool draw_mg_or_report(TMultiGraph* mg, const char* option = "APL",
                       const char* empty_message = "No usable fits");

void write_mg_with_legend(TFile* file, TMultiGraph* mg, const char* canvasName, const char* xTitle,
                          const char* yTitle,
                          const std::vector<std::pair<TObject*, std::string>>& legendEntries,
                          draw::GraphKind kind, double x_min, double x_max);

void write_hist(TFile* file, TH1D* hist, const char* canvasName, const char* xTitle,
                const char* yTitle);

void style_1d_cf(TH1* h, const std::string& name, const char* axis, draw::Style style);

void style_fit(TH1* h, draw::Style style);

void fix_margin(TCanvas* c, int pads);

[[nodiscard]] TGraphErrors* make_styled_graph(const char* name, int centr);
