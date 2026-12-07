#include "fit/types.h"

#include <cmath>

bool FitResult::is_finite() const
{
    for (std::size_t i = 0; i < r.size(); ++i) {
        if (!std::isfinite(r[i]) || !std::isfinite(e_r[i])) {
            return false;
        }
    }
    for (const double value : corr) {
        if (!std::isfinite(value)) {
            return false;
        }
    }
    return std::isfinite(lambda) && std::isfinite(e_lambda) && std::isfinite(chi2) &&
           std::isfinite(p_value);
}

double FitResult::chi2_ndf() const
{
    return ndf > 0 ? chi2 / ndf : 0.0;
}

std::optional<double> FitResult::chi2_root_over_manual() const
{
    if (!chi2_comparison || !std::isfinite(chi2_comparison->root_chi2) ||
        !std::isfinite(chi2_comparison->manual_chi2) || chi2_comparison->root_chi2 < 0 ||
        chi2_comparison->manual_chi2 <= 0) {
        return std::nullopt;
    }
    const double ratio = chi2_comparison->root_chi2 / chi2_comparison->manual_chi2;
    return std::isfinite(ratio) ? std::optional<double>(ratio) : std::nullopt;
}

bool is_usable_fit(const FitResult& result)
{
    return result.ok && result.is_finite() && !result.at_limit && result.ndf > 0;
}

bool is_better_fit(const FitResult& candidate, const FitResult& current)
{
    const bool candidate_usable = is_usable_fit(candidate);
    const bool current_usable = is_usable_fit(current);
    if (candidate_usable != current_usable) {
        return candidate_usable;
    }

    const bool candidate_converged = candidate.ok && candidate.is_finite() && candidate.ndf > 0;
    const bool current_converged = current.ok && current.is_finite() && current.ndf > 0;
    return candidate_converged && (!current_converged || candidate.chi2 < current.chi2);
}
