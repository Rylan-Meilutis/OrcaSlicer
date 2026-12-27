#pragma once

#include <cstddef>
#include <vector>

namespace Slic3r {

class PrintObject;
class Print;

bool has_deck_density(const Print &print);
bool may_flush_into_infill(const PrintObject &object);

// Run only after parallel fill generation has finished. The support-dependent
// arc pass may rebuild a sorted subset of those layers.
void add_deck_density(PrintObject &object, const std::vector<std::size_t> *refreshed_layers = nullptr);

} // namespace Slic3r
