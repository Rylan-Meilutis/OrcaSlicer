#pragma once

#include "libslic3r/BedSurface.hpp"
#include "libslic3r/PrintConfig.hpp"

#include <optional>
#include <string>
#include <vector>
#include <wx/string.h>

class wxWindow;

namespace Slic3r::GUI {

struct BedSurfaceChoice {
    wxString label;
    BedType base = btDefault;
    std::string snapshot;
};

// Both the sidebar and the plate dialog must preserve a project copy even
// if it isn't installed in the current user's library.
std::vector<BedSurfaceChoice> bed_surface_choices(const std::vector<BedType> &bases, const std::string &printer,
                                                  BedType global, BedType local, const std::string &snapshot);

// The library is local to Orca. Only an explicit plate selection updates
// the embedded copy; opening or editing a library never rewrites other plates.
std::optional<BedSurface> edit_bed_surface(wxWindow *parent, const std::vector<BedType> &bases,
                                           const std::string &snapshot);

} // namespace Slic3r::GUI
