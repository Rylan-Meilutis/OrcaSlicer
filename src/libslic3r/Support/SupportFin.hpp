#pragma once

namespace Slic3r {
class Print;
class PrintObject;
class ModelObject;
class ExtrusionEntity;

bool has_painted_support_fins(const ModelObject &object);
bool is_support_fin_collection(const ExtrusionEntity &paths);
// A narrow tab or a continuous rail carrying a contact, not an interface layer.
bool is_support_fin_contact(const ExtrusionEntity &paths);

// Estimate the native return layer above a painted underside cap without
// generating any support. A projection never certifies a tool change.
double projected_fin_return_z(PrintObject &object);

// Sequential, after ordinary support generation and before tool ordering.
// Replaces only previously generated fin collections; model geometry is untouched.
// The caller must have an active Print step for placement warnings.
void generate_support_fins(Print &print);
}
