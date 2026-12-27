#pragma once

#include <set>

namespace Slic3r {
class Print;
class PrintObject;

// Scope for the by-object slice step; objects and their layer workers may
// finish out of order. A canceled slice must not contribute to its successor.
class SlicePreparationProgress {
public:
    SlicePreparationProgress(const Print &print, const std::set<PrintObject *> &pending);
    ~SlicePreparationProgress();
    SlicePreparationProgress(const SlicePreparationProgress &) = delete;
    SlicePreparationProgress &operator=(const SlicePreparationProgress &) = delete;
private:
    const Print &m_print;
};
}
