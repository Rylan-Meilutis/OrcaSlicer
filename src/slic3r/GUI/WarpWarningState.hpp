#pragma once

#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <tuple>

namespace Slic3r::GUI {

// UI-thread state: showing a warning once is enough until its risk or slice
// changes. Revalidation must not resurrect a notification the user dismissed.
class WarpWarningState
{
public:
    using Key = std::tuple<size_t, bool, std::string>;
    bool update(size_t print_id, const std::set<Key> &warnings)
    {
        if (m_visible_print == print_id && m_visible == warnings) return false;
        m_visible_print = print_id;
        m_visible = warnings;
        return true;
    }
    bool announce(size_t print_id, const Key &warning)
    { return m_announced[print_id].insert(warning).second; }
    void new_slice(size_t print_id)
    { m_announced.erase(print_id); m_visible.clear(); }
    void hide() { m_visible.clear(); }
    void clear() { m_announced.clear(); m_visible.clear(); m_visible_print = 0; }
private:
    std::map<size_t, std::set<Key>> m_announced;
    std::set<Key> m_visible;
    size_t m_visible_print = 0;
};

} // namespace Slic3r::GUI
