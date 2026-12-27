#include "BedSurfaceDialog.hpp"

#include "GUI.hpp"
#include "GUI_App.hpp"
#include "GUI_Utils.hpp"
#include "I18N.hpp"
#include "MsgDialog.hpp"
#include "Widgets/Button.hpp"
#include "Widgets/ComboBox.hpp"
#include "Widgets/DialogButtons.hpp"
#include "Widgets/Label.hpp"
#include "Widgets/LabeledCheckBox.hpp"
#include "Widgets/TextInput.hpp"
#include "format.hpp"
#include "libslic3r/AppConfig.hpp"
#include "libslic3r/BedSurface.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/PrintConfig.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <wx/control.h>
#include <wx/dialog.h>
#include <wx/event.h>
#include <wx/gdicmn.h>
#include <wx/scrolwin.h>
#include <wx/sizer.h>
#include <wx/stattext.h>
#include <wx/string.h>
#include <wx/textctrl.h>
#include <wx/toplevel.h>
#include <wx/window.h>

namespace Slic3r::GUI {

static constexpr const char *library_key = "bed_surface_library";

static std::vector<BedSurface> bed_surface_library()
{
    const auto data = wxGetApp().app_config->get(library_key);
    if (!data.empty())
        return BedSurface::library(data);

    // Physical sheets inherit the project temperature table unless the user
    // explicitly chooses another one. A product name is not a bond measurement.
    std::vector<BedSurface> sheets;
    const auto &labels = print_config_def.get("warp_surface_reference")->enum_labels;
    for (size_t i = 1; i < labels.size(); ++i) {
        BedSurface sheet;
        sheet.name = into_u8(_L(labels[i]));
        sheet.reference = static_cast<WarpSurface>(i);
        sheets.push_back(std::move(sheet));
    }
    return sheets;
}

std::vector<BedSurfaceChoice> bed_surface_choices(const std::vector<BedType> &bases, const std::string &printer,
                                                  BedType global, BedType local, const std::string &snapshot)
{
    const auto &labels = print_config_def.get("curr_bed_type")->enum_labels;
    auto name = [&](BedType type) -> wxString {
        return type == btPEI ? _L("Smooth PEI Plate") : _L(labels[type - 1]);
    };
    std::vector<BedSurfaceChoice> choices;
    // TRN %1% is the build surface set for the whole project.
    choices.push_back({global > btDefault && global < btCount ? format_wxstr(_L("Default (%1%)"), name(global)) :
                                                                _L("Use project default"), btDefault, {}});
    for (BedType base : bases)
        choices.push_back({name(base), base, {}});
    for (const auto &sheet : bed_surface_library()) {
        if (!sheet.supports(printer) ||
            (sheet.base != btDefault && std::find(bases.begin(), bases.end(), sheet.base) == bases.end()))
            continue;
        choices.push_back({from_u8(sheet.name), sheet.base, sheet.serialize()});
    }
    if (std::none_of(choices.begin(), choices.end(), [&](const BedSurfaceChoice &item) {
            return item.base == local && item.snapshot == snapshot;
        })) {
        const auto sheet = BedSurface::parse(snapshot);
        wxString label = _L("Invalid project surface");
        if (sheet && !sheet->supports(printer))
            label = format_wxstr(_L("%1% (unavailable on this printer)"), sheet->name);
        else if (sheet)
            // TRN %1% is a user-defined sheet embedded in the project, distinct from the local library.
            label = format_wxstr(_L("%1% (project copy)"), sheet->name);
        else if (snapshot.empty() && local > btDefault && local < btCount)
            label = format_wxstr(_L("%1% (project copy)"), name(local));
        choices.push_back({label, local, snapshot});
    }
    return choices;
}

namespace {
class BedSurfaceDialog final : public DPIDialog
{
public:
    BedSurfaceDialog(wxWindow *parent, const std::vector<BedType> &bases, const std::string &snapshot);
    std::optional<BedSurface> selected;

private:
    struct MaterialRow {
        ::TextInput *offset;
        ::TextInput *work;
        wxStaticText *temperatures;
    };
    void on_dpi_changed(const wxRect &) override;
    void load_entry(int index);
    void update_temperatures();
    void save_entry();
    void delete_entry();
    void store();
    bool can_apply(const BedSurface &surface) const;
    BedType selected_base() const;

    std::vector<BedSurface> m_library = bed_surface_library();
    std::optional<BedSurface> m_embedded;
    std::vector<BedType> m_bases;
    BedType m_unavailable_base = btDefault;
    DynamicPrintConfig m_config = wxGetApp().preset_bundle->full_config();
    std::string m_model = bed_surface_printer(m_config);
    int m_index = 0;
    bool m_dirty = false;
    ::ComboBox *m_entries;
    ::TextInput *m_name;
    ::ComboBox *m_reference;
    ::ComboBox *m_base;
    ::ComboBox *m_material;
    LabeledCheckBox *m_all;
    LabeledCheckBox *m_apply;
    wxScrolledWindow *m_printers;
    wxScrolledWindow *m_materials;
    std::map<std::string, LabeledCheckBox *> m_models;
    std::map<std::string, MaterialRow> m_rows;
    Button *m_delete;
};

BedSurfaceDialog::BedSurfaceDialog(wxWindow *parent, const std::vector<BedType> &bases, const std::string &snapshot)
    : DPIDialog(parent, wxID_ANY, _L("Manage build surfaces"), wxDefaultPosition, wxDefaultSize,
                wxDEFAULT_DIALOG_STYLE | wxRESIZE_BORDER),
      m_embedded(BedSurface::parse(snapshot)), m_bases(bases)
{
    SetBackgroundColour(*wxWHITE);
    SetFont(::Label::Body_14);
    const int gap = FromDIP(8);
    auto *root = new wxBoxSizer(wxVERTICAL);
    auto *content = new wxBoxSizer(wxVERTICAL);
    root->Add(content, 1, wxEXPAND | wxALL, 2 * gap);
    auto *fields = new wxFlexGridSizer(2, gap, 2 * gap);
    fields->AddGrowableCol(1);
    content->Add(fields, 0, wxEXPAND);
    auto combo = [&](const wxString &label, const wxString &name) {
        fields->Add(new wxStaticText(this, wxID_ANY, label), 0, wxALIGN_CENTER_VERTICAL);
        auto *choice = new ::ComboBox(this, wxID_ANY, wxEmptyString, wxDefaultPosition, wxDefaultSize, 0, nullptr, wxCB_READONLY);
        choice->SetName(name);
        choice->GetDropDown().SetUseContentWidth(true);
        fields->Add(choice, 1, wxEXPAND);
        return choice;
    };
    m_entries = combo(_L("Surface library"), "surface_library");
    m_entries->Append(_L("New surface…"));
    int initial = 0;
    for (const auto &surface : m_library) {
        m_entries->Append(from_u8(surface.name));
        if (m_embedded && surface.serialize() == snapshot)
            initial = int(m_entries->GetCount()) - 1;
    }
    if (m_embedded && initial == 0)
        initial = m_entries->Append(format_wxstr(_L("%1% (project copy)"), m_embedded->name));
    fields->Add(new wxStaticText(this, wxID_ANY, _L("Surface name")), 0, wxALIGN_CENTER_VERTICAL);
    m_name = new ::TextInput(this, wxEmptyString);
    m_name->GetTextCtrl()->SetName("surface_name");
    fields->Add(m_name, 1, wxEXPAND);
    m_reference = combo(_L("Adhesion reference"), "surface_reference");
    for (const auto &label : print_config_def.get("warp_surface_reference")->enum_labels)
        m_reference->Append(_L(label));
    m_reference->SetToolTip(_L("Used for the thermal assessment. The reference alone does not change temperatures or assume a measured bond strength."));
    m_base = combo(_L("Temperature profile"), "surface_temperature_profile");
    m_base->Append(_L("Use project default"));
    const auto &labels = print_config_def.get("curr_bed_type")->enum_labels;
    for (BedType base : m_bases)
        m_base->Append(_L(labels[base - 1]));
    m_base->SetToolTip(_L("Keep the project default to change only adhesion and material offsets. Selecting a specific plate also changes the bed type used in printer scripts."));

    auto &bundle = *wxGetApp().preset_bundle;
    std::set<std::string> models, types;
    if (!m_model.empty())
        models.insert(m_model);
    for (const auto &preset : bundle.printers.get_presets()) {
        if (!preset.is_visible || preset.is_default || preset.printer_technology() != ptFFF)
            continue;
        auto id = bed_surface_printer(preset.config);
        models.insert(id.empty() ? "preset:" + preset.name : std::move(id));
    }
    for (const auto &preset : bundle.filaments.get_presets())
        if (preset.is_visible)
            if (const auto *filaments = preset.config.option<ConfigOptionStrings>("filament_type"))
                types.insert(filaments->values.begin(), filaments->values.end());
    auto collect = [&](const BedSurface &sheet) {
        models.insert(sheet.printers.begin(), sheet.printers.end());
        for (const auto &mat : sheet.materials)
            types.insert(mat.first);
    };
    for (const auto &sheet : m_library)
        collect(sheet);
    if (m_embedded)
        collect(*m_embedded);

    m_all = new LabeledCheckBox(this, _L("Available on all printers"));
    m_all->SetName("surface_all_printers");
    content->Add(m_all, 0, wxTOP | wxBOTTOM, gap);
    m_printers = new wxScrolledWindow(this, wxID_ANY, wxDefaultPosition, wxDefaultSize, wxVSCROLL);
    m_printers->SetBackgroundColour(*wxWHITE);
    auto *checks = new wxBoxSizer(wxVERTICAL);
    for (const auto &id : models) {
        const auto name = id.compare(0, 7, "preset:") == 0 ? id.substr(7) : id;
        auto *check = new LabeledCheckBox(m_printers, wxControl::EscapeMnemonics(from_u8(name)));
        check->SetName(from_u8("surface_printer_" + id));
        checks->Add(check, 0, wxBOTTOM | wxEXPAND, gap / 2);
        m_models[id] = check;
    }
    m_printers->SetSizer(checks);
    content->Add(m_printers, 1, wxEXPAND);

    auto *hint = new wxStaticText(this, wxID_ANY,
        _L("Offsets apply to the first and later layers. Leave adhesion blank unless measured for this sheet and material."));
    hint->Wrap(FromDIP(520));
    content->Add(hint, 0, wxEXPAND | wxTOP | wxBOTTOM, gap);
    m_materials = new wxScrolledWindow(this, wxID_ANY, wxDefaultPosition, wxDefaultSize, wxVSCROLL);
    m_materials->SetBackgroundColour(*wxWHITE);
    auto *grid = new wxFlexGridSizer(4, gap / 2, gap);
    grid->AddGrowableCol(0);
    for (const auto &heading : {_L("Material"), _L("Offset (°C)"), _L("First / later (°C)"), _L("Adhesion (J/m²)")})
        grid->Add(new wxStaticText(m_materials, wxID_ANY, heading), 0, wxALIGN_CENTER_VERTICAL);
    auto add_row = [this, grid](const std::string &type) {
        if (type.empty() || m_rows.count(type))
            return;
        auto *material = new wxStaticText(m_materials, wxID_ANY, wxControl::EscapeMnemonics(from_u8(type)),
                                          wxDefaultPosition, wxDefaultSize, wxST_ELLIPSIZE_END);
        material->SetToolTip(from_u8(type));
        grid->Add(material, 0, wxEXPAND);
        auto *offset = new ::TextInput(m_materials, "0");
        offset->GetTextCtrl()->SetName(from_u8("surface_offset_" + type));
        grid->Add(offset, 0, wxEXPAND);
        auto *temps = new wxStaticText(m_materials, wxID_ANY, wxEmptyString, wxDefaultPosition,
                                       wxDefaultSize, wxST_ELLIPSIZE_END | wxST_NO_AUTORESIZE);
        grid->Add(temps, 0, wxEXPAND);
        auto *work = new ::TextInput(m_materials, wxEmptyString);
        work->GetTextCtrl()->SetName(from_u8("surface_adhesion_" + type));
        work->SetToolTip(_L("Measured work of separation at the printing temperature, not a peel force. Used only for the bed adhesion assessment."));
        grid->Add(work, 0, wxEXPAND);
        m_rows.emplace(type, MaterialRow{offset, work, temps});
        offset->Bind(wxEVT_TEXT, [this](wxCommandEvent &e) { e.Skip(); update_temperatures(); });
    };
    if (const auto *filaments = m_config.option<ConfigOptionStrings>("filament_type"))
        for (const auto &type : filaments->values)
            add_row(type);
    for (const auto &type : types)
        add_row(type);
    m_materials->SetSizer(grid);
    content->Add(m_materials, 2, wxEXPAND);
    m_apply = new LabeledCheckBox(this, _L("Use on the active plate"));
    m_apply->SetName("surface_apply");
    m_apply->SetToolTip(_L("Save a copy on the active plate. Other plates keep their existing settings."));
    auto *actions = new wxBoxSizer(wxHORIZONTAL);
    actions->Add(m_apply, 0, wxALIGN_CENTER_VERTICAL);
    actions->AddStretchSpacer();
    // Keep the initial grid short without limiting the library to loaded spools.
    m_material = new ::ComboBox(this, wxID_ANY, wxEmptyString, wxDefaultPosition, FromDIP(wxSize(206, -1)), 0, nullptr, wxCB_READONLY);
    m_material->SetName("surface_material");
    m_material->GetDropDown().SetUseContentWidth(true);
    m_material->Append(_L("Edit another material…"));
    const auto &materials = print_config_def.get("filament_type")->enum_values;
    for (const auto &type : materials)
        m_material->Append(from_u8(type));
    m_material->SetSelection(0);
    m_material->Bind(wxEVT_COMBOBOX, [this, add_row](wxCommandEvent &) {
        if (m_material->GetSelection() <= 0)
            return;
        const std::string type = into_u8(m_material->GetStringSelection());
        m_material->SetSelection(0);
        add_row(type);
        m_materials->Layout();
        m_materials->FitInside();
        update_temperatures();
        if (auto it = m_rows.find(type); it != m_rows.end())
            it->second.offset->GetTextCtrl()->SetFocus();
    });
    actions->Add(m_material, 0, wxLEFT, gap);
    content->Add(actions, 0, wxEXPAND | wxTOP, gap);
    auto *buttons = new DialogButtons(this, {L("Delete"), L("Save"), L("Cancel")}, _L("Save"), 1);
    m_delete = buttons->GetFIRST();
    m_delete->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { delete_entry(); });
    buttons->GetButtonFromID(wxID_SAVE)->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { save_entry(); });
    buttons->GetCANCEL()->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { EndModal(wxID_CANCEL); });
    root->Add(buttons, 0, wxEXPAND);

    m_entries->Bind(wxEVT_COMBOBOX, [this](wxCommandEvent &e) {
        e.Skip();
        const int index = m_entries->GetSelection();
        if (index < 0 || index == m_index)
            return;
        if (m_dirty && MessageDialog(this, _L("Discard your unsaved changes to this build surface?"),
                                     GetTitle(), wxYES_NO | wxNO_DEFAULT).ShowModal() != wxID_YES) {
            m_entries->SetSelection(m_index);
            return;
        }
        load_entry(index);
    });
    m_base->Bind(wxEVT_COMBOBOX, [this](wxCommandEvent &e) { e.Skip(); m_dirty = true; update_temperatures(); });
    m_reference->Bind(wxEVT_COMBOBOX, [this](wxCommandEvent &e) { e.Skip(); m_dirty = true; });
    m_all->Bind(wxEVT_CHECKBOX, [this](wxCommandEvent &e) { e.Skip(); m_printers->Enable(!m_all->GetValue()); });
    Bind(wxEVT_CHECKBOX, [this](wxCommandEvent &e) { e.Skip(); m_dirty = true; });
    Bind(wxEVT_TEXT, [this](wxCommandEvent &e) { e.Skip(); m_dirty = true; });
    load_entry(initial);
    m_printers->SetMinSize(FromDIP(wxSize(520, 90)));
    m_materials->SetMinSize(FromDIP(wxSize(520, 168)));
    for (auto *panel : {m_printers, m_materials}) {
        panel->SetScrollRate(0, FromDIP(20));
        panel->FitInside();
    }
    SetSizerAndFit(root);
    CenterOnParent();
    wxGetApp().UpdateDlgDarkUI(this);
}

bool BedSurfaceDialog::can_apply(const BedSurface &surface) const
{
    return surface.supports(m_model) && (surface.base == btDefault ||
           std::find(m_bases.begin(), m_bases.end(), surface.base) != m_bases.end());
}

void BedSurfaceDialog::on_dpi_changed(const wxRect &)
{
    for (auto *combo : {m_entries, m_reference, m_base, m_material})
        combo->Rescale();
    m_name->Rescale();
    m_all->Rescale();
    m_apply->Rescale();
    for (auto &pair : m_models)
        pair.second->Rescale();
    for (auto &pair : m_rows) {
        pair.second.work->Rescale();
        pair.second.offset->Rescale();
    }
    m_printers->SetMinSize(FromDIP(wxSize(520, 90)));
    m_materials->SetMinSize(FromDIP(wxSize(520, 168)));
    for (auto *panel : {m_printers, m_materials}) {
        panel->SetScrollRate(0, FromDIP(20));
        panel->FitInside();
    }
    GetSizer()->SetSizeHints(this);
    Layout();
    Refresh();
}

void BedSurfaceDialog::load_entry(int index)
{
    m_index = index;
    m_entries->SetSelection(index);
    const bool local = index > 0 && size_t(index) <= m_library.size();
    const BedSurface surface = local ? m_library[index - 1] :
                               index > 0 && m_embedded ? *m_embedded : BedSurface{};
    m_name->GetTextCtrl()->ChangeValue(from_u8(surface.name));
    m_reference->SetSelection(int(surface.reference));
    // Only offer temperature tables the printer actually supports. Preserve a
    // different printer's library entry when editing its name or offsets.
    if (m_unavailable_base != btDefault)
        m_base->Delete(m_base->GetCount() - 1);
    m_unavailable_base = btDefault;
    const auto base = std::find(m_bases.begin(), m_bases.end(), surface.base);
    if (surface.base != btDefault && base == m_bases.end()) {
        m_unavailable_base = surface.base;
        const auto &labels = print_config_def.get("curr_bed_type")->enum_labels;
        m_base->Append(format_wxstr(_L("%1% (unavailable on this printer)"), _L(labels[surface.base - 1])));
    }
    m_base->SetSelection(surface.base == btDefault ? 0 : int(base - m_bases.begin()) + 1);
    m_base->Enable(m_base->GetCount() > 1);
    m_all->SetValue(surface.printers.empty());
    for (const auto &[id, check] : m_models)
        check->SetValue(surface.printers.empty() ? id == m_model : surface.supports(id));
    m_printers->Enable(!surface.printers.empty());
    for (const auto &[type, row] : m_rows) {
        const auto data = surface.material(type);
        row.offset->GetTextCtrl()->ChangeValue(wxString::Format("%d", data.offset_c));
        row.work->GetTextCtrl()->ChangeValue(data.adhesion_j_m2 > 0. ? wxString::FromDouble(data.adhesion_j_m2) : wxString{});
    }
    m_delete->Enable(local);
    m_apply->SetValue(can_apply(surface));
    m_materials->Scroll(0, 0);
    update_temperatures();
    m_dirty = false;
}

BedType BedSurfaceDialog::selected_base() const
{
    const int selection = m_base->GetSelection();
    if (selection <= 0)
        return btDefault;
    return size_t(selection) <= m_bases.size() ? m_bases[selection - 1] : m_unavailable_base;
}

void BedSurfaceDialog::update_temperatures()
{
    BedType base = selected_base();
    if (base <= btDefault)
        base = m_config.opt_enum<BedType>("curr_bed_type");
    if (base <= btDefault || base >= btCount)
        return;
    const auto first = bed_temperatures(m_config, base, true);
    const auto later = bed_temperatures(m_config, base, false);
    const auto *types = m_config.option<ConfigOptionStrings>("filament_type");
    if (!types || first.values.empty() || later.values.empty())
        return;
    for (const auto &[type, row] : m_rows) {
        long offset = 0;
        const auto text = row.offset->GetTextCtrl()->GetValue();
        const bool valid = text.empty() || (text.ToLong(&offset) && offset >= -60 && offset <= 60);
        wxString label;
        std::set<std::pair<int, int>> shown;
        for (size_t i = 0; i < types->values.size(); ++i) {
            if (types->values[i] != type || !shown.emplace(first.get_at(i), later.get_at(i)).second)
                continue;
            if (!label.empty())
                label += ", ";
            auto adjusted = [valid, offset](int temp, const std::string &key) -> wxString {
                if (temp <= 0)
                    return "0";
                if (!valid || temp + offset <= 0 || temp + offset > print_config_def.get(key)->max)
                    return "–";
                return wxString::Format("%ld", temp + offset);
            };
            label += adjusted(first.get_at(i), get_bed_temp_1st_layer_key(base)) + " / " +
                     adjusted(later.get_at(i), get_bed_temp_key(base));
        }
        if (label.empty())
            label = "—";
        if (label != row.temperatures->GetLabel()) {
            row.temperatures->SetLabelText(label);
            row.temperatures->SetToolTip(label);
        }
    }
}

void BedSurfaceDialog::save_entry()
{
    BedSurface surface;
    surface.name = into_u8(m_name->GetTextCtrl()->GetValue().Trim().Trim(false));
    if (surface.name.empty()) {
        show_info(this, _L("Enter a name for this build surface."), GetTitle());
        return;
    }
    for (size_t i = 0; i < m_library.size(); ++i)
        if (int(i + 1) != m_index && from_u8(m_library[i].name).CmpNoCase(from_u8(surface.name)) == 0) {
            show_info(this, _L("A surface with this name already exists. Choose another name or edit the existing entry."), GetTitle());
            return;
        }
    surface.base = selected_base();
    surface.reference = static_cast<WarpSurface>(m_reference->GetSelection());
    if (!m_all->GetValue()) {
        for (const auto &[id, check] : m_models)
            if (check->GetValue())
                surface.printers.insert(id);
        if (surface.printers.empty()) {
            show_info(this, _L("Select at least one printer model or make the surface available on all printers."), GetTitle());
            return;
        }
    }
    for (const auto &[type, row] : m_rows) {
        const auto delta = row.offset->GetTextCtrl()->GetValue().Trim().Trim(false);
        const auto adhesion = row.work->GetTextCtrl()->GetValue().Trim().Trim(false);
        long offset = 0;
        double work = 0.;
        if (!delta.empty() && (!delta.ToLong(&offset) || offset < -60 || offset > 60)) {
            // TRN %1% is a filament type, e.g. PLA.
            show_info(this, format_wxstr(_L("Enter a whole number from −60 to 60 °C for the %1% bed offset."), type), GetTitle());
            row.offset->GetTextCtrl()->SetFocus();
            return;
        }
        if (!adhesion.empty() && (!adhesion.ToDouble(&work) || !std::isfinite(work) || work <= 0.)) {
            show_info(this, format_wxstr(_L("Enter a positive measured work of separation for %1% or leave it blank."), type), GetTitle());
            row.work->GetTextCtrl()->SetFocus();
            return;
        }
        if (offset != 0 || work > 0.)
            surface.materials[type] = {int(offset), work};
    }
    const auto snapshot = surface.serialize();
    if (!BedSurface::parse(snapshot)) {
        show_info(this, _L("Check the surface name and material settings. The surface could not be saved."), GetTitle());
        return;
    }
    if (m_apply->GetValue()) {
        if (!can_apply(surface)) {
            show_info(this, _L("The current printer is not selected or does not support this temperature profile. Use the project default or save without applying to this plate."), GetTitle());
            return;
        }
        auto trial = m_config;
        if (surface.base != btDefault)
            trial.set_key_value("curr_bed_type", new ConfigOptionEnum<BedType>(surface.base));
        trial.set_key_value(bed_surface_key, new ConfigOptionString(snapshot));
        if (!resolve_bed_surface(trial)) {
            show_info(this, _L("An offset would put a bed temperature outside the allowed range. Check the first and later layer temperatures."), GetTitle());
            return;
        }
        selected = surface;
    }
    if (m_index > 0 && size_t(m_index) <= m_library.size())
        m_library[m_index - 1] = std::move(surface);
    else
        m_library.push_back(std::move(surface));
    store();
}

void BedSurfaceDialog::delete_entry()
{
    if (m_index <= 0 || size_t(m_index) > m_library.size())
        return;
    if (MessageDialog(this, _L("Delete this surface from your library? Copies saved in projects will not change."),
                      GetTitle(), wxYES_NO | wxNO_DEFAULT).ShowModal() == wxID_YES) {
        m_library.erase(m_library.begin() + m_index - 1);
        store();
    }
}

void BedSurfaceDialog::store()
{
    wxGetApp().app_config->set(library_key, BedSurface::serialize_library(m_library));
    EndModal(wxID_OK);
}
} // namespace

std::optional<BedSurface> edit_bed_surface(wxWindow *parent, const std::vector<BedType> &bases,
                                           const std::string &snapshot)
{
    BedSurfaceDialog dialog(parent, bases, snapshot);
    if (dialog.ShowModal() == wxID_OK)
        return dialog.selected;
    return std::nullopt;
}
} // namespace Slic3r::GUI
