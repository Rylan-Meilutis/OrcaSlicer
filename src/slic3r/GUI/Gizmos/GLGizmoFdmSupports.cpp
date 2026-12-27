#include "GLGizmoFdmSupports.hpp"
#include <atomic>
#include <exception>
#include <igl/Hit.h>
#include <wx/string.h>

#include "libslic3r/Model.hpp"
#include "libslic3r/AABBTreeIndirect.hpp"
#include "libslic3r/Support/AutomaticSupportPaint.hpp"
#include "libslic3r/TriangleMesh.hpp"
//BBS
#include "libslic3r/Layer.hpp"
#include "libslic3r/Thread.hpp"

//#include "slic3r/GUI/3DScene.hpp"
#include "slic3r/GUI/GLCanvas3D.hpp"
#include "slic3r/GUI/GUI_App.hpp"
#include "slic3r/GUI/GUI_Colors.hpp"
#include "slic3r/GUI/Shortcuts.hpp"
#include "slic3r/GUI/ImGuiWrapper.hpp"
#include "slic3r/GUI/Plater.hpp"
#include "slic3r/GUI/PartPlate.hpp"
#include "slic3r/GUI/GUI_ObjectList.hpp"
#include "slic3r/GUI/format.hpp"
#include "slic3r/GUI/GUI.hpp"
#include "slic3r/GUI/MsgDialog.hpp"
#include "slic3r/Utils/UndoRedo.hpp"
#include "GLGizmoUtils.hpp"

#include <boost/chrono/duration.hpp>
#include <cstddef>
#include <algorithm>
#include <array>
#include <cmath>
#include <glad/gl.h>

#include <boost/log/trivial.hpp>
#include <string>
#include "slic3r/GUI/Gizmos/GLGizmoPainterBase.hpp"
#include <utility>
#include "slic3r/GUI/Gizmos/GLGizmoBase.hpp"
#include "libslic3r/Format/bbs_3mf.hpp"
#include <imgui.h>
#include <vector>
#include "libslic3r/PrintConfig.hpp"
#include <math.h>
#include "libslic3r/Point.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "slic3r/GUI/Event.hpp"
#include <wx/busycursor.h>
#include <memory>
#include <mutex>
#include "slic3r/GUI/GLModel.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "slic3r/GUI/3DScene.hpp"
#include "slic3r/GUI/Camera.hpp"
#include <wx/event.h>
#include "libslic3r/Color.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/CutUtils.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/ObjectID.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/Print.hpp"
#include "slic3r/GUI/Gizmos/GLGizmosCommon.hpp"
#include "slic3r/GUI/Gizmos/GLGizmosManager.hpp"
#include "slic3r/GUI/I18N.hpp"
#include "slic3r/GUI/Selection.hpp"
#include "slic3r/GUI/GUI_Utils.hpp"

#include <limits>
#include <Eigen/Core>

namespace Slic3r::GUI {

namespace {

// Indexed by the serialized EnforcerBlockerType. Default enforcers follow the actual
// support type; explicit assignments keep their identity if the default changes.
std::vector<ColorRGBA> support_paint_palette(SupportType type)
{
    const ColorRGBA normal(0.25f, 0.7f, 1.f, 1.f), tree(1.f, 0.7f, 0.2f, 1.f), fin(0.8f, 0.35f, 1.f, 1.f);
    return {GLVolume::NEUTRAL_COLOR,
        type == stFinAuto ? ui_colors().enforcer : is_tree(type) ? tree : normal,
        ui_colors().blocker, normal, tree, fin};
}

struct AutoPaintVolume
{
    indexed_triangle_set                     triangles;
    Transform3d                              transform;
    TriangleSelector::TriangleSplittingData existing_paint;
};

template<class Visitor>
bool visit_support_spots(const indexed_triangle_set &mesh, const stl_triangle_vertex_indices &face,
                         const Transform3d &transform, float radius, const std::atomic<bool> &cancel, Visitor &&visit)
{
    const Vec3f &a = mesh.vertices[face[0]];
    const Vec3f &b = mesh.vertices[face[1]];
    const Vec3f &c = mesh.vertices[face[2]];
    const int divisions = support_paint_sample_divisions(a, b, c, transform, radius);

    bool visited = false;
    for (int i = 0; i < divisions; ++i) {
        for (int j = 0; j < divisions - i; ++j) {
            if (cancel.load()) return false;
            // Sample cell centers rather than triangle edges. Edge samples are prone to
            // hitting both adjacent facets and produce duplicated paint islands.
            const float u = (float(i) + 1.f / 3.f) / float(divisions);
            const float v = (float(j) + 1.f / 3.f) / float(divisions);
            const float w = 1.f - u - v;
            if (w >= 0.f) {
                visited = true;
                if (!visit(Vec3f(a * w + b * u + c * v))) return false;
            }
        }
    }
    return !cancel.load() && (visited || visit(Vec3f((a + b + c) / 3.f)));
}

bool has_close_vertical_support(const Vec3f &point, const std::vector<SupportPaintMesh> &meshes, float max_gap)
{
    if (point.z() <= max_gap)
        return true;

    const Vec3d origin = (point - Vec3f(0.f, 0.f, 0.02f)).cast<double>();
    const Vec3d down(0., 0., -1.);
    float nearest = std::numeric_limits<float>::max();
    std::vector<igl::Hit<float>> hits;
    for (const SupportPaintMesh &mesh : meshes) {
        if (!AABBTreeIndirect::intersect_ray_all_hits(mesh.triangles.vertices, mesh.triangles.indices,
                                                       mesh.tree, origin, down, hits))
            continue;
        for (const igl::Hit<float> &hit : hits)
            if (hit.t > 0.04f)
                nearest = std::min(nearest, hit.t);
    }
    return nearest <= max_gap;
}

} // namespace

GLGizmoFdmSupports::GLGizmoFdmSupports(GLCanvas3D& parent, const std::string& icon_filename, unsigned int sprite_id)
    : GLGizmoPainterBase(parent, icon_filename, sprite_id), m_current_tool(ImGui::CircleButtonIcon)
{
    m_tool_type = ToolType::BRUSH;
    m_cursor_type = TriangleSelector::CursorType::CIRCLE;
}

void GLGizmoFdmSupports::on_shutdown()
{
    //BBS
    //wait the thread
    if (m_thread.joinable()) {
        const bool auto_paint_thread = m_auto_paint_running || m_auto_paint_ready;
        Print *print = m_print_instance.print_object != nullptr ? m_print_instance.print_object->print() : nullptr;
        if (!auto_paint_thread && print != nullptr) {
            BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << "cancel the print";
            print->cancel();
        }
        //join the thread
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << "try to join thread for 2000 ms";
        m_cancel = true;
        auto ret = m_thread.try_join_for(boost::chrono::milliseconds(2000));
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << "join thread returns "<<ret;
        if (!ret)
            m_thread.join();
    }
    m_auto_paint_running = false;
    m_auto_paint_ready = false;
    m_auto_paint_failed = false;
    m_auto_paint_result.clear();
    m_auto_paint_inputs.clear();
    m_auto_paint_object_id = ObjectID{};

    m_print_instance.print_object = NULL;
    m_print_instance.model_instance = NULL;

    m_highlight_by_angle_threshold_deg = 0.f;
    m_parent.use_slope(false);
    m_parent.toggle_model_objects_visibility(true);
}

//BBS: add on_open
void GLGizmoFdmSupports::on_opening()
{
    m_auto_paint_fins.reset();
    m_angle_threshold_deg = 40;
    m_parent.set_slope_normal_angle(90.f - m_angle_threshold_deg);
    if (! m_parent.is_using_slope()) {
        m_parent.use_slope(true);
        m_parent.set_as_dirty();
    }
    m_print_instance.print_object = NULL;
    m_print_instance.model_instance = NULL;
    m_edit_state = state_idle;

    m_volume_ready = false;
    m_volume_valid = false;
    m_cancel = false;
    m_auto_paint_running = false;
    m_auto_paint_ready = false;
    m_auto_paint_failed = false;
    m_auto_paint_result.clear();
    m_auto_paint_inputs.clear();
    m_auto_paint_object_id = ObjectID{};
}

std::string GLGizmoFdmSupports::on_get_name() const
{
    return _u8L("Support Painting");
}

bool GLGizmoFdmSupports::on_init()
{
    // BBS
    m_shortcut = Shortcut::GizmoFdmSupports;

    m_desc["perform"]            = _L("Apply");
    m_desc["on_overhangs_only"]  = _L("On highlighted overhangs only");
    m_desc["remove_all"]         = _L("Erase all");
    m_desc["highlight_by_angle"] = _L("Automatic painting angle");
    m_desc["tool_type"]          = _L("Tool type");
    m_desc["gap_fill"]           = _L("Gap fill");
    m_desc["cursor_size"]        = _L("Brush size");
    m_desc["smart_fill_angle"]   = _L("Smart fill angle");
    m_desc["planar_fill_offset"] = _L("Plane offset");
    m_desc["gap_area"]           = _L("Gap area");


    const wxString ctrl  = GUI::shortkey_ctrl_prefix();
    const wxString shift = GUI::shortkey_shift_prefix();

    std::pair<wxString, wxString> enforce_shortcut  = {_L("Left mouse button"),         _L("Enforce supports")};
    std::pair<wxString, wxString> block_shortcut    = {_L("Right mouse button"),        _L("Block supports")};
    std::pair<wxString, wxString> remove_shortcut   = {shift + _L("Left mouse button"), _L("Erase")};

    m_shortcuts_brush = {
        enforce_shortcut, 
        block_shortcut, 
        remove_shortcut,
        {ctrl + _L("Mouse wheel"), m_desc["cursor_size"]}
    };

    m_shortcuts_bucket_fill = {
        enforce_shortcut, 
        block_shortcut, 
        remove_shortcut,
        {ctrl + _L("Mouse wheel"),  m_desc["smart_fill_angle"]}
    };

    m_shortcuts_planar_fill = {
        enforce_shortcut, 
        block_shortcut, 
        remove_shortcut,
        {ctrl + _L("Mouse wheel"),  m_desc["planar_fill_offset"]}
    };

    m_shortcuts_gap_fill = {
        {ctrl + _L("Mouse wheel"), _L("Gap area")}
    };

    m_print_instance = PrintInstance();
    return true;
}

void GLGizmoFdmSupports::render_painter_gizmo()
{
    const Selection& selection = m_parent.get_selection();

    glsafe(::glEnable(GL_BLEND));
    glsafe(::glEnable(GL_DEPTH_TEST));

    for (const auto &selector : m_triangle_selectors)
        static_cast<TriangleSelectorPatch &>(*selector).highlight_unpainted_slopes(m_parent.is_using_slope());
    render_triangles(selection);
    //BBS: draw support volumes
    if (m_volume_ready && m_support_volume && (m_edit_state != state_generating))
    {
        // TODO: FIXME
        m_support_volume->set_render_color({0.f, 0.7f, 0.f, 0.7f});
        m_support_volume->render();
    }

    m_c->object_clipper()->render_cut();
    m_c->instances_hider()->render_cut();
    render_cursor();

    glsafe(::glDisable(GL_BLEND));
}

bool GLGizmoFdmSupports::on_tool_shortcut(Shortcut shortcut)
{
    switch (shortcut) {
    case Shortcut::PaintToolFill:    m_current_tool = ImGui::FillButtonIcon; break;
    case Shortcut::PaintToolSphere:  m_current_tool = ImGui::SphereButtonIcon; break;
    case Shortcut::PaintToolCircle:  m_current_tool = ImGui::CircleButtonIcon; break;
    case Shortcut::PaintToolGapFill: m_current_tool = ImGui::GapFillIcon; break;
    default: return false;
    }
    return true;
}

void GLGizmoFdmSupports::on_set_state()
{
    m_fin_stroke_points.clear();
    GLGizmoPainterBase::on_set_state();

    if (get_state() == On) {
        m_support_threshold_angle = -1;
    }
    else if (get_state() == Off) {
        ModelObject* mo = m_c->selection_info()->model_object();
        if (mo) Slic3r::save_object_mesh(*mo);
    }
}

namespace {

std::array<Vec2d, 25> fin_curve_points(const Vec2d &first, const Vec2d &through, const Vec2d &last)
{
    const Vec2d control = 2. * through - 0.5 * (first + last);
    std::array<Vec2d, 25> points;
    for (size_t i = 0; i < points.size(); ++i) {
        const double t = double(i) / (points.size() - 1), s = 1. - t;
        points[i] = s * s * first + 2. * s * t * control + t * t * last;
    }
    return points;
}

} // namespace

bool GLGizmoFdmSupports::gizmo_event(SLAGizmoEventType action, const Vec2d &mouse,
    bool shift_down, bool alt_down, bool control_down)
{
    const auto pass = [&] { return GLGizmoPainterBase::gizmo_event(action, mouse, shift_down, alt_down, control_down); };
    if (m_support_paint_type != EnforcerBlockerType::FIN_SUPPORT || m_fin_stroke == FinStroke::Brush ||
        m_tool_type != ToolType::BRUSH || m_auto_paint_running) {
        m_fin_stroke_points.clear();
        return pass();
    }
    const Camera &camera = wxGetApp().plater()->get_camera();
    if (!m_fin_stroke_points.empty() && (!camera.get_view_matrix().isApprox(m_fin_stroke_view) ||
        camera.get_zoom() != m_fin_stroke_zoom))
        m_fin_stroke_points.clear();
    if ((action == SLAGizmoEventType::RightDown || action == SLAGizmoEventType::Escape) && !m_fin_stroke_points.empty()) {
        m_fin_stroke_points.clear();
        m_parent.set_as_dirty();
        return true;
    }
    if (shift_down || alt_down || control_down || is_painting()) {
        m_fin_stroke_points.clear();
        return pass();
    }
    if (action == SLAGizmoEventType::Moving && !m_fin_stroke_points.empty())
        m_parent.set_as_dirty();
    if (action == SLAGizmoEventType::Dragging) return !m_fin_stroke_points.empty();
    if (action != SLAGizmoEventType::LeftDown) return pass();
    const auto stamp = [&](SLAGizmoEventType type, const Vec2d &point) {
        GLGizmoPainterBase::gizmo_event(type, point, false, false, false);
    };
    if (m_fin_stroke_points.empty()) {
        m_fin_stroke_view = camera.get_view_matrix();
        m_fin_stroke_zoom = camera.get_zoom();
    }
    m_fin_stroke_points.push_back(mouse);
    m_parent.set_as_dirty();
    if (m_fin_stroke_points.size() < (m_fin_stroke == FinStroke::Curve ? 3u : 2u))
        return true;
    const Vec2d first = m_fin_stroke_points.front(), last = m_fin_stroke_points.back();
    stamp(SLAGizmoEventType::LeftDown, first);
    if (m_fin_stroke == FinStroke::Curve) {
        const auto points = fin_curve_points(first, m_fin_stroke_points[1], last);
        for (size_t i = 1; i < points.size(); ++i)
            stamp(SLAGizmoEventType::Dragging, points[i]);
    } else if (m_fin_stroke == FinStroke::DottedLine) {
        const double spacing = std::max(12., std::max(3. * m_cursor_radius,
            selected_support_config().opt_float("support_fin_tab_spacing")) * camera.get_zoom());
        const int divisions = std::clamp(int(std::floor((last - first).norm() / spacing)), 1, 128);
        for (int i = 1; i <= divisions; ++i) {
            break_brush_connector();
            stamp(is_painting() ? SLAGizmoEventType::Dragging : SLAGizmoEventType::LeftDown,
                first + (last - first) * (double(i) / divisions));
        }
    } else {
        stamp(SLAGizmoEventType::Dragging, last);
    }
    stamp(SLAGizmoEventType::LeftUp, last);
    m_fin_stroke_points.clear();
    return true;
}

void GLGizmoFdmSupports::on_render_input_window(float x, float y, float bottom_limit)
{
    init_print_instance();
    if (! m_c->selection_info()->model_object())
        return;
    apply_auto_paint_result();

    if (m_support_paint_type == EnforcerBlockerType::FIN_SUPPORT && m_fin_stroke != FinStroke::Brush &&
        m_tool_type == ToolType::BRUSH && !m_auto_paint_running && !m_fin_stroke_points.empty()) {
        const Camera &camera = wxGetApp().plater()->get_camera();
        const ImGuiIO &io = ImGui::GetIO();
        const ImVec2 mouse = ImGui::GetMousePos();
        if (camera.get_view_matrix().isApprox(m_fin_stroke_view) && camera.get_zoom() == m_fin_stroke_zoom &&
            !io.WantCaptureMouse && mouse.x >= 0.f && mouse.y >= 0.f &&
            mouse.x < io.DisplaySize.x && mouse.y < io.DisplaySize.y) {
            // Both the paint event and the ImGui frame use physical canvas
            // pixels. Keep the guide screen-space until the last click.
            const auto to_screen = [](const Vec2d &p) { return ImVec2(float(p.x()), float(p.y())); };
            const Vec2d end(mouse.x, mouse.y);
            ImDrawList *draw = ImGui::GetForegroundDrawList();
            const float scale = m_parent.get_scale();
            const auto segment = [&](const ImVec2 &a, const ImVec2 &b) {
                draw->AddLine(a, b, IM_COL32(16, 24, 32, 215), 4.f * scale);
                draw->AddLine(a, b, IM_COL32(126, 255, 219, 255), 2.f * scale);
            };
            if (m_fin_stroke == FinStroke::Curve && m_fin_stroke_points.size() == 2) {
                const auto points = fin_curve_points(m_fin_stroke_points.front(), m_fin_stroke_points[1], end);
                for (size_t i = 1; i < points.size(); ++i)
                    segment(to_screen(points[i - 1]), to_screen(points[i]));
            } else {
                segment(to_screen(m_fin_stroke_points.front()), mouse);
            }
            for (const Vec2d &point : m_fin_stroke_points) {
                draw->AddCircleFilled(to_screen(point), 4.5f * scale, IM_COL32(16, 24, 32, 245));
                draw->AddCircleFilled(to_screen(point), 3.f * scale, IM_COL32(126, 255, 219, 255));
            }
        }
    }

    float  scale       = m_parent.get_scale();
    #ifdef WIN32
        int dpi = get_dpi_for_window(wxGetApp().GetTopWindow());
        scale *= (float) dpi / (float) DPI_DEFAULT;
    #endif // WIN32

    // BBS
    wchar_t old_tool = m_current_tool;

    const int support_threshold_angle = get_selection_support_threshold_angle();
    // Seed the painter-local control from the process profile when the gizmo is
    // opened. Subsequent edits belong to the painter and do not mutate or get
    // overwritten by the process profile.
    if (m_support_threshold_angle == -1) {
        m_highlight_by_angle_threshold_deg = support_threshold_angle > 0 ? float(support_threshold_angle) : 45.f;
        m_parent.set_slope_normal_angle(90.f - m_highlight_by_angle_threshold_deg);
    }
    m_support_threshold_angle = int(std::lround(m_highlight_by_angle_threshold_deg));

    const float approx_height = m_imgui->scaled(31.f);
    y = std::max(0.f, std::min(y, bottom_limit - approx_height));

    GizmoImguiSetNextWIndowPos(x, y, ImGuiCond_Always, 0.0f, 0.0f);
    ImGui::SetNextWindowSizeConstraints(ImVec2(0.f, 0.f),
        ImVec2(std::numeric_limits<float>::max(), std::max(1.f, bottom_limit - y)));

    //BBS
    ImGuiWrapper::push_toolbar_style(m_parent.get_scale());
    float f_scale = m_parent.get_gizmos_manager().get_layout_scale();
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(6.0f, 4.0f * f_scale));

    GizmoImguiBegin(get_name(), ImGuiWindowFlags_NoMove | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoTitleBar);

    // First calculate width of all the texts that are could possibly be shown. We will decide set the dialog width based on that:
    const float space_size = m_imgui->get_style_scaling() * 8;
    const float cursor_slider_left      = m_imgui->calc_text_size(m_desc.at("cursor_size")).x + m_imgui->scaled(1.5f);
    const float gap_fill_slider_left    = m_imgui->calc_text_size(m_desc.at("gap_fill")).x + m_imgui->scaled(1.5f);
    const float highlight_slider_left   = m_imgui->calc_text_size(m_desc.at("highlight_by_angle")).x + m_imgui->scaled(1.5f);
    const float on_overhangs_only_width  = m_imgui->calc_text_size(m_desc["on_overhangs_only"]).x + m_imgui->scaled(1.5f);
    const float filter_btn_width        = m_imgui->calc_text_size(m_desc.at("perform")).x + m_imgui->scaled(1.5f);
    const float gap_area_txt_width = m_imgui->calc_text_size(m_desc.at("gap_area")).x + m_imgui->scaled(1.5f);
    const float smart_fill_angle_txt_width = std::max(m_imgui->calc_text_size(m_desc.at("smart_fill_angle")).x, m_imgui->calc_text_size(m_desc.at("planar_fill_offset")).x) + m_imgui->scaled(1.5f);
    const float buttons_width           = filter_btn_width + m_imgui->scaled(1.5f);
    const float empty_button_width      = m_imgui->calc_button_size("").x;

    float caption_max    = 0.f;
    float total_text_max = 0.f;
    for (const auto &t : std::array<std::string, 4>{"enforce", "block", "remove", "cursor_size"}) {
        caption_max    = std::max(caption_max, m_imgui->calc_text_size(m_desc[t + "_caption"]).x);
        total_text_max = std::max(total_text_max, m_imgui->calc_text_size(m_desc[t]).x);
    }
    total_text_max += caption_max + m_imgui->scaled(1.f);
    caption_max += m_imgui->scaled(1.f);

    const float sliders_left_width = std::max(gap_area_txt_width, std::max(smart_fill_angle_txt_width, std::max(cursor_slider_left, std::max(highlight_slider_left, gap_fill_slider_left))));
    const float slider_icon_width  = m_imgui->get_slider_icon_size().x;
    const float max_tooltip_width = ImGui::GetFontSize() * 20.0f;

    const float sliders_width = m_imgui->scaled(7.0f);
    const float drag_left_width = ImGui::GetStyle().WindowPadding.x + sliders_width - space_size;

    float drag_pos_times     = 0.7;

    ImGui::AlignTextToFramePadding();
    m_imgui->text(m_desc.at("tool_type"));
    std::array<wchar_t, 4> tool_ids = { ImGui::CircleButtonIcon, ImGui::SphereButtonIcon, ImGui::FillButtonIcon, ImGui::GapFillIcon };
    std::array<wchar_t, 4> icons;
    if (m_is_dark_mode)
        icons = { ImGui::CircleButtonDarkIcon, ImGui::SphereButtonDarkIcon, ImGui::FillButtonDarkIcon, ImGui::GapFillDarkIcon };
    else
        icons = { ImGui::CircleButtonIcon, ImGui::SphereButtonIcon, ImGui::FillButtonIcon, ImGui::GapFillIcon };

    // English, as the tools are named for automation; the tooltips translate them.
    std::array<const char*, 4> tool_names = { L("Circle"), L("Sphere"), L("Fill"), L("Gap Fill") };
    for (int i = 0; i < tool_ids.size(); i++) {
        //std::string  str_label = std::string("##");
        //std::wstring btn_name = icons[i] + boost::nowide::widen(str_label);

        if (i != 0) ImGui::SameLine((empty_button_width + m_imgui->scaled(1.75f)) * i + m_imgui->scaled(1.3f));

        bool is_active = m_current_tool == tool_ids[i];
        ImGui::PushStyleVar(ImGuiStyleVar_FrameBorderSize, 1.f);
        ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding  , 3.f * scale);
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding   , ImVec2(4.f * scale, 4.f * scale));
        ImGui::PushStyleColor(ImGuiCol_Text         , ImVec4(1,1,1,1)); // ORCA Fixes icon rendered without colors while using Light theme
        ImGui::PushStyleColor(ImGuiCol_Button       , is_active ? ImVec4(0.f, .59f, .53f, .25f) : ImVec4(0,0,0,0));         // ORCA
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, is_active ? ImVec4(0.f, .59f, .53f, .25f) : ImVec4(.6f,.6f,.6f,.2f)); // ORCA
        ImGui::PushStyleColor(ImGuiCol_ButtonActive , is_active ? ImVec4(0.f, .59f, .53f, .30f) : ImVec4(0,0,0,0));         // ORCA
        ImGui::PushStyleColor(ImGuiCol_Border       , is_active ? ImGuiWrapper::COL_ORCA        : ImVec4(0,0,0,0));         // ORCA
        ImGui::PushStyleColor(ImGuiCol_BorderActive , is_active ? ImGuiWrapper::COL_ORCA        : ImVec4(0,0,0,0));         // ORCA matched color for fixing flicker on click
        bool btn_clicked = m_imgui->glyph_button(icons[i], ImVec2(16.f  * scale, 16.f  * scale), tool_names[i]); // ORCA glyph_button for fixing unequal paddings
        ImGui::PopStyleColor(6);
        ImGui::PopStyleVar(3);

        if (btn_clicked && m_current_tool != tool_ids[i]) {
            m_current_tool = tool_ids[i];
            for (auto& triangle_selector : m_triangle_selectors) {
                triangle_selector->seed_fill_unselect_all_triangles();
                triangle_selector->request_update_render_data();
            }
        }

        if (ImGui::IsItemHovered()) {
            m_imgui->tooltip(_(tool_names[i]), max_tooltip_width);
        }
    }

    if (m_current_tool != old_tool)
        this->tool_changed(old_tool, m_current_tool);

    ImGui::Separator();
    ImGui::AlignTextToFramePadding();
    m_imgui->text(_L("Paint support type"));
    ImGui::SameLine();
    const ImFontAtlasCustomRect *info_rect = m_imgui->GetTextureCustomRect(ImGui::InfoMarker);
    const ImFontAtlas *atlas = ImGui::GetIO().Fonts;
    const ImVec2 info_uv0(float(info_rect->X) / atlas->TexWidth, float(info_rect->Y) / atlas->TexHeight);
    const ImVec2 info_uv1(float(info_rect->X + info_rect->Width) / atlas->TexWidth,
                         float(info_rect->Y + info_rect->Height) / atlas->TexHeight);
    if (m_imgui->image_button(atlas->TexID, ImVec2(ImGui::GetFontSize(), ImGui::GetFontSize()), info_uv0, info_uv1)) {
        // Open outside the canvas render pass; do not retain the gizmo in the callback.
        wxGetApp().CallAfter([] {
            if (wxGetApp().is_closing())
                return;
            const wxString message =
                _L("The default choice enforces supports using the effective object, project or profile settings, including vertical-face point supports. The other choice overrides the support type on painted downward-facing contact regions.") +
                "\n\n" + _L("Painted types apply only to the marked contact regions. Unpainted regions use the configured support type. Tree branches may extend outside the painted area to reach a stable base.") +
                "\n\n" + _L("Normal columns cannot currently be combined with Organic tree supports. Choose a different support style to mix normal columns and tree branches.") +
                "\n\n" + _L("Fin paint requests breakaway stabilizing fins on outside walls without enabling normal or tree supports. The painted area must cover each attachment tab. If no fin can reach a painted area from the build plate, slicing reports a warning. Erase the fin paint to remove painted fins. The process setting controls automatic fin placement on objects without fin paint.") +
                "\n\n" + _L("Left-click paints the selected type. Right-click blocks supports; Shift+left-click erases.");
            MessageDialog dialog(nullptr, message, _L("Paint support type"), wxOK | wxICON_INFORMATION);
            dialog.ShowModal();
        });
    }
    if (ImGui::IsItemHovered())
        m_imgui->tooltip(_L("Information"), max_tooltip_width);
    const DynamicPrintConfig support_config = selected_support_config();
    const bool typed_available = support_config.opt_bool("enable_support");
    const auto support_type = support_config.option<ConfigOptionEnum<SupportType>>("support_type")->value;
    const auto support_style = support_config.option<ConfigOptionEnum<SupportMaterialStyle>>("support_style")->value;
    const bool tree_default = is_tree(support_type);
    const bool fin_only = support_type == stFinAuto;
    if (m_palette_type != support_type || m_paint_palette.empty() ||
        m_paint_palette[size_t(EnforcerBlockerType::BLOCKER)] != ui_colors().blocker ||
        (fin_only && m_paint_palette[size_t(EnforcerBlockerType::ENFORCER)] != ui_colors().enforcer)) {
        m_palette_type = support_type;
        m_paint_palette = support_paint_palette(support_type);
        for (const auto &selector : m_triangle_selectors)
            static_cast<TriangleSelectorPatch &>(*selector).set_ebt_colors(m_paint_palette);
        m_parent.set_as_dirty();
    }
    const auto swatch = [this](EnforcerBlockerType state) {
        const auto &color = m_paint_palette[size_t(state)];
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(color.r(), color.g(), color.b(), color.a()));
        ImGui::Bullet();
        ImGui::PopStyleColor();
    };
    const auto other_type = tree_default ? EnforcerBlockerType::NORMAL_SUPPORT : EnforcerBlockerType::TREE_SUPPORT;
    const bool organic = tree_default && support_style != smsTreeSlim &&
        support_style != smsTreeStrong && support_style != smsTreeHybrid;
    if (m_support_paint_type != EnforcerBlockerType::FIN_SUPPORT &&
        (!typed_available || (m_support_paint_type != EnforcerBlockerType::ENFORCER && m_support_paint_type != other_type) ||
         (organic && m_support_paint_type == EnforcerBlockerType::NORMAL_SUPPORT)))
        m_support_paint_type = EnforcerBlockerType::ENFORCER;
    if (fin_only)
        m_support_paint_type = EnforcerBlockerType::FIN_SUPPORT;
    m_imgui->disabled_begin(m_auto_paint_running || fin_only);
    swatch(tree_default ? EnforcerBlockerType::TREE_SUPPORT : EnforcerBlockerType::NORMAL_SUPPORT);
    if (m_imgui->radio_button(tree_default ? _L("Tree (default)") : fin_only ? _L("Normal") : _L("Normal (default)"),
                              m_support_paint_type == EnforcerBlockerType::ENFORCER))
        m_support_paint_type = EnforcerBlockerType::ENFORCER;
    m_imgui->disabled_end();
    m_imgui->disabled_begin(!typed_available || organic || m_auto_paint_running || fin_only);
    swatch(other_type);
    if (m_imgui->radio_button(tree_default ? _L("Normal") : _L("Tree"), m_support_paint_type == other_type))
        m_support_paint_type = other_type;
    m_imgui->disabled_end();
    m_imgui->disabled_begin(m_auto_paint_running);
    swatch(EnforcerBlockerType::FIN_SUPPORT);
    if (m_imgui->radio_button(fin_only ? _L("Fin (default, experimental)") : _L("Fin (experimental)"),
                              m_support_paint_type == EnforcerBlockerType::FIN_SUPPORT))
        m_support_paint_type = EnforcerBlockerType::FIN_SUPPORT;
    if (ImGui::IsItemHovered())
        m_imgui->tooltip(_L("Paint breakaway fin attachments on outside walls. This does not require automatic fins and does not enforce normal or tree supports."), max_tooltip_width);
    if (m_support_paint_type == EnforcerBlockerType::FIN_SUPPORT && m_tool_type == ToolType::BRUSH) {
        const auto show_mode = [&](FinStroke mode, const wxString &label) {
            if (m_imgui->radio_button(label, m_fin_stroke == mode)) {
                m_fin_stroke = mode;
                m_fin_stroke_points.clear();
            }
        };
        show_mode(FinStroke::Brush, _L_CONTEXT("Brush", "Fin paint stroke"));
        ImGui::SameLine();
        show_mode(FinStroke::Line, _L_CONTEXT("Line", "Fin paint stroke"));
        ImGui::SameLine();
        show_mode(FinStroke::Curve, _L_CONTEXT("Curve", "Fin paint stroke"));
        show_mode(FinStroke::DottedLine, _L("Dotted line"));
        if (m_fin_stroke == FinStroke::Curve)
            m_imgui->text_wrapped(_u8L("Click the start, a point on the curve, and the end."), ImGui::GetContentRegionAvail().x);
        else if (m_fin_stroke != FinStroke::Brush)
            m_imgui->text_wrapped(_u8L("Click the start and end of the line."), ImGui::GetContentRegionAvail().x);
        if (!m_fin_stroke_points.empty() && m_imgui->button(_L("Cancel stroke")))
            m_fin_stroke_points.clear();
    }
    m_imgui->disabled_end();
    if (!typed_available) {
        m_imgui->disabled_begin(m_auto_paint_running);
        if (m_imgui->button(_L("Enable supports for this object")))
            enable_support_for_object();
        m_imgui->disabled_end();
    }

    ImGui::Dummy(ImVec2(0.0f, ImGui::GetFontSize() * 0.1));

    bool include_fins = fin_only || m_auto_paint_fins.value_or(support_config.opt_bool("support_stabilizing_fins"));
    if (!fin_only) {
        m_imgui->disabled_begin(m_auto_paint_running);
        if (m_imgui->bbl_checkbox(_L("Include fins (experimental)"), include_fins))
            m_auto_paint_fins = include_fins;
        if (ImGui::IsItemHovered())
            m_imgui->tooltip(_L("Also paint fin attachments on suitable outside walls. This applies only to automatic painting and does not change the support preset."), max_tooltip_width);
        m_imgui->disabled_end();
    }
    if (m_auto_paint_running)
        m_imgui->text(_L("Analyzing support points..."));
    else if (m_imgui->button(fin_only ? _L("Auto-paint fins (experimental)") :
                             include_fins ? _L("Auto-paint with fins (experimental)") : _L("Automatic painting"),
                             fin_only ? _L("Mark suitable outside walls for breakaway fins only. Existing paint and blockers are preserved.") :
                             _L("Paint tree contacts inside cavities and normal contacts on exposed overhangs. Existing paint and blockers are preserved.")))
        auto_generate(include_fins);

    ImGui::Separator();

    if (m_current_tool == ImGui::CircleButtonIcon) {
        m_cursor_type = TriangleSelector::CursorType::CIRCLE;
        m_tool_type = ToolType::BRUSH;

        ImGui::AlignTextToFramePadding();
        m_imgui->text(m_desc.at("cursor_size"));
        ImGui::SameLine(sliders_left_width);
        ImGui::PushItemWidth(sliders_width);
        m_imgui->bbl_slider_float_style("##cursor_radius", &m_cursor_radius, CursorRadiusMin, CursorRadiusMax, "%.2f", 1.0f, true);
        ImGui::SameLine(drag_left_width + sliders_left_width);
        ImGui::PushItemWidth(1.5 * slider_icon_width);
        ImGui::BBLDragFloat("##cursor_radius_input", &m_cursor_radius, 0.05f, 0.0f, 0.0f, "%.2f");

        render_ortho_switch(scale);
    } else if (m_current_tool == ImGui::SphereButtonIcon) {
        m_cursor_type = TriangleSelector::CursorType::SPHERE;
        m_tool_type = ToolType::BRUSH;

        ImGui::AlignTextToFramePadding();
        m_imgui->text(m_desc.at("cursor_size"));
        ImGui::SameLine(sliders_left_width);
        ImGui::PushItemWidth(sliders_width);
        m_imgui->bbl_slider_float_style("##cursor_radius", &m_cursor_radius, CursorRadiusMin, CursorRadiusMax, "%.2f", 1.0f, true);
        ImGui::SameLine(drag_left_width + sliders_left_width);
        ImGui::PushItemWidth(1.5 * slider_icon_width);
        ImGui::BBLDragFloat("##cursor_radius_input", &m_cursor_radius, 0.05f, 0.0f, 0.0f, "%.2f");

        render_ortho_switch(scale);
    } else if (m_current_tool == ImGui::FillButtonIcon) {
        m_cursor_type = TriangleSelector::CursorType::POINTER;
        m_tool_type = ToolType::SMART_FILL;

        render_fill_mode_switch(scale);
        if (m_fill_mode == FillMode::Smart) {
            ImGui::AlignTextToFramePadding();
            m_imgui->text(m_desc["smart_fill_angle"]);
            std::string format_str = std::string("%.f") + I18N::translate_utf8("°",
                                                                                "Face angle threshold,"
                                                                                "placed after the number with no whitespace in between.");
            ImGui::SameLine(sliders_left_width);
            ImGui::PushItemWidth(sliders_width);
            if (m_imgui->bbl_slider_float_style("##smart_fill_angle", &m_smart_fill_angle, SmartFillAngleMin, SmartFillAngleMax,
                                                format_str.data(), 1.0f, true))
                for (auto& triangle_selector : m_triangle_selectors) {
                    triangle_selector->seed_fill_unselect_all_triangles();
                    triangle_selector->request_update_render_data();
                }
            ImGui::SameLine(drag_left_width + sliders_left_width);
            ImGui::PushItemWidth(1.5 * slider_icon_width);
            ImGui::BBLDragFloat("##smart_fill_angle_input", &m_smart_fill_angle, 0.05f, 0.0f, 0.0f, "%.2f");
        } else if (m_fill_mode == FillMode::Planar) {
            render_planar_fill_options(m_desc["planar_fill_offset"], sliders_left_width, drag_left_width, sliders_width, slider_icon_width);
        }
    } else if (m_current_tool == ImGui::GapFillIcon) {
        m_tool_type = ToolType::GAP_FILL;
        m_cursor_type = TriangleSelector::CursorType::POINTER;

        ImGui::AlignTextToFramePadding();
        m_imgui->text(m_desc["gap_area"]);
        ImGui::SameLine(sliders_left_width);
        ImGui::PushItemWidth(sliders_width);
        std::string format_str = std::string("%.2f") + I18N::translate_utf8("", "Triangle patch area threshold,""triangle patch will be merged to neighbor if its area is less than threshold");
        m_imgui->bbl_slider_float_style("##gap_area", &TriangleSelectorPatch::gap_area, TriangleSelectorPatch::GapAreaMin, TriangleSelectorPatch::GapAreaMax, format_str.data(), 1.0f, true);
        ImGui::SameLine(drag_left_width + sliders_left_width);
        ImGui::PushItemWidth(1.5 * slider_icon_width);
        ImGui::BBLDragFloat("##gap_area_input", &TriangleSelectorPatch::gap_area, 0.05f, 0.0f, 0.0f, "%.2f");

        // Apply gap fill button
        if (m_imgui->button(m_desc.at("perform"))) {
            Plater::TakeSnapshot snapshot(wxGetApp().plater(), "Reset selection", UndoRedo::SnapshotType::GizmoAction);

            for (int i = 0; i < m_triangle_selectors.size(); i++) {
                TriangleSelectorPatch* ts_mm = dynamic_cast<TriangleSelectorPatch*>(m_triangle_selectors[i].get());
                ts_mm->update_selector_triangles();
                ts_mm->request_update_render_data(true);
            }
            update_model_object();
            m_parent.set_as_dirty();
        }
    }

    ImGui::Separator();

    if (m_current_tool != ImGui::GapFillIcon) {
        m_imgui->bbl_checkbox(m_desc["on_overhangs_only"], m_paint_on_overhangs_only);
        if (ImGui::IsItemHovered())
            m_imgui->tooltip(format_wxstr(_L("Allows painting only on facets selected by: \"%1%\""), m_desc["highlight_by_angle"]),
                             max_tooltip_width);
    }

    float position_before_text_y = ImGui::GetCursorPos().y;
    ImGui::AlignTextToFramePadding();
    m_imgui->text(m_desc["highlight_by_angle"]);
    ImGui::AlignTextToFramePadding();
    float position_after_text_y = ImGui::GetCursorPos().y;
    ImGui::SameLine(sliders_left_width);

    float slider_height = m_imgui->get_slider_float_height();
    // Makes slider to be aligned to bottom of the multi-line text.
    float slider_start_position_y = std::max(position_before_text_y, position_after_text_y - slider_height);
    ImGui::SetCursorPosY(slider_start_position_y);

    std::string format_str = std::string("%.f");
    ImGui::PushItemWidth(sliders_width);
    wxString tooltip = _L("Set the maximum slope angle used by Automatic painting. Faces at exactly this angle are included. This also controls overhang highlighting.");
    if (m_imgui->bbl_slider_float_style("##angle_threshold_deg", &m_highlight_by_angle_threshold_deg, 0.f, 90.f, format_str.data(), 1.0f, true, tooltip)) {
        m_parent.set_slope_normal_angle(90.f - m_highlight_by_angle_threshold_deg);
        if (!m_parent.is_using_slope()) {
            m_parent.use_slope(true);
            m_parent.set_as_dirty();
        }
    }
    ImGui::SameLine(drag_left_width + sliders_left_width);
    ImGui::PushItemWidth(1.5 * slider_icon_width);
    ImGui::BBLDragFloat("##angle_threshold_deg_input", &m_highlight_by_angle_threshold_deg, 0.05f, 0.0f, 0.0f, "%.2f");

    ImGui::Separator();

    render_tooltip_button(x, y);

    ImGui::SameLine();
    m_imgui->disabled_begin(m_c->selection_info()->model_object()->is_fdm_support_painted() == false);
    if (m_imgui->button(m_desc.at("remove_all"))) {
        Plater::TakeSnapshot snapshot(wxGetApp().plater(), "Reset selection", UndoRedo::SnapshotType::GizmoAction);
        ModelObject *        mo  = m_c->selection_info()->model_object();
        int                  idx = -1;
        for (ModelVolume *mv : mo->volumes)
            if (mv->is_model_part()) {
                ++idx;
                m_triangle_selectors[idx]->reset();
                m_triangle_selectors[idx]->request_update_render_data(true);
            }

        update_model_object();
        m_parent.set_as_dirty();
    }
    m_imgui->disabled_end();

    ImGui::SameLine();
    GLGizmoUtils::begin_right_aligned_buttons({_L("Done")});
    if (m_imgui->button(_L("Done"))) {
        m_parent.reset_all_gizmos();
    }

    GizmoImguiEnd();

    // BBS
    ImGui::PopStyleVar(1); // ImGuiStyleVar_FramePadding
    ImGuiWrapper::pop_toolbar_style();
}

void GLGizmoFdmSupports::tool_changed(wchar_t old_tool, wchar_t new_tool)
{
    if ((old_tool == ImGui::GapFillIcon && new_tool == ImGui::GapFillIcon) ||
        (old_tool != ImGui::GapFillIcon && new_tool != ImGui::GapFillIcon))
        return;

    for (auto& selector_ptr : m_triangle_selectors) {
        TriangleSelectorPatch* tsp = dynamic_cast<TriangleSelectorPatch*>(selector_ptr.get());
        tsp->set_filter_state(new_tool == ImGui::GapFillIcon);
    }
}

void GLGizmoFdmSupports::render_tooltip_button(float x, float y) {
    auto get_shortcuts = [this]() -> std::vector<std::pair<wxString, wxString>> {
        switch (m_current_tool) {
            case ImGui::CircleButtonIcon:
            case ImGui::SphereButtonIcon:
                return m_shortcuts_brush;
            case ImGui::FillButtonIcon:
                return m_fill_mode == FillMode::Planar ? m_shortcuts_planar_fill : m_shortcuts_bucket_fill;
            case ImGui::GapFillIcon:
                return m_shortcuts_gap_fill;
            default:
                return {};
        }
    };
    
    GLGizmoUtils::render_tooltip_button(m_imgui, m_parent, get_shortcuts(), x, y);
}

// BBS
int GLGizmoFdmSupports::get_selection_support_threshold_angle()
{
    auto sel_info = m_c->selection_info();
    if (sel_info == nullptr)
        return -1;

    const DynamicPrintConfig& obj_cfg = sel_info->model_object()->config.get();
    const DynamicPrintConfig& glb_cfg = wxGetApp().preset_bundle->prints.get_edited_preset().config;
    int support_threshold_angle = obj_cfg.option("support_threshold_angle") ? obj_cfg.opt_int("support_threshold_angle") : glb_cfg.opt_int("support_threshold_angle");

    return support_threshold_angle;
}

void GLGizmoFdmSupports::select_facets_by_angle(float threshold_deg, bool block)
{
    float threshold = (float(M_PI)/180.f)*threshold_deg;
    const Selection& selection = m_parent.get_selection();
    const ModelObject* mo = m_c->selection_info()->model_object();
    const ModelInstance* mi = mo->instances[selection.get_instance_idx()];

    // Compute gravity direction accounting for build plate tilt
    const Vec3d up_dir      = build_plate_tilt_up_direction();
    const bool  has_tilt    = up_dir != Vec3d::UnitZ();
    const Vec3d gravity_dir = -up_dir;

    int mesh_id = -1;
    for (const ModelVolume* mv : mo->volumes) {
        if (! mv->is_model_part())
            continue;

        ++mesh_id;

        const Transform3d trafo_matrix = mi->get_matrix_no_offset() * mv->get_matrix_no_offset();
        Vec3f down  = (trafo_matrix.inverse() * gravity_dir).cast<float>().normalized();
        float dot_limit;
        if (!has_tilt) {
            // Exact upstream computation: threshold derived from a tilted limit
            // vector transformed into mesh space, so non-uniform/mirror/shear
            // transforms behave identically to upstream.
            Vec3f limit = (trafo_matrix.inverse() * Vec3d(std::sin(threshold), 0, -std::cos(threshold))).cast<float>().normalized();
            dot_limit = limit.dot(down);
        } else {
            dot_limit = std::cos(threshold);
        }

        // Now calculate dot product of vert_direction and facets' normals.
        int idx = 0;
        const indexed_triangle_set &its = mv->mesh().its;
        for (const stl_triangle_vertex_indices &face : its.indices) {
            if (its_face_normal(its, face).dot(down) >= dot_limit - 1e-6f) {
                m_triangle_selectors[mesh_id]->set_facet(idx, block ? EnforcerBlockerType::BLOCKER : get_left_button_state_type());
                m_triangle_selectors[mesh_id]->request_update_render_data();
            }
            ++ idx;
        }
    }

    update_model_object();
    m_parent.set_as_dirty();
}

void GLGizmoFdmSupports::auto_generate(bool include_fins)
{
    if (m_auto_paint_running || m_auto_paint_ready)
        return;

    ModelObject *mo = m_c->selection_info()->model_object();
    if (mo == nullptr)
        return;

    const DynamicPrintConfig support_config = selected_support_config();
    const auto support_type = support_config.option<ConfigOptionEnum<SupportType>>("support_type")->value;
    const auto support_style = support_config.option<ConfigOptionEnum<SupportMaterialStyle>>("support_style")->value;
    if (is_tree(support_type) && support_style != smsTreeSlim &&
        support_style != smsTreeStrong && support_style != smsTreeHybrid) {
        // The button is evaluated inside the canvas render pass. Defer the
        // modal without retaining the gizmo, which may close before it runs.
        wxGetApp().CallAfter([] {
            if (wxGetApp().is_closing()) return;
            MessageDialog dialog(nullptr,
                _L("Automatic painting combines tree supports inside cavities with normal supports on exposed overhangs. The effective support style for this object is Organic, which cannot mix these types. Choose Normal supports or the Slim, Strong, or Hybrid tree style in the project or object support settings, then try again. Existing paint and presets have not been changed."),
                _L("Automatic painting"), wxOK | wxICON_INFORMATION);
            dialog.ShowModal();
        });
        return;
    }

    const Selection &selection = m_parent.get_selection();
    const int instance_idx = selection.get_instance_idx();
    if (instance_idx < 0 || instance_idx >= int(mo->instances.size()) || !mo->instances[instance_idx]->is_printable()) {
        MessageDialog dialog(wxGetApp().plater(),
            _L("Automatic painting requires a printable model instance."),
            _L("Automatic painting"), wxOK | wxICON_WARNING);
        dialog.ShowModal();
        return;
    }

    const float threshold = m_highlight_by_angle_threshold_deg > 0.f ? m_highlight_by_angle_threshold_deg : 45.f;

    const ModelInstance *instance = mo->instances[selection.get_instance_idx()];
    std::vector<AutoPaintVolume> volumes;
    std::vector<SupportPaintMesh> meshes;
    volumes.reserve(mo->volumes.size());
    meshes.reserve(mo->volumes.size());
    m_auto_paint_inputs.clear();
    for (const ModelVolume *volume : mo->volumes) {
        if (!volume->is_model_part())
            continue;
        const Transform3d transform = instance->get_matrix() * volume->get_matrix();
        if (volumes.size() >= m_triangle_selectors.size()) return;
        auto paint = m_triangle_selectors[volumes.size()]->serialize();
        m_auto_paint_inputs.push_back({volume->id(), volume->supported_facets.timestamp(), volume->mesh_ptr(), transform, paint});
        volumes.push_back({volume->mesh().its, transform, std::move(paint)});

        SupportPaintMesh data;
        data.triangles = volume->mesh().its;
        its_transform(data.triangles, transform, true);
        data.tree = AABBTreeIndirect::build_aabb_tree_over_indexed_triangle_set(data.triangles.vertices,
                                                                                data.triangles.indices);
        meshes.emplace_back(std::move(data));
    }

    if (volumes.empty()) {
        MessageDialog dialog(wxGetApp().plater(),
            _L("Automatic painting could not find any model geometry to analyze."),
            _L("Automatic painting"), wxOK | wxICON_WARNING);
        dialog.ShowModal();
        return;
    }

    Plater::TakeSnapshot snapshot(wxGetApp().plater(), "Automatic painting support areas",
                                  UndoRedo::SnapshotType::GizmoAction);

    const float threshold_rad = float(M_PI) / 180.f * threshold;
    const float spot_radius = 1.5f;
    const float layer_height = m_print_instance.print_object != nullptr ?
        float(m_print_instance.print_object->config().layer_height.value) : 0.2f;
    const float supported_gap = std::max(0.5f, 2.f * layer_height);
    const bool fin_only = support_type == stFinAuto;
    const double fin_reach = (fin_only || include_fins) ?
        support_config.opt_float("support_fin_length") + support_config.opt_float("support_fin_gap") +
            support_config.opt_float("support_fin_thickness") : 0.;
    const double fin_spacing = support_config.opt_float("support_fin_spacing");

    if (m_thread.joinable()) {
        m_cancel = true;
        m_thread.join();
    }
    m_cancel = false;
    m_auto_paint_ready = false;
    m_auto_paint_failed = false;
    m_auto_paint_running = true;
    m_auto_paint_object_id = mo->id();
    m_thread = create_thread([this, volumes = std::move(volumes), meshes = std::move(meshes), threshold_rad,
                              spot_radius, supported_gap, fin_reach, fin_spacing, fin_only]() mutable {
        try {
            std::vector<TriangleSelector::TriangleSplittingData> result;
            result.reserve(volumes.size());
            std::vector<Vec2f> fin_anchors;
            for (const AutoPaintVolume &volume : volumes) {
                if (m_cancel)
                    return;

                TriangleMesh local_triangle_mesh(volume.triangles);
                TriangleSelector selector(local_triangle_mesh);
                auto fins = fin_reach > 0. ? std::make_unique<TriangleSelector>(local_triangle_mesh) : nullptr;
                Transform3d transform_no_translate = volume.transform;
                transform_no_translate.translation() = Vec3d::Zero();
                const Vec3f down = (volume.transform.linear().inverse() * (-Vec3d::UnitZ())).cast<float>().normalized();
                const Eigen::Matrix3d normal_transform = volume.transform.linear().inverse().transpose();
                const float dot_limit = std::cos(threshold_rad);

                for (size_t face_idx = 0; face_idx < volume.triangles.indices.size(); ++face_idx) {
                    if (m_cancel)
                        return;
                    const stl_triangle_vertex_indices &face = volume.triangles.indices[face_idx];
                    // Match support generation's inclusive threshold. Exact-angle test
                    // facets (for example a 15 degree overhang with a 15 degree
                    // painter threshold) must not disappear due to strict comparison
                    // or floating-point rounding.
                    const Vec3d normal = (normal_transform * its_face_normal(volume.triangles, face).cast<double>()).normalized();
                    if (fins && fin_anchors.size() < 64 && std::abs(normal.z()) <= 1e-5 &&
                        !visit_support_spots(volume.triangles, face, volume.transform, spot_radius, m_cancel, [&](const Vec3f &local_point) {
                            if (fin_anchors.size() >= 64) return true;
                            const Vec3f point = (volume.transform * local_point.cast<double>()).cast<float>();
                            if (std::any_of(fin_anchors.begin(), fin_anchors.end(), [&](const Vec2f &anchor) {
                                    return (point.head<2>() - anchor).squaredNorm() < fin_spacing * fin_spacing;
                                }) || !support_fin_paint_candidate(point, normal, fin_reach, meshes, m_cancel)) return true;
                            const Vec3f view = (volume.transform.linear().inverse() * normal).cast<float>().normalized();
                            auto cursor = std::make_unique<TriangleSelector::Sphere>(local_point, local_point + view,
                                spot_radius, volume.transform, TriangleSelector::ClippingPlane{});
                            fins->select_patch(int(face_idx), std::move(cursor), EnforcerBlockerType::FIN_SUPPORT,
                                transform_no_translate, true, 0.1f, -normal.cast<float>());
                            fin_anchors.emplace_back(point.head<2>());
                            return true;
                        })) return;
                    if (fin_only || normal.dot(-Vec3d::UnitZ()) < dot_limit - 1e-6f)
                        continue;

                    if (!visit_support_spots(volume.triangles, face, volume.transform, spot_radius, m_cancel, [&](const Vec3f &local_point) {
                        if (m_cancel)
                            return false;
                        const Vec3f world_point = (volume.transform * local_point.cast<double>()).cast<float>();
                        if (has_close_vertical_support(world_point, meshes, supported_gap))
                            return true;

                        const auto paint_type = support_contact_is_interior(world_point, meshes, m_cancel) ?
                            EnforcerBlockerType::TREE_SUPPORT : EnforcerBlockerType::NORMAL_SUPPORT;
                        if (m_cancel)
                            return false;
                        auto cursor = std::make_unique<TriangleSelector::Sphere>(
                            local_point, local_point - down, spot_radius, volume.transform,
                            TriangleSelector::ClippingPlane{});
                        selector.select_patch(int(face_idx), std::move(cursor), paint_type,
                            transform_no_translate, true, 89.99f);
                        return true;
                    })) return;
                }
                // Overhang contacts take precedence over automatic stabilizing
                // fins; both yield to all existing manual paint and blockers.
                if (fins) retain_existing_support_paint(*fins, selector.serialize());
                auto &combined = fins ? *fins : selector;
                retain_existing_support_paint(combined, volume.existing_paint);
                result.emplace_back(combined.serialize());
            }

            if (m_cancel)
                return;
            {
                std::lock_guard<std::mutex> lock(m_mutex);
                m_auto_paint_result = std::move(result);
            }
        } catch (const std::exception &e) {
            BOOST_LOG_TRIVIAL(error) << __FUNCTION__ << ": automatic support painting failed: " << e.what();
            m_auto_paint_failed = true;
        } catch (...) {
            BOOST_LOG_TRIVIAL(error) << __FUNCTION__ << ": automatic support painting failed with an unknown error";
            m_auto_paint_failed = true;
        }
        m_auto_paint_running = false;
        m_auto_paint_ready = true;
    });
    m_parent.set_as_dirty();
}

void GLGizmoFdmSupports::apply_auto_paint_result()
{
    if (!m_auto_paint_ready.exchange(false))
        return;
    if (m_thread.joinable())
        m_thread.join();

    if (m_auto_paint_failed.exchange(false)) {
        MessageDialog dialog(wxGetApp().plater(),
            _L("Automatic support painting failed while analyzing the model."),
            _L("Automatic painting"), wxOK | wxICON_ERROR);
        dialog.ShowModal();
        return;
    }

    ModelObject *mo = m_c->selection_info()->model_object();
    if (mo == nullptr || mo->id() != m_auto_paint_object_id)
        return;

    std::vector<TriangleSelector::TriangleSplittingData> result;
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        result = std::move(m_auto_paint_result);
    }
    if (result.size() != m_triangle_selectors.size()) {
        BOOST_LOG_TRIVIAL(error) << __FUNCTION__ << ": volume count changed while automatic support painting was running";
        return;
    }

    const int instance_idx = m_parent.get_selection().get_instance_idx();
    if (instance_idx < 0 || instance_idx >= int(mo->instances.size())) return;
    size_t input_idx = 0;
    for (const ModelVolume *volume : mo->volumes) {
        if (!volume->is_model_part()) continue;
        if (input_idx >= m_auto_paint_inputs.size() || input_idx >= m_triangle_selectors.size()) return;
        const AutoPaintInput &input = m_auto_paint_inputs[input_idx];
        const Transform3d transform = mo->instances[instance_idx]->get_matrix() * volume->get_matrix();
        if (volume->id() != input.volume_id || volume->mesh_ptr() != input.mesh ||
            volume->supported_facets.timestamp() != input.paint_timestamp ||
            !transform.matrix().isApprox(input.transform.matrix(), 0.) ||
            m_triangle_selectors[input_idx]->serialize() != input.paint) {
            BOOST_LOG_TRIVIAL(info) << "Automatic support painting result discarded because the model or paint changed during analysis";
            m_auto_paint_inputs.clear();
            return;
        }
        ++input_idx;
    }
    if (input_idx != m_auto_paint_inputs.size()) return;
    m_auto_paint_inputs.clear();

    for (size_t i = 0; i < result.size(); ++i) {
        m_triangle_selectors[i]->deserialize(result[i], true, EnforcerBlockerType::FIN_SUPPORT);
        m_triangle_selectors[i]->request_update_render_data(true);
    }
    update_model_object();
    m_parent.set_as_dirty();
}

//BBS: remove const
void GLGizmoFdmSupports::update_model_object()
{
    bool updated = false;
    ModelObject* mo = m_c->selection_info()->model_object();
    int idx = -1;
    for (ModelVolume* mv : mo->volumes) {
        if (! mv->is_model_part())
            continue;
        ++idx;
        updated |= mv->supported_facets.set(*m_triangle_selectors[idx].get());
    }

    if (updated) {
        const ModelObjectPtrs& mos = wxGetApp().model().objects;
        wxGetApp().obj_list()->update_info_items(std::find(mos.begin(), mos.end(), mo) - mos.begin());

        m_parent.post_event(SimpleEvent(EVT_GLCANVAS_SCHEDULE_BACKGROUND_PROCESS));
    }

    //BBS: invalid volume_support status
    invalid_support_volumes(true);
}

//BBS
void GLGizmoFdmSupports::update_from_model_object(bool first_update)
{
    m_fin_stroke_points.clear();
    wxBusyCursor wait;

    const ModelObject* mo = m_c->selection_info()->model_object();
    m_triangle_selectors.clear();
    //BBS: add timestamp logic
    m_volume_timestamps.clear();

    int volume_id = -1;
    m_palette_type = selected_support_config().opt_enum<SupportType>("support_type");
    m_paint_palette = support_paint_palette(m_palette_type);
    for (const ModelVolume* mv : mo->volumes) {
        if (! mv->is_model_part())
            continue;

        ++volume_id;

        // This mesh does not account for the possible Z up SLA offset.
        const TriangleMesh* mesh = &mv->mesh();
        m_triangle_selectors.emplace_back(std::make_unique<TriangleSelectorPatch>(*mesh, m_paint_palette));
        // Reset of TriangleSelector is done inside TriangleSelectorGUI's constructor, so we don't need it to perform it again in deserialize().
        m_triangle_selectors.back()->deserialize(mv->supported_facets.get_data(), false, EnforcerBlockerType::FIN_SUPPORT);
        m_triangle_selectors.back()->request_update_render_data();

        //BBS: add timestamp logic
        m_volume_timestamps.emplace_back(mv->supported_facets.timestamp());
    }

    //BBS: invalid volume_support status
    invalid_support_volumes(true);
}

PainterGizmoType GLGizmoFdmSupports::get_painter_type() const
{
    return PainterGizmoType::FDM_SUPPORTS;
}

DynamicPrintConfig GLGizmoFdmSupports::selected_support_config() const
{
    static const t_config_option_keys keys{"enable_support", "support_type", "support_style",
        "support_stabilizing_fins", "support_fin_length", "support_fin_gap", "support_fin_thickness", "support_fin_spacing",
        "support_fin_tab_spacing"};
    DynamicPrintConfig config;
    config.apply_only(wxGetApp().preset_bundle->prints.get_edited_preset().config, keys);
    const ModelObject *object = m_c->selection_info()->model_object();
    if (!object) return config;
    const auto &objects = wxGetApp().model().objects;
    const auto found = std::find(objects.begin(), objects.end(), object);
    if (found != objects.end()) {
        auto &plates = wxGetApp().plater()->get_partplate_list();
        const int plate_index = plates.find_instance(int(found - objects.begin()), m_c->selection_info()->get_active_instance());
        if (plate_index >= 0)
            if (const auto *plate_config = plates.get_plate(plate_index)->config())
                config.apply_only(*plate_config, keys);
    }
    config.apply_only(object->config.get(), keys);
    return config;
}

void GLGizmoFdmSupports::enable_support_for_object()
{
    ModelObject *object = m_c->selection_info()->model_object();
    if (!object) return;
    Plater::TakeSnapshot snapshot(wxGetApp().plater(), _u8L("Enable supports for this object"), UndoRedo::SnapshotType::GizmoAction);
    DynamicPrintConfig config = object->config.get();
    config.set_key_value("enable_support", new ConfigOptionBool(true));
    object->config.assign_config(config);
    const auto &objects = wxGetApp().model().objects;
    const auto found = std::find(objects.begin(), objects.end(), object);
    if (found != objects.end())
        wxGetApp().obj_list()->update_info_items(found - objects.begin());
    invalid_support_volumes(true);
    m_parent.post_event(SimpleEvent(EVT_GLCANVAS_SCHEDULE_BACKGROUND_PROCESS));
    m_parent.set_as_dirty();
}

EnforcerBlockerType GLGizmoFdmSupports::get_left_button_state_type() const
{
    return m_support_paint_type;
}

wxString GLGizmoFdmSupports::handle_snapshot_action_name(bool shift_down, GLGizmoPainterBase::Button button_down) const
{
    // BBS remove _L()
    wxString action_name;
    if (shift_down)
        action_name = ("Unselect all");
    else {
        if (button_down == Button::Left)
            action_name = m_support_paint_type == EnforcerBlockerType::NORMAL_SUPPORT ? _L("Paint normal support columns") :
                m_support_paint_type == EnforcerBlockerType::TREE_SUPPORT ? _L("Paint tree support branches") :
                m_support_paint_type == EnforcerBlockerType::FIN_SUPPORT ? _L("Paint stabilizing fin attachments") : _L("Enforce supports");
        else
            action_name = ("Block supports");
    }
    return action_name;
}

//BBS
void GLGizmoFdmSupports::init_print_instance()
{
    const PrintObject* print_object = NULL;
    PrintInstance print_instance = { 0 };
    const Print *print = m_parent.fff_print();

    if (!m_c->selection_info() || (m_print_instance.print_object))
    {
        //no selection or already got a print instance before
        return;
    }
    const ModelObject* model_object = m_c->selection_info()->model_object();
    int instance_index = m_c->selection_info()->get_active_instance();
    const ModelInstance* model_instance = model_object->instances[instance_index];

    //check the print
    if (!print)
    {
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",print invalid\n";
        return;
    }

    for (const PrintObject* object : print->objects())
    {
        if (object->model_object()->id() == model_object->id())
        {
            BOOST_LOG_TRIVIAL(trace) << __FUNCTION__ << ",found a PrintObject, id is" << model_object->id().id;
            print_object = object;
            break;
        }
    }

    //check the pring object
    if (!print_object)
    {
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",can not find a PrintObject\n";
        return;
    }

    //find the print instance
    for (const PrintInstance &instance : print_object->instances())
    {
        if (instance.model_instance->id() == model_instance->id())
        {
            BOOST_LOG_TRIVIAL(trace) << __FUNCTION__ << ",found a PrintInstance, id is" << model_instance->id().id;
            m_print_instance = instance;
            break;
        }
    }

    //check the pring object
    if (!m_print_instance.print_object)
    {
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",can not find a PrintInstance\n";
        return;
    }

    const PrintObjectConfig& config = m_print_instance.print_object->config();
    m_angle_threshold_deg = config.support_angle;
    m_is_tree_support = config.enable_support.value && is_tree(config.support_type.value);
    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",get support_angle "<< m_angle_threshold_deg<<", is_tree "<<m_is_tree_support;

    return;
}

void GLGizmoFdmSupports::invalid_support_volumes(bool invalid_step)
{
    std::unique_lock<std::mutex> lck(m_mutex);
    m_volume_valid = false;

    if ((invalid_step) && (m_edit_state == state_generating) && m_print_instance.print_object)
    {
        Print *print = m_print_instance.print_object->print();
        if (print) {
            BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << "cancel the print";
            print->cancel();
        }
    }
    m_edit_state = state_idle;
    lck.unlock();

    return;
}

bool GLGizmoFdmSupports::need_regenerate_support_volumes()
{
    if (!m_support_volume)
        return true;

    const ModelObject* mo = m_c->selection_info()->model_object();

    if (m_object_id != m_print_instance.print_object->id().id)
    {
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",object_id changed from " << m_object_id << " to " << m_print_instance.print_object->id().id << ", need to regenerate";
        return true;
    }

    int volume_id = -1;
    for (const ModelVolume* mv : mo->volumes) {
        if (! mv->is_model_part())
            continue;

        ++volume_id;
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",volume_id "<<volume_id<<", record_timestamp "<< m_volume_timestamps[volume_id]
                <<", current_timestamp "<<mv->supported_facets.timestamp();
        if (m_volume_timestamps[volume_id] != mv->supported_facets.timestamp())
        {
            return true;
        }
    }

    return false;
}

void GLGizmoFdmSupports::update_support_volumes()
{
    //PrintInstance m_print_instance = get_current_print_instance();

    if ((!m_print_instance.print_object))
    {
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",invalid param, m_volume_ready="<< m_volume_ready;
        return;
    }

    if (m_volume_valid || !need_regenerate_support_volumes())
    {
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",no need to regenerate support volume, return directly";

        std::unique_lock<std::mutex> lck(m_mutex);
        m_volume_ready = true;
        m_volume_valid = true;
        m_edit_state = state_ready;
        lck.unlock();
        return;
    }

    //generate_support_preview in async mode
    std::unique_lock<std::mutex> lck(m_mutex);
    m_volume_ready = false;
    //destroy previous support volume
    if (m_support_volume)
    {
        delete m_support_volume;
        m_support_volume = NULL;
    }
    lck.unlock();

    if (m_thread.joinable()) {
        //join the thread in ui thread
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << "try to join thread for 100 ms";
        auto ret = m_thread.try_join_for(boost::chrono::milliseconds(100));
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << "join thread returns "<<ret;
    }
    m_cancel = false;
    m_thread = create_thread([this]{this->run_thread();});
    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",created thread to generate support volumes";
    return;
}

void GLGizmoFdmSupports::run_thread()
{
    try {
        Print *print = m_print_instance.print_object->print();

        print->restart();
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",before generate_support_preview";
        m_print_instance.print_object->generate_support_preview();
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",after generate_support_preview";

        if (m_cancel)
        {
            BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ", cancelled";
            goto _finished;
        }

        std::unique_lock<std::mutex> lck(m_mutex);
        m_support_volume = new GLVolume(0.5f, 0.5f, 0.5f, 0.5f);
        //m_support_volume->is_support_part = true;
        m_support_volume->force_native_color = true;
        m_support_volume->set_render_color();
        lck.unlock();

        auto record_timestamp = [this]()
        {
            const ModelObject* mo = m_c->selection_info()->model_object();

            int volume_id = -1;
            for (const ModelVolume* mv : mo->volumes) {
                if (!mv->is_model_part())
                    continue;

                ++volume_id;
                m_volume_timestamps[volume_id] = mv->supported_facets.timestamp();
            }
        };

        if (m_cancel)
        {
            BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ", cancelled";
            goto _finished;
        }

        if (!m_print_instance.print_object->support_layers().size())
        {
            BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",no support layer found, update status to 100%\n";
            print->set_status(100, L("Support generated"));
            goto _finished;
        }
        GLModel::Geometry init_data;
        init_data.format = { GLModel::Geometry::EPrimitiveType::Triangles, GLModel::Geometry::EVertexLayout::P3N3 };
        for (const SupportLayer *support_layer : m_print_instance.print_object->support_layers())
        {
            for (const ExtrusionEntity *extrusion_entity : support_layer->support_fills.entities)
            {
                _3DScene::extrusionentity_to_verts(extrusion_entity, float(support_layer->print_z), m_print_instance.shift, init_data);
            }
        }
        m_support_volume->model.init_from(std::move(init_data));
        BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ", finished extrusionentity_to_verts, update status to 100%";
        print->set_status(100, L("Support generated"));
        
        record_timestamp();
    }
    catch (...) {
        BOOST_LOG_TRIVIAL(error) << __FUNCTION__ << ",exception catched, mostly cancelling from gui!";
        //wxTheApp->OnUnhandledException();
    }

_finished:
    std::unique_lock<std::mutex> lck(m_mutex);
    if (m_edit_state == state_generating)
        m_edit_state = state_ready;

    lck.unlock();
    m_parent.set_as_dirty();
    m_parent.post_event(SimpleEvent(wxEVT_PAINT));
    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ", finished all";
    return;
}

void GLGizmoFdmSupports::generate_support_volume()
{
    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",before finalize_geometry";

    std::unique_lock<std::mutex> lck(m_mutex);
    m_volume_ready = true;
    m_volume_valid = true;
    m_object_id = m_print_instance.print_object->id().id;
    lck.unlock();

    BOOST_LOG_TRIVIAL(info) << __FUNCTION__ << ",finished finalize_geometry";
}

} // namespace Slic3r::GUI
