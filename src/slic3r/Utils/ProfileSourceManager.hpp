#pragma once

#include <functional>
#include <cstddef>
#include <string>
#include <vector>

namespace Slic3r {

class AppConfig;

struct ProfileSource
{
    enum class Format { Orca, Prusa };

    std::string id;
    std::string name;
    std::string url;
    Format      format {Format::Prusa};
    long long   last_check {0};
    long long   last_sync {0};
    bool        enabled {false};
    std::string revision;       // Last successfully installed revision.
    std::string seen_revision;  // Baseline or last offer, including declined updates.
    std::string seen_commit;    // Cache key for seen_revision: Git commit or tagged HTTP ETag.

    bool same_source(const ProfileSource &other) const;
    bool matches_request(const ProfileSource &request) const;
};

struct ProfileSourceSyncResult
{
    size_t      printers {0};
    size_t      filaments {0};
    size_t      processes {0};
    size_t      skipped_options {0};
    std::string revision;
    std::string error;

    bool success() const { return error.empty(); }
};

struct ProfileSourceUpdateResult
{
    std::string revision;
    std::string commit;
    std::string error;
    std::string migrated_revision; // Content fingerprint of a legacy installed Git commit.

    void set_legacy_revision(std::string fingerprint, unsigned http_status);
};

// Stores source definitions in AppConfig and installs each source into its own
// local preset bundle. Imported preset names are qualified by source (and by
// vendor for native repositories), preventing name-based preset lookup from
// confusing otherwise identical profiles from different upstreams. This
// ownership boundary also makes source removal safe: user presets and presets
// installed by another source are never touched.
class ProfileSourceManager
{
public:
    using CancelFn = std::function<bool()>;

    explicit ProfileSourceManager(AppConfig &config);

    std::vector<ProfileSource> sources() const;
    void                       set_sources(const std::vector<ProfileSource> &sources);
    void                       add(const ProfileSource &source);
    bool                       remove(const std::string &id, std::string &error);
    static ProfileSourceUpdateResult check_for_update(const ProfileSource &source, const CancelFn &cancel = {});
    ProfileSourceSyncResult    sync(const ProfileSource &source, bool save_result = true, const CancelFn &cancel = {});
    std::vector<ProfileSource> stale_enabled_sources(long long max_age_seconds = 24 * 60 * 60) const;

    static std::vector<ProfileSource> prusa_sources();
    static std::vector<ProfileSource> default_sources();
    static std::string                make_id(const std::string &name, const std::string &url);
    static bool                       has_update(const ProfileSource &source, const std::string &remote_revision);
    static std::string                github_profile_revision(ProfileSource::Format format, const std::string &tree_json);
    static std::string                direct_profile_revision(const ProfileSource &source, const std::string &body,
                                                               const CancelFn &cancel = {});
    static bool                       record_check(ProfileSource &source, const ProfileSourceUpdateResult &result, long long now);
    static void                       record_sync(ProfileSource &source, const std::string &revision, long long now);
    // Converts an extracted PrusaSlicer/SuperSlicer profile tree. Public so
    // conversion can be regression-tested without network access.
    static ProfileSourceSyncResult    convert_prusa_profiles(const std::string &input_root,
                                                              const std::string &output_root,
                                                              const std::string &source_namespace = {},
                                                              const CancelFn &cancel = {});
    static ProfileSourceSyncResult    convert_orca_profiles(const std::string &input_root,
                                                             const std::string &output_root,
                                                             const std::string &source_id,
                                                             const std::string &source_name,
                                                             const CancelFn &cancel = {});

private:
    AppConfig &m_config;
    std::string m_user;
};

} // namespace Slic3r
