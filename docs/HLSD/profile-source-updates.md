# Profile source updates

The daily check and an installation are separate operations. An enabled
source remembers the last installed profile revision and the last profile
revision offered. A successful check records the latter **before** prompting.
Declining or failing an import therefore does not produce a prompt on every
startup. A manual sync is still available. An empty installation history
establishes a silent baseline, and only a successful import advances the
installed revision.

For a GitHub repository, the latest relevant commit is a cache key. When it
changes, the importer compares a sorted manifest of compatible paths and
their blob IDs using the same source layout and extension filters as import.
Changes outside that manifest do not warrant an update. An accepted offer
selects the corresponding immutable archive. When migrating from a stored
commit ID, a historical tree permits the same comparison. If the commit no
longer exists, a verified current tree serves as a silent baseline. Other
network failures and incomplete trees do not replace a valid baseline.

For direct downloads, a strong, unchanged HTTP ETag can skip a content
probe. Otherwise INI contents or the selected uncompressed archive entries
determine the revision, not ZIP metadata or timestamps. Automatic probes
are bounded (32 MiB archive, 50,000 entries, 8 MiB per profile, 64 MiB total
selected profile data). An unverifiable result cannot offer an update.

The GUI rechecks source identity and preferences on completion and after
the modal prompt. Manual sync or an edit can supersede an in-flight result.
Stealth mode suppresses background checks; standalone G-code viewing does
not start them.
