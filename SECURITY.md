# Security policy

## Supported versions

Security fixes are applied to the current `main` branch and, once releases are
published, to the latest released version. Older prerelease snapshots may not
receive backports.

## Reporting a vulnerability

Please do not disclose a suspected vulnerability in a public issue. Use
GitHub's private vulnerability reporting flow from the repository's
**Security** tab. If that option is unavailable, contact a repository
maintainer privately through the contact details on their GitHub profile and
include “ThetaVerse security” in the subject.

Include the affected version or commit, a minimal reproduction, the likely
impact, and any suggested mitigation. Remove sample data, credentials, access
tokens, and identifying information before sending a report.

Relevant security boundaries include loading saved ThetaVerse objects,
extracting downloaded databases, constructing external-tool commands, and
handling paths supplied by callers. Reports about an upstream bioinformatics
tool or reference database should also be sent to that upstream project when
the issue is not introduced by ThetaVerse.
