# A dependency update can reuse a review of different build code

`recorded_reviews` and `cmd_audit` in `dev/kache-input-audit` match by package name, role and read categories. A new version that reads a different file can still match `files` and inherit the previous review. The record includes the version, but the review key omits it.

## Resolution and verification

Bind carried reviews to the inspected code or source identity. Verify two versions of one package with the same read category and different inputs. The changed code must require review.
