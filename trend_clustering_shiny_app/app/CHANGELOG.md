# English edition : change log

- Translated UI, plot titles, messages, table labels and documentation; retained original CSV keys and geographic proper names.
- Removed runtime package installation; added explicit library calls for dependency discovery and a separate installation script.
- Added English label mapping, basic styling, input validation, adaptive k range, and guards for missing GMM output.
- Reset seed per analysis; added a policy-oriented descriptive profile without changing clustering input.
- Expanded ARI color scale to [-1, 1]; removed hard-coded study period from the slope output title.
- Preserved original dataset byte-for-byte. No imputation.
- Original algorithm definitions and bootstrap settings retained. No claim of exact numerical equivalence: seed reset and error handling can affect behavior.
- Static source inspection only: R is not installed in the preparation environment. R parsing, package compatibility, full numerical execution, browser rendering and hosting deployment remain unverified.

## Reviewer edition

Fixed bundled column mapping, shortened navigation, improved contrast and spacing, added visible run status and targeted validation messages, and explicitly fixed PAM bootstrap candidate k via krange. Runtime verification remains pending.
