# Detector for R's `$` partial matching on optional list fields (a field
# added to a shared object can be silently hijacked by a `$` read that
# expects absence). Enabled 2026-08-18 with a clean suite, so any partial
# match warning appearing in test output is a regression.
options(warnPartialMatchDollar = TRUE)
