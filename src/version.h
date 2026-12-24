#ifndef SHG_VERSION_H
#define SHG_VERSION_H

// Simulation engine build id (legacy XML <VERSION> and get_shg_core_version()).
// Bump when engine behavior changes; not the CRAN package version (see DESCRIPTION).
#define SHG_CORE_VERSION "6.8.0"

// getConfig()/useConfig() list format. 1.1 added legacy_rng_streams; 1.0 configs
// without it load with legacy_rng_streams = TRUE.
#define SHG_CONFIG_VERSION "1.1"

#endif // SHG_VERSION_H

