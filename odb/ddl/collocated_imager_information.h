//
// Table Definition: collocated_imager_information tables
//
// For collocated_imager_information only - these ODB attributes are not used in IFS (table not loaded) but
// can be used to post-process IASI data
//
CREATE TABLE collocated_imager_information AS (
  avhrr_mean_ir pk9real,                // Mean AVHRR Ch 5 radiances in FOV
  avhrr_stddev_ir pk9real,              // Std. Dev. of AVHRR Ch 5 radiances in FOV
  avhrr_num_clusters pk9real,           // Number of AVHRR clusters FOV

  avhrr_mean_vis pk9real,               // Mean AVHRR Ch 1 radiances in FOV
  avhrr_stddev_vis pk9real,             // Std. Dev. of AVHRR Ch 1 radiances in FOV
  avhrr_max_cluster pk9real,            // Fractional size of maximum AVHRR Cluster (IASI)
  avhrr_coldest_cluster_ir pk9real,     // Mean AVHRR Ch 5 radiances for coldest cluster
  avhrr_warmest_cluster_ir pk9real,     // Mean AVHRR Ch 5 radiances for warmest cluster
  avhrr_largest_cluster_ir pk9real,     // Mean AVHRR Ch 5 radiances for largest cluster
// For iasi only (filled in bufr)
  provider_qc pk1int,                   // QC as determined by data provider
);

