//
// Table Definition: satob table
//
-- The following depends on RTTOV, so watch for it!
SET $mx_satob_weight = 43;

CREATE TABLE satob AS (
  comp_method pk1int,                   // CLOUD MOTION COMP. METHOD
  instdata pk1int,                      // INS. DATA USED IN PROC.
  dataproc pk1int,                      // DATA PROC. TECHNIQUE USED
  QI[3] pk1int,                         // Quality indicators
  segment_size_x pk9real,               // RESOLUTION, x-direction
  segment_size_y pk9real,               // RESOLUTION, y-direction
  chan_freq pk9real,                    // Satellite Channel Centre Frequency [Hz] (02197) for subtype=87 only
  tb pk9real,                           // Coldest cluster temperature
  t pk9real,                            // Temperature at SATOB p
  shear pk9real,                        // Diff. in speed 50hPa above/below
  t200 pk9real,                         // 200 hPa temperature
  t500 pk9real,                         // 500 hPa temperature
  top_mean_t pk9real,                   // Mean temperature between 80 hPa & p
  top_wv pk9real,                       // Integrated WV above p
  dt_by_dp pk9real,                     // Diff in temp. 50hPa above/below
  p_best pk9real,                       // "Best fit" pressure
  u_best pk9real,                       // U at "best fit" pressure
  v_best pk9real,                       // V at "best fit" pressuree
  dd_best pk9real,                      // wind direction at "best fit" pressure
  ff_best pk9real,                      // wind speed at "best fit" pressure
  p_old pk9real,                        // Originally assigned pressure
  u_old pk9real,                        // U at old pressure
  v_old pk9real,                        // V at old pressure
  weight[$mx_satob_weight] pk9real,     // Weight for obs operator (note hardwiring - see jpmx_satob_weight in module parcma)
  height_assignment_method pk1int,      // Height assignment method ( bufr code table 002231)
  tracer_correlation_method pk1int,     // Tracer correlation method( bufr code table 002232)
  land_sea pk1int,                      // Land/sea qualifier( bufr code table 008012)
);

