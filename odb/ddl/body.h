//
// Table Definition: body table
//
CREATE TABLE body AS (
  entryno               pk1int,                      // ENTRY SQ. NO. 
  obsvalue              pk9real,                     // OBSERVED VARIABLE
  varno                 pk1int,                      // VARIABLE NUMBER
  vertco_type           pk1int,                      // VERTICAL COORDINATE TYPE
  vertco_reference_1    pk9real,                     // VERTICAL COORDINATE REFERENCE 1
// vertco_reference_2 to be cleaned; contained many thing but rarely vertical coordinate reference 2...
  vertco_reference_2    pk9real,                     // VERTICAL COORDINATE REFERENCE 2

// DATUM flags
  datum_anflag          DATUM_FLAG_t,                // OBSERVATION FLAGS
  datum_status          TYPEOF(report_status@hdr),   // New feature; equivalent to old def : "status STATUS_t"
  datum_event1          DATUM_EVENT1_t,              // OBSERVATION EVENTS (PART 1)
  datum_rdbflag         DATUM_RDBFLAG_t,             // OBSERVATION FLAGS (RDB)
#ifdef ECMA
  datum_blacklist       DATUM_BLACKLIST_t,           // OBSERVATION BLACKLIST EVENTS
  datum_event2          DATUM_EVENT2_t,              // DATUM EVENTS (PART 2) WORD POS.
#endif //* ECMA *//


  varbc_ix              pk1int,                      // VarBC group index
  biascorr              pk9real,                     // RADIANCE BIAS CORRECTION
  biasctrl              pk9real,                     // VARIATIONAL BIAS CORRECTION


// Will be removed; so please clean IFS code accordingly!
  aux[$NUMAUX]          pk9real,                     // Auxiliary obsvalues; 

// For conventional only
#ifdef ECMA
  ppcode                pk1int,                      // PRESSURE CODE
  level                 LEVEL_t,                     // PILOT LEVEL ID.
#endif //* ECMA *//

  an_depar              pk9real,                     // OBSERVED MINUS ANALYSED VALUE
  fg_depar              pk9real,                     // OBSERVED MINUS FIRST GUESS VALUE
  qc_a                  pk9real,                     // VAR QC prior probability of gross error (by variable and obstype) 
  qc_l                  pk9real,                     // VAR QC width of the distribution
  qc_pge                pk9real,                     // VAR QC a posteriori probability of gross error
 
  fc_sens_obs           pk9real,                     // forecast sensitivity to the observations
  an_sens_obs           pk9real,                     // analysis sensitivity to the obs

// The following entries will be moved into @radiance_body-table, or similar...
// but first we must clarify the content of these ODB columns...
  cld_fg_depar          pk9real,                     //  FG departure for cloudy radiances
  rank_cld              pk9real,                     // TO be CLEANED... channel ranking for cloud detection for AIRS and IASI only.
  surfemiss             pk9real,                     //  surface emissivity
  tausfc                pk9real,                     // surface transmittance for blacklisting ?? always 0 or NULL at ECMWF

// csr_pclear to be used for geos instead of press_rl
//  csr_pclear            pk9real,                     //  percentage of clear pixels in mean CSR

// GNSSRO to be moved in gnssro table (see gnssro.h) you see that we need a gnssro table...
  obs_dndz              pk9real,                     // Vertical gradient of refractivity (dN/Dz in m-1) from the observation
  obs_refractivity      pk9real,                     // Refractivity observation
  bg_dndz               pk9real,                     // Vertical gradient of refractivity (dN/Dz in m-1) from the background
  bg_refractivity       pk9real,                     // Refractivity from the background
  bg_layerno            pk9real,                     // Background layer number in which the observation is found (1=layer
                                                     // immediately above the surface
  obs_tvalue            pk9real,                     // observed temperature
  obs_zvalue            pk9real,                     // observed geopotential height
  bg_tvalue             pk9real,                     // background temperature
// END GNSSRO

#ifdef CANARI
  mf_vertco_type        pk1int,                      // vertical coordinate type
  mf_log_p              pk9real,                     // pressure used in CANARI (Log P)
  mf_stddev             pk9real,                     // obs. std dev at bottom layer
#endif //* CANARI *//

// for resat data only
  nlayer                pk1int,                      // layer number used in reo3 varbc  

// For ensemble data assimilation. We would need to switch as this column is not useful elsewhere.
  enda_count            pk1int,                      // Number of enda-members active for this body-entry
);

