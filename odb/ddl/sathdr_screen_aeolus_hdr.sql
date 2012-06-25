//
//-- ODB/SQL file 'sathdr_screen_aeolus_hdr.sql'
//
//   Created:  2-Feb-2005
//   Last updated: 06-Nov-2008
//

READONLY;
SET $kset = 0;
CREATE VIEW sathdr_screen_aeolus_hdr AS
  SELECT seqno,                        // r/o; MUST BE FIRST
         sonde_type,                   // r/o; MUST BE SECOND
         aeolus_1b.offset        READONLY,
         aeolus_1b.len           READONLY,
         aeolus_auxmet.offset    READONLY,
         aeolus_auxmet.len       READONLY,
         aeolus_2b.offset        READONLY,
         aeolus_2b.len           READONLY,
         aeolus_hdr_cal.offset   READONLY,
         aeolus_hdr_cal.len      READONLY,
         aeolus_hdrflag          READONLY,
         productname[1:8]   READONLY,
         geoid_seprtn       READONLY,
         mie_gwdhls         READONLY,
         mie_gwdhlswt       READONLY,
         ray_gwdhls         READONLY,
         ray_gwdhlswt       READONLY,
         laser_wavlen       READONLY,
         mie_errquant[1:3]  READONLY,
         ray_errquant[1:4]  READONLY,
         tripod_corrn[1:16] READONLY,
         mie_calib_valid                READONLY,
         mie_msmnsens       READONLY,
         mie_mszrfreq       READONLY,
         mie_msrspesd       READONLY,
         mie_rpmnsens       READONLY,
         ray_calib_valid                READONLY,
         ray_msmnsens       READONLY,
         ray_mszrfreq       READONLY,
         ray_msrspesd       READONLY,
         ray_rpmnsens       READONLY,
         dem_int_lat        READONLY,
         dem_int_lon        READONLY,
         dem_int_alt        READONLY,
  FROM index, hdr, sat, aeolus_hdr
  WHERE ( ( kset = $kset ) AND ( sonde_type@hdr = 1 ) )
//
;
