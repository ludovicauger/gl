//
//-- ODB/SQL file 'sathdr_screen_aeolus_1b.sql'
//
//   Created:  2-Feb-2005
//   Last modified: 27-Apr-2010
//

READONLY;
SET $kset = 0;
CREATE VIEW sathdr_screen_aeolus_1b AS
  SELECT seqno,                  // r/o; MUST BE FIRST
         sonde_type,             // r/o; MUST BE SECOND
         azimuth@aeolus_1b       READONLY,
         channel       READONLY,
         aeolus_bin1b  READONLY,
         aeolus_meas   READONLY,
         lat@aeolus_1b READONLY, // distinct from lat@hdr
         lon@aeolus_1b READONLY, // distinct from lon@hdr
         altitude      READONLY,
         aocs_los_veloc       READONLY,
         scat_ratio           READONLY,
         mie_ref_pulse[1:$NUMAEOLUSSPECTROM]  READONLY,
         raya_refpulse        READONLY,
         rayb_refpulse        READONLY,
         mie_meas_data[1:$NUMAEOLUSSPECTROM]  READONLY,
         mie_usefulsig        READONLY,
         raya_usefulsig       READONLY,
         rayb_usefulsig       READONLY,
         msbininvalid         READONLY,
         mie_snr              READONLY,
         raya_snr             READONLY,
         rayb_snr             READONLY,
  FROM index, hdr, sat, aeolus_hdr, aeolus_1b
  WHERE ( ( kset = $kset ) AND ( sonde_type@hdr = 1 ) )
;
