//
//-- ODB/SQL file 'sathdr_screen_aeolus_hdr.sql'
//
//   Created:  2-Feb-2005
//   Last updated: 11-Mar-2008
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
  FROM index, hdr, sat, aeolus_hdr
  WHERE ( kset = $kset )
//  FROM aeolus_hdr
//
//  WHERE ( ( kset = $kset ) AND ( sonde_type@hdr = 1 ) )
;
