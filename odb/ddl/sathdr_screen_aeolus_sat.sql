//
//-- ODB/SQL file 'sathdr_screen_aeolus_sat.sql'
//
//   Created: 31-Jan-2008
//   Last updated: 12-Feb-2008
//

READONLY;

SET $kset = 0;

CREATE VIEW sathdr_screen_aeolus_sat AS
  SELECT seqno,                        // r/o; MUST BE FIRST
         sonde_type,                   // r/o; MUST BE SECOND
         aeolus_hdr.offset READONLY,
         aeolus_hdr.len    READONLY,
  FROM   index, hdr, sat
  WHERE	 kset = $kset
;
