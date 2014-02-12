//
//-- ODB/SQL file 'ralt_robhdr_1.sql'
//
//   Last updated:  11-Jul-2011
//

CREATE VIEW ralt_wam AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
         obstype,                      // r/o
         codetype,                     // r/o
         date,                         // r/o
         time,                         // r/o
         varno,                        // r/o
         obsvalue,                     // r/o
         biascorr,                     // r/o
         obs_error,                    // r/o
         satellite_identifier,         // r/o
         fg_depar,                     // possibly updated
         an_depar,                     // possibly updated
         gp_number                     // r/o
  FROM   hdr, sat, body, errstat
  WHERE         obstype = $ralt
;
