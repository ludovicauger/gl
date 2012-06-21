//
//-- ODB/SQL file 'ssa_robhdr_snow.sql'
//
//   Last updated:  31-Jan-2000
//

CREATE VIEW ssa_robhdr_snow AS // SSA-analysis (snow only); ROBHDR-part
  SELECT seqno,              // r/o; Must become first
         body.len,           // r/o
         date, time,         // r/o
         obstype, obschar,   // r/o
         status, rdbflag,    // r/o
         lat, lon, statid, stalt  // r/o
    FROM hdr
   WHERE obstype = $synop
;
