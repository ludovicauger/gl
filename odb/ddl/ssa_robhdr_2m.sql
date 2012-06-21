//
//-- ODB/SQL file 'ssa_robhdr_2m.sql'
//
//   Last updated:  17-May-2002
//


READONLY;

CREATE VIEW ssa_robhdr_2m AS // SSA-analysis (2m analyses); ROBHDR-part
  SELECT seqno,              // r/o; Must become first
         body.len,           // r/o
         date, time,         // r/o
         obstype,            // r/o
//       obschar,            // r/o
         codetype,          // r/o
         insttype,    // r/o
         retrtype,     // r/o
         areatype,          // r/o
         rdbflag,            // r/o
         status UPDATED,     // possibly updated
         event1 UPDATED,     // possibly updated
         event2 UPDATED,     // possibly updated
         modoro UPDATED,     // possibly updated
         lat, lon, statid, stalt  // r/o
    FROM hdr
   WHERE (obstype = $synop OR
          obstype = $dribu OR
          obstype = $temp)
;
