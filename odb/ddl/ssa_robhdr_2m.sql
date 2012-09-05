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
         codetype,          // r/o
         instrument_type,    // r/o
         retrtype,     // r/o
         areatype,          // r/o
         report_rdbflag,            // r/o
         report_status UPDATED,     // possibly updated
         report_event1 UPDATED,     // possibly updated
         report_event2 UPDATED,     // possibly updated
         lat, lon, statid, stalt  // r/o
    FROM hdr
   WHERE ( (reportype >= 16001 AND reportype <= 16009 ) OR reportype == 16019 
            OR reportype == 16020 OR reportype == 16022 OR reportype == 16023 
            OR reportype == 16024 )
;
