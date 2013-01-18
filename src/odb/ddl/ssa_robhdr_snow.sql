//
//-- ODB/SQL file 'ssa_robhdr_snow.sql'
//
//   Last updated:  17-May-2002
//

READONLY;

CREATE VIEW ssa_robhdr_snow AS // SSA-analysis (snow only); ROBHDR-part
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
         orography UPDATED,     // possibly updated
         lat, lon, statid, stalt  // r/o
    FROM hdr, modsurf
   WHERE obstype = $synop
   AND ( codetype = $synop_land OR codetype = $synop_land_auto OR codetype = $add_land_surface )
;
