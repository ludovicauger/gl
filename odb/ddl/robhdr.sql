//
//-- ODB/SQL file 'robhdr.sql'
//
//   Last updated:  07-Nov-2002
//

READONLY; // .. except where  UPDATED qualifier was found

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW robhdr AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm, maptovscv,     // r/o
         sensor,                       // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         codetype,                     // r/o
         instrument_type,                     // r/o
         retrtype  UPDATED,            // r/o
         areatype,                     // r/o
         date, time,                   // r/o
         stalt  UPDATED,               // possibly updated (in ECMA)
         statid,                       // r/o
         orography,                       // r/o
         snow_depth,                   // r/o
         lat, lon,                     // r/o
         report_status@hdr UPDATED,    // used only by all-sky 
         report_event1@hdr UPDATED,    // used only by all-sky 
  FROM   timeslot_index, index, hdr, modsurf
  WHERE	 (($tslot == -1 AND timeslot@timeslot_index > 0) OR
(timeslot@timeslot_index == $tslot))
    AND  kset = $kset
  ORDERBY seqno
;
