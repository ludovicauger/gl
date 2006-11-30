//
//-- ODB/SQL file 'conventional_robhdr_1.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

CREATE VIEW conventional_robhdr_1 AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
         body.len  READONLY,           // r/o
         obstype,                      // r/o
         codetype,                     // possibly updated (in ECMA)
         insttype,                     // possibly updated (in ECMA)
         retrtype,                     // possibly updated (in ECMA)
         areatype,                     // possibly updated (in ECMA)
         rdbflag,                      // possibly updated (in ECMA)
         status,                       // possibly updated (in ECMA)
         event1,                       // possibly updated (in ECMA)
         event2,                       // possibly updated (in ECMA)
         date,                         // r/o
         time,                         // r/o
         sonde_type@hdr,               // r/o
         station_type@hdr,             // r/o
         lat, lon,                     // r/o
         statid,                       // r/o
         stalt,                        // r/o
         anemoht,                      // possibly updated (in ECMA)
         baroht,                       // possibly updated (in ECMA)
  FROM   timeslot_index, index, hdr
  WHERE  obstype IN ($synop, $airep, $dribu, $temp, $pilot, $paob)
    AND	 (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
