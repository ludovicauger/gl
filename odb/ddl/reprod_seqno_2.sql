//
//-- ODB/SQL file 'reprod_seqno_2.sql'
//
//   Last updated:  17-Oct-2001
//

SET $tslot = -1;

READONLY;

CREATE VIEW reprod_seqno_2 AS
  SELECT seqno UPDATED, // The only time seqno is updated ?
//       obstype, obschar.codetype, // These MUST be be in this order here
         obstype, codetype, // These MUST be be in this order here
         timeslot, date, time,
         lat, lon
    FROM timeslot_index, index, hdr
   WHERE (timeslot = $tslot OR $tslot = -1)
// ORDER BY timeslot, obstype, obschar.codetype, date, time, lat, lon
   ORDER BY timeslot, obstype, codetype, date, time, lat, lon
;
