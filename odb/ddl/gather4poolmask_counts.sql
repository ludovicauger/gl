//
//-- ODB/SQL file 'gather4poolmask_counts.sql'
//
//   Last updated:  15-Jul-2002
//

READONLY;

SET $tslot = -1;

CREATE VIEW gather4poolmask_counts AS
// SELECT tslot, obstype, obschar.codetype, sensor
   SELECT tslot, obstype, codetype, sensor
         ,bufrtype, subtype, satinst
  	     ,body.len
    FROM index, hdr
// ORDERBY tslot, obstype, obschar.codetype, sensor
   ORDERBY tslot, obstype, codetype, sensor
        ,bufrtype, subtype, satinst
;
