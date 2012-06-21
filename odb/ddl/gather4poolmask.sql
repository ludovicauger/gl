//
//-- ODB/SQL file 'gather4poolmask.sql'
//
//   Last updated:  15-Jul-2002
//

READONLY;

CREATE VIEW gather4poolmask AS
//SELECT DISTINCT tslot, obstype, obschar.codetype, sensor
  SELECT DISTINCT tslot, obstype, codetype, sensor
        ,bufrtype, subtype, satinst
    FROM index, hdr
 //ORDERBY tslot, obstype, obschar.codetype, sensor
 ORDERBY tslot, obstype, codetype, sensor
        ,bufrtype, subtype, satinst
;
