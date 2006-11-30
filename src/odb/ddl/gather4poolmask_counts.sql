//
//-- ODB/SQL file 'gather4poolmask_counts.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY;

CREATE VIEW gather4poolmask_counts AS
   SELECT tslot, obstype, codetype, sensor
         ,bufrtype, subtype, satinst
  	 ,body.len
     FROM index, hdr
  ORDERBY tslot, obstype, codetype, sensor
         ,bufrtype, subtype, satinst
;
