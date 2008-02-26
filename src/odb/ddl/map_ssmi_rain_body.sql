//
//-- ODB/SQL file 'map_ssmi_rain_body.sql'
//
//   Last updated:  18-May-2004
//

UPDATED;

CREATE VIEW map_ssmi_rain_body AS
  SELECT varno, vertco_type, // all updated
  FROM   hdr, body
  WHERE	 bufrtype = 12
    AND  subtype  = 127
    AND  (sensor = 6 OR sensor = 10 OR sensor = 9 OR sensor = 17)
;
