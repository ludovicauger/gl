//
//-- ODB/SQL file 'numpool_radar.sql'
//
//   Last updated:  21-May-2008
//

READONLY;

CREATE VIEW numpool_radar AS
  SELECT DISTINCT procid 
  FROM index,hdr
  WHERE obstype = $radar
  ORDERBY procid
;
