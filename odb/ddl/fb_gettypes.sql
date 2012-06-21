//
//-- ODB/SQL file 'fb_gettypes.sql'
//
//   Last updated:  12-Oct-2001
//

READONLY;

CREATE VIEW fb_gettypes AS
  SELECT DISTINCT subtype, bufrtype, satinst
    FROM hdr
;
