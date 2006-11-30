//
//-- ODB/SQL file 'mkglobstab.sql'
//
//   Last updated:  05-Jul-2002
//

READONLY;

CREATE VIEW mkglobstab AS
  SELECT seqno,tslot, 
         obstype,
         codetype,
         insttype,
         retrtype,
         areatype,
	     abnob, mapomm,
         lat, lon, trlat, trlon, limb_azimuth,
    FROM index, hdr
 ORDERBY tslot, seqno
;
