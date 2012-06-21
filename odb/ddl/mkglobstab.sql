//
//-- ODB/SQL file 'mkglobstab.sql'
//
//   Last updated:  05-Jul-2002
//

READONLY;

CREATE VIEW mkglobstab AS
  SELECT seqno,tslot, 
         obstype, obschar, 
	 abnob, mapomm,
         lat, lon, trlat, trlon
    FROM index, hdr
 ORDERBY tslot, seqno
;
