//
//-- ODB/SQL file 'set_active.sql'
//
//   Last updated:  01/02/2011
//


READONLY;
CREATE VIEW set_active AS
  SELECT seqno, 
         entryno,
         report_status UPDATED,
         datum_status  UPDATED,
    FROM hdr, radiance, body, radiance_body
    where nobs_averaged > 0
;

