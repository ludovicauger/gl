//
//-- ODB/SQL file 'mobhdrca_obsort.sql'
//
//   Last updated:  25-Mar-2002
//

READONLY;

SET $all = 1;

CREATE VIEW mobhdrca_obsort AS
  SELECT seqno,                  //  r/o
         obstype, obschar,       //  r/o
         date, time,             //  r/o
         body.len,               //  r/o
         target UPDATED,         //  this is the "dest_proc" and will be updated
  FROM index, hdr
  WHERE ($all >= 1 OR status.active = 1)
    AND (tslot = 4)
    AND ($all = 2 OR $all = -2 OR obstype IN ($synop,$dribu,$temp,$pilot,$paob)) 
    AND (obstype IN ($synop,$dribu,$temp,$pilot,$paob) )
;
