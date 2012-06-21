//
//-- ODB/SQL file 'update_desc_2.sql'
//
//   Last updated:  13-Dec-2001
//

UPDATED; // Update modification information (for use by CLOSEDB())

CREATE VIEW update_desc_2 AS
  SELECT moddate, modtime, modby
    FROM desc
;
