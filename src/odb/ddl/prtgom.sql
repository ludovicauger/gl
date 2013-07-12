//
//-- ODB/SQL file 'prtgom.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

SET $kset = 0;

CREATE VIEW prtgom AS
  SELECT abnob, mapomm // r/o
  FROM   index
  WHERE	 kset = $kset
;
