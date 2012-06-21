//
//-- ODB/SQL file 'prtgom.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;

CREATE VIEW prtgom AS
  SELECT abnob // r/o
  FROM   index
  WHERE	 kset = $kset
;
