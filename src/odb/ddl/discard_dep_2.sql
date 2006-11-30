//
//-- ODB/SQL file 'discard_dep_2.sql'
//
//   Last updated:   28-Aug-2001
//

UPDATED;

SET $tslot = -1;

CREATE VIEW discard_dep_2 AS
  SELECT hires,    // Updated
	 lores,    // Updated
         initial,  // Updated
	 final,    // Updated
  FROM   index, hdr, update[2] 
  WHERE	 tslot = $tslot OR $tslot = -1
;
