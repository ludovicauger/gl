//
//-- ODB/SQL file 'sat_rtovs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sat_rtovs AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         skintemp[$ADJ],          // r/o
         mwave_surfemiss[$ADJ],   // r/o
         loc_counter,             // r/o
	 vertsign[4]
    FROM index, hdr, sat, rtovs, rtovs_slev
   WHERE kset = $kset
     AND obstype = $satem 
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
