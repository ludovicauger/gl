//
//-- ODB/SQL file 'robhdr.sql'
//
//   Last updated:  07-Nov-2002
//

READONLY; // .. except where  UPDATED qualifier was found

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW robhdr AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         tbflag,                       // MDBTB_FLAG hdr
	 tbdiag[1:$NUMRAINTBDIAG],     // MDB_TB_DIAG hdr
	 tbgnorm,                      // MDB_TB_GNORM hdr
         tbcloud UPDATED,              // MDB_TB_CLOUD hdr
         ifovnumb,                     // MDB_IFOV_NUMB hdr
         abnob, mapomm,                // r/o
         sensor,                       // r/o
         body.len,                     // r/o
	 obstype,                      // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype  UPDATED,            // r/o
         areatype,                     // r/o
	 date, time,                   // r/o
         instspec,                     // r/o
         stalt  UPDATED,               // possibly updated (in ECMA)
         statid,                       // r/o
         anemoht,                      // r/o
         modoro,                       // r/o
//       baroht,                       // not yet used (r/o)
         lat, lon,                     // r/o
	 radcurv,                      // r/o
	 limb_azimuth,                 // r/o
	 undulation,                   // r/o 
	 sat_azimuth,                  // r/o
	 sat_zenith,                   // r/o
	 sun_azimuth,                  // r/o
	 sun_zenith,                   // r/o
  FROM   timeslot_index, index, hdr
  WHERE	 (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
    AND  kset = $kset
;
