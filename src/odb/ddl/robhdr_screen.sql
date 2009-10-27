//
//-- ODB/SQL file 'robhdr_screen.sql'
//
//   Last updated:  13-Oct-2008
//

READONLY; // All read/only except selected columns marked with  UPDATED

SET $kset = 0;

CREATE VIEW robhdr_screen AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
#ifdef ECMA
	 sonde_type,                   // r/o for Aeolus processing, MUST BE SECOND
	 sat.offset,                   // r/o for Aeolus processing
	 tslot,                        // r/o for Aeolus processing
#endif //* ECMA *//
         body.len,                     // r/o
         abnob, mapomm,                       // r/o
         obstype,                      // r/o
         date, time,                   // r/o
         sensor,                       // r/o
         codetype UPDATED,            // possibly updated
         insttype UPDATED,      // possibly updated
         retrtype UPDATED,       // possibly updated
         areatype UPDATED,            // possibly updated
         event1  UPDATED,              // possibly updated
         status  UPDATED,              // possibly updated
         stalt  UPDATED,               // possibly updated
         statid,                       // r/o
         lat,lon,                      // r/o
         anemoht,                      // r/o
         sea_ice,                      // possibly updated
         modoro,                       // r/o
	 radcurv,                      // r/o
	 sat_azimuth,                  // r/o
	 sat_zenith,                   // r/o
	 sun_azimuth,                  // r/o
	 sun_zenith,                   // r/o
  FROM   index, hdr
  WHERE	 kset = $kset
;
