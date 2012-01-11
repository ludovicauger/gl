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
	 timeslot,                        // r/o for Aeolus processing
#endif //* ECMA *//
         body.len,                     // r/o
         abnob, mapomm,                       // r/o
         obstype,                      // r/o
         date, time,                   // r/o
         sensor,                       // r/o
         codetype UPDATED,            // possibly updated
         instrument_type UPDATED,      // possibly updated
         retrtype UPDATED,       // possibly updated
         areatype UPDATED,            // possibly updated
         report_event1  UPDATED,              // possibly updated
         report_status  UPDATED,              // possibly updated
         stalt  UPDATED,               // possibly updated
         statid,                       // r/o
         lat,lon,                      // r/o
         zenith,
         anemoht,                      // r/o
         orography,                       // r/o
	 radcurv,                      // r/o
  FROM   index, hdr, sat, modsurf
  WHERE	 kset = $kset
;
