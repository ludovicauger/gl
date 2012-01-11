//
//-- ODB/SQL file 'satbody_screen_atovs.sql'
//
//   Last updated:  16-Nov-2006
//

UPDATED; // the default: all updated (except those with  READONLY or  READONLY)

SET $kset = 0;

CREATE VIEW satbody_screen_atovs AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
         mwemis_sat[1:2]@surfemiss_body,                  // possibly updated
         mwemis_atlas[1:4]@surfemiss_body,                // possibly updated
         mwskin[1:2]@surfemiss_body,                      // possibly updated
         mwatmo_trans@surfemiss_body,                 // possibly updated
 FROM   index, hdr, sat, radiance, surfemiss, surfemiss_body
  WHERE	 kset = $kset
     AND obstype = $satem
     AND codetype = $atovs
;
