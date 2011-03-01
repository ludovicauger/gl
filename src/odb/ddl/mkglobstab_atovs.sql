//
//-- ODB/SQL file 'mkglobstab_atovs.sql'
//
//   Last updated:  05-Jul-2002
//

READONLY;

CREATE VIEW mkglobstab_atovs AS
  SELECT seqno,timeslot,
// get obstype and obs characteristix for debugging purposes only
         obstype,
         codetype,
         instrument_type,
         retrtype,
         areatype,
// get abnob & mapomm for debugging purposes only
	     abnob, mapomm,
         predictor_3,
         predictor_13,
         skintemp[1:$NMXUPD],
   FROM  index, hdr, sat, atovs, atovs_pred, radiance
  WHERE  (obstype = $satem)
     AND (codetype = $atovs)
ORDERBY  timeslot, seqno
;
