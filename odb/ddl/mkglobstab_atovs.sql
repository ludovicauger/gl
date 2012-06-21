//
//-- ODB/SQL file 'mkglobstab_atovs.sql'
//
//   Last updated:  05-Jul-2002
//

READONLY;

CREATE VIEW mkglobstab_atovs AS
  SELECT seqno,tslot,
// get obstype, obschar for debugging purposes only
//       obstype, obschar, 
         obstype,
         codetype,
         insttype,
         retrtype,
         areatype,
// get abnob & mapomm for debugging purposes only
	 abnob, mapomm,
         predictor[3],
         predictor[13],
         skintemp[1:$NMXUPD],
   FROM  index, hdr, sat, atovs, atovs_pred
  WHERE  (obstype = $satem)
     AND (codetype = $atovs)
//   AND (obschar.codetype = $atovs)
ORDERBY  tslot, seqno
;
