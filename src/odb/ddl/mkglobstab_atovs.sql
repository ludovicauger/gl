//
//-- ODB/SQL file 'mkglobstab_atovs.sql'
//
//   Last updated:  05-Jul-2002
//

READONLY;

CREATE VIEW mkglobstab_atovs AS
  SELECT seqno,tslot,
// get obstype and obs characteristix for debugging purposes only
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
         co2bg_s,
         co2er_s,
         co2_s[1:$NMXUPD],
         co2bg_t,
         co2er_t,
         co2_t[1:$NMXUPD],
         ctopbg,
         ctoper,
         ctop[1:$NMXUPD],
         camtbg,
         camter,
         camt[1:$NMXUPD],
   FROM  index, hdr, sat, atovs, atovs_pred
  WHERE  (obstype = $satem)
     AND (codetype = $atovs)
ORDERBY  tslot, seqno
;
