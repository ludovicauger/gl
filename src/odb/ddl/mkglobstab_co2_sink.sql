//
//-- ODB/SQL file 'mkglobstab_co2_sink.sql'
//
//   Last updated:  05-Jul-2002
//

READONLY;

CREATE VIEW mkglobstab_co2_sink AS
  SELECT seqno,timeslot,
         co2bg_s,
         co2er_s,
         co2_s[1:$NMXUPD],
         co2bg_t,
         co2er_t,
         co2_t[1:$NMXUPD],
   FROM  index, hdr, sat, radiance, co2_sink
  WHERE  (obstype = $satem)
     AND (codetype = $atovs)
ORDERBY  timeslot, seqno
;
