//
//-- ODB/SQL file 'sathdr_screen_co2_sink.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW sathdr_screen_co2_sink AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         co2bg_s,
         co2er_s,
         co2aner_s,
         co2inc_s,
         co2_s[1:$NMXUPD],
         co2bg_t,
         co2er_t,
         co2aner_t,
         co2inc_t,
         co2_t[1:$NMXUPD],
         tropo,
    FROM index, hdr, sat, radiance, co2_sink
   WHERE kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
;
