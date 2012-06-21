//
//-- ODB/SQL file 'sathdr_screen_ssmi.sql'
//
//   Last updated:  01-Feb-2000
//

SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_screen_ssmi AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         failure_1dvar,           // possibly updated
         iterno_conv_1dvar,       // possibly updated
         QC_surftype,             // possibly updated
         surftype,                // possibly updated
         surftype[1:3],           // r/o
         vertsign[1:3],           // r/o
         orbit,                   // r/o
         scanpos,scanline,        // r/o
         typesurf, vertsign,      // r/o    Integer
         lat[1:3],                // r/o
         lon[1:3],                // r/o
         temp1[1:3],              // r/o
         temp2[1:3],              // r/o
         t2m[$BG],                   // possibly updated
         q2m[$BG],q2m[$ADJ],             // possibly updated
         clw[$BG],clw[$ADJ],             // possibly updated
         pwc[$BG],pwc[$ADJ],             // possibly updated
         wspeed10m[$ADJ],             // possibly updated
         surfpress[$BG],             // possibly updated
         skintemp[$BG],u10m[$BG],v10m[$BG],// possibly updated
         rainrate_1dvar,          // possibly updated
         clwpath_1dvar,           // possibly updated
         tpw_1dvar,               // possibly updated
         wspeed_1dvar,            // possibly updated
         scattering_1dvar,        // possibly updated
         clwpath_indep,           // possibly updated
         tpw_indep,               // possibly updated
         wspeed_indep,            // possibly updated
         rainrate_indep,          // possibly updated
         scattering_indep,        // possibly updated
         indep_clw,indep_pwc,indep_wspeed10m, // possibly updated
    FROM index, hdr, sat, ssmi, ssmi_slev
   WHERE kset = $kset
     AND obstype = $satem
     AND obschar.codetype = $ssmi
;
