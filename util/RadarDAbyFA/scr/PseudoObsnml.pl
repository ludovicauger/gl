#!/usr/bin/perl -w
#

$vdate=shift;
$vtime=shift;
$verboselev=shift;
$lDumpPOBflds=shift;
$lDumpGFflds=shift;
$lHD=shift;
$lTT=shift;
$lPS=shift;
$lVV=shift;
$k0pob=shift;
$k1pob=shift;
$i0pob=shift;
$i1pob=shift;
$j0pob=shift;
$j1pob=shift;
$lnhBAL=shift;
$lvorfil=shift;
$lVVscale=shift;
$sitref=shift;
$sitrefe=shift;
$sipref=shift;
$sitstep=shift;
$vcweight=shift;
$pdfactor=shift;
$ragobfct=shift;

# create namelist

printf(" &POBnml\n");
printf(" vdate=%8.8d,\n",$vdate);
printf(" vtime=%6.6d,\n",$vtime);
printf(" verboselev=%d,\n",$verboselev);
printf(" lDumpPOB4GRADS=%s,\n",$lDumpPOBflds);
printf(" lDumpGFflds4GRADS=%s,\n",$lDumpGFflds);
printf(" lHD=%s,\n",$lHD);
printf(" lTT=%s,\n",$lTT);
printf(" lPS=%s,\n",$lPS);
printf(" lVV=%s,\n",$lVV);
printf(" k0pob=%d,\n",$k0pob);
printf(" k1pob=%d,\n",$k1pob);
printf(" i0pob=%d,\n",$i0pob);
printf(" i1pob=%d,\n",$i1pob);
printf(" j0pob=%d,\n",$j0pob);
printf(" j1pob=%d,\n",$j1pob);
printf(" lnhBAL=%s,\n",$lnhBAL);
printf(" lvorfil=%s,\n",$lvorfil);
printf(" lVVscale=%s,\n",$lVVscale);
printf(" pdfactor=%8.1f,\n",$pdfactor);
printf(" sitref=%5.1f,\n",$sitref);
printf(" sitrefe=%5.1f,\n",$sitrefe);
printf(" sipref=%8.1f,\n",$sipref);
printf(" sitstep=%5.1f,\n",$sitstep);
printf(" vcweight=%4.1f,\n",$vcweight);
printf(" ragobfct=%4.1f,\n",$ragobfct);
printf(" /\n");
