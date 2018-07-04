#!/usr/bin/perl -w
#

$vdate=shift;
$vtime=shift;
$npools=shift;
$verboselev=shift;
$initNH=shift;
$lupsclFA=shift;
$lINConMOdLevels=shift;
$lradarODB=shift;
$lhydro=shift;
$lDumpFAflds=shift;
$lDumpGFflds=shift;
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

$nscans=shift;
$nradars=shift;
$radars=shift;
@loradars=split(' ',$radars);
@files=@ARGV;

@nbins=();

%rdrnm = qw(
ALMERIA ALM
BADAJOZ BAD
BARCELONA BAR
CORUNA COR
VALLADOLID LID
MADRID MAD
MALAGA MAL
MURCIA MUR
PALMAMALLORCA PMA
SANTANDER SAN
SEVILLA SEV
SANSEBASTIAN SSE
VALENCIA VAL
ZARAGOZA ZAR
RD01 RD01
RD02 RD02
RD03 RD03
RD04 RD04
 );

%lun4radar= qw(
ALM -1
BAD -1
BAR -1
COR -1
LID -1
MAD -1
MAL -1
MUR -1
PMA -1
SAN -1
SEV -1
SSE -1
VAL -1
ZAR -1
RD01 -1
RD02 -1
RD03 -1
RD04 -1
 );

if ( $nradars == 0 ) {
printf("nradars = 0");
exit 1;
}

if ( $nscans > 3 ) {
printf("nscans > 3");
exit 1;
}

if ( $#files + 1 != $nradars * $nscans  ) {
printf("Incorrect number of files");
exit 1;
}

# create symbolyc links

for ( $i=0 ; $i <= $#files; $i++ ) { 
if ( $files[$i] =~ /ALM[0-9]/ && $lun4radar{ALM} == -1 ) { $lun4radar{ALM}=10; $lunf=10; }
if ( $files[$i] =~ /BAR[0-9]/ && $lun4radar{BAR} == -1 ) { $lun4radar{BAR}=13; $lunf=13; }
if ( $files[$i] =~ /BAD[0-9]/ && $lun4radar{BAD} == -1 ) { $lun4radar{BAD}=16; $lunf=16; }
if ( $files[$i] =~ /COR[0-9]/ && $lun4radar{COR} == -1 ) { $lun4radar{COR}=19; $lunf=19; }
if ( $files[$i] =~ /LID[0-9]/ && $lun4radar{LID} == -1 ) { $lun4radar{LID}=22; $lunf=22; }
if ( $files[$i] =~ /MAD[0-9]/ && $lun4radar{MAD} == -1 ) { $lun4radar{MAD}=25; $lunf=25; }
if ( $files[$i] =~ /MAL[0-9]/ && $lun4radar{MAL} == -1 ) { $lun4radar{MAL}=28; $lunf=28; }
if ( $files[$i] =~ /MUR[0-9]/ && $lun4radar{MUR} == -1 ) { $lun4radar{MUR}=31; $lunf=31; }
if ( $files[$i] =~ /PMA[0-9]/ && $lun4radar{PMA} == -1 ) { $lun4radar{PMA}=34; $lunf=34; }
if ( $files[$i] =~ /SAN[0-9]/ && $lun4radar{SAN} == -1 ) { $lun4radar{SAN}=37; $lunf=37; }
if ( $files[$i] =~ /SEV[0-9]/ && $lun4radar{SEV} == -1 ) { $lun4radar{SEV}=40; $lunf=40; }
if ( $files[$i] =~ /SSE[0-9]/ && $lun4radar{SSE} == -1 ) { $lun4radar{SSE}=43; $lunf=43; }
if ( $files[$i] =~ /VAL[0-9]/ && $lun4radar{VAL} == -1 ) { $lun4radar{VAL}=46; $lunf=46; }
if ( $files[$i] =~ /ZAR[0-9]/ && $lun4radar{ZAR} == -1 ) { $lun4radar{ZAR}=49; $lunf=49; }
# simulated radars
if ( $files[$i] =~ /RD01/ && $lun4radar{RD01} == -1 ) { $lun4radar{RD01}=10; $lunf=10; }
if ( $files[$i] =~ /RD02/ && $lun4radar{RD02} == -1 ) { $lun4radar{RD02}=13; $lunf=13; }
if ( $files[$i] =~ /RD03/ && $lun4radar{RD03} == -1 ) { $lun4radar{RD03}=16; $lunf=16; }
if ( $files[$i] =~ /RD04/ && $lun4radar{RD04} == -1 ) { $lun4radar{RD04}=19; $lunf=19; }

$fortu="fort.".$lunf;
symlink($files[$i],$fortu) || die "cannot symlink to $fortu" ; 
if ( $files[$i] =~ /tsk3/ ) { $nbins[$i]=120; }
if ( $files[$i] =~ /tsk4/ ) { $nbins[$i]=120; }
if ( $files[$i] =~ /tsk5/ ) { $nbins[$i]=240; }
if ( $files[$i] =~ /RD/ )  { $nbins[$i]=240; }
$lunf++; }

# create namelist

printf(" &RadarDAbyFAnml\n");
printf(" vdate=%8.8d,\n",$vdate);
printf(" vtime=%6.6d,\n",$vtime);
printf(" npools=%2.2d,\n",$npools);
printf(" nradars=%d,\n",$nradars);
printf(" nscans=%d,\n",$nscans);
printf(" irtype=0,\n");
printf(" verboselev=%d,\n",$verboselev);
printf(" initNH=%d,\n",$initNH);
printf(" lupsclFA=%s,\n",$lupsclFA);
printf(" lINConMOdLevels=%s,\n",$lINConMOdLevels);
printf(" lradarODB=%s,\n",$lradarODB);
printf(" lhydro=%s,\n",$lhydro);
printf(" lDumpFAflds4GRADS=%s,\n",$lDumpFAflds);
printf(" lDumpGFflds4GRADS=%s,\n",$lDumpGFflds);
printf(" lnhBAL=%s,\n",$lnhBAL);
printf(" lvorfil=%s,\n",$lvorfil);
printf(" lVVscale=%s,\n",$lVVscale);
printf(" sitref=%5.1f,\n",$sitref);
printf(" sitrefe=%5.1f,\n",$sitrefe);
printf(" sipref=%8.1f,\n",$sipref);
printf(" sitstep=%5.1f,\n",$sitstep);
printf(" vcweight=%4.1f,\n",$vcweight);
printf(" pdfactor=%4.1f,\n",$pdfactor);
printf(" ragobfct=%4.1f,\n",$ragobfct);

printf(" radarnames=");
for ( $i=0 ; $i <= $#loradars; $i++ ) { printf("'%15s',",$loradars[$i]); }
printf("\n");
printf(" lun4radar=");
for ( $i=0 ; $i <= $#loradars; $i++ ) { $ll=$rdrnm{$loradars[$i]}; printf("%d,",$lun4radar{$ll}); }
printf("\n");
printf(" nbins=");
for ( $i=0 ; $i <= $#files; $i++ ) { printf("%d,",$nbins[$i]); }
printf("\n");
printf(" /\n");
