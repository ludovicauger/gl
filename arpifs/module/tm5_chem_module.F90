MODULE TM5_CHEM_MODULE

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

  INTEGER(KIND=JPIM), PARAMETER  :: ntrace = 54  ! All tracers for chemistry

  !
  ! components numbers
  !
  INTEGER(KIND=JPIM), PARAMETER :: io3=1
  INTEGER(KIND=JPIM), PARAMETER :: inox=2
  INTEGER(KIND=JPIM), PARAMETER :: ih2o2=3 
  INTEGER(KIND=JPIM), PARAMETER :: ich4=4 
  INTEGER(KIND=JPIM), PARAMETER :: ico=5
  INTEGER(KIND=JPIM), PARAMETER :: ihno3=6
  INTEGER(KIND=JPIM), PARAMETER :: ich3o2h=7 
  INTEGER(KIND=JPIM), PARAMETER :: ich2o=8 
  INTEGER(KIND=JPIM), PARAMETER :: ipar=9
  INTEGER(KIND=JPIM), PARAMETER :: ieth=10 
  INTEGER(KIND=JPIM), PARAMETER :: iole=11
  INTEGER(KIND=JPIM), PARAMETER :: iald2=12
  INTEGER(KIND=JPIM), PARAMETER :: ipan=13 
  INTEGER(KIND=JPIM), PARAMETER :: irooh=14
  INTEGER(KIND=JPIM), PARAMETER :: iorgntr=15 
  INTEGER(KIND=JPIM), PARAMETER :: iisop=16 
  INTEGER(KIND=JPIM), PARAMETER :: iso2=17
  INTEGER(KIND=JPIM), PARAMETER :: idms=18 
  INTEGER(KIND=JPIM), PARAMETER :: inh3=19 
  INTEGER(KIND=JPIM), PARAMETER :: iso4=20 
  INTEGER(KIND=JPIM), PARAMETER :: inh4=21 
  INTEGER(KIND=JPIM), PARAMETER :: imsa=22
  INTEGER(KIND=JPIM), PARAMETER :: imgly = 23
  ! marked tracers
  INTEGER(KIND=JPIM), PARAMETER :: io3s=24   ! stratospheric o3 tracer   

  INTEGER(KIND=JPIM), PARAMETER :: irn222=25
  INTEGER(KIND=JPIM), PARAMETER :: ipb210=26

  INTEGER(KIND=JPIM), PARAMETER :: ino=27  !in C-IFS also transport NOx - components ! ~ dummy naming...
  INTEGER(KIND=JPIM), PARAMETER :: iho2=28 
  INTEGER(KIND=JPIM), PARAMETER :: ich3o2=29 
  INTEGER(KIND=JPIM), PARAMETER :: ioh=30
  INTEGER(KIND=JPIM), PARAMETER :: ino2=31 !in C-IFS also transport NOx - components ! ~ dummy naming...
  INTEGER(KIND=JPIM), PARAMETER :: ino3=32 !in C-IFS also transport NOx - components ! ~ dummy naming...
  INTEGER(KIND=JPIM), PARAMETER :: in2o5=33 !in C-IFS also transport NOx - components ! ~ dummy naming...
  INTEGER(KIND=JPIM), PARAMETER :: ihno4=34  !in C-IFS also transport NOx - components ! ~ dummy naming...
  INTEGER(KIND=JPIM), PARAMETER :: ic2o3=35 
  INTEGER(KIND=JPIM), PARAMETER :: iror=36
  INTEGER(KIND=JPIM), PARAMETER :: irxpar=37 
  INTEGER(KIND=JPIM), PARAMETER :: ixo2=38
  INTEGER(KIND=JPIM), PARAMETER :: ixo2n=39
  INTEGER(KIND=JPIM), PARAMETER :: inh2=40
  INTEGER(KIND=JPIM), PARAMETER :: ipsc=41
  INTEGER(KIND=JPIM), PARAMETER :: ich3oh=42
  INTEGER(KIND=JPIM), PARAMETER :: ihcooh=43
  INTEGER(KIND=JPIM), PARAMETER :: imcooh=44
  INTEGER(KIND=JPIM), PARAMETER :: ic2h6=45
  INTEGER(KIND=JPIM), PARAMETER :: iethooh=46
  INTEGER(KIND=JPIM), PARAMETER :: iethoh=47
  INTEGER(KIND=JPIM), PARAMETER :: ic3h8=48
  INTEGER(KIND=JPIM), PARAMETER :: ic3h6=49
  INTEGER(KIND=JPIM), PARAMETER :: iterp=50
  INTEGER(KIND=JPIM), PARAMETER :: iethp=51
  INTEGER(KIND=JPIM), PARAMETER :: inap=52
  INTEGER(KIND=JPIM), PARAMETER :: iispd=53
  INTEGER(KIND=JPIM), PARAMETER :: ino3_A=54
  !
  ! species name
  !
  CHARACTER(len=8), dimension(ntrace) :: names = (/ & ! transported tracers,
    &   'O3      ','NOx     ','H2O2    ','CH4     ','CO      ', &
    &   'HNO3    ','CH3O2H  ','CH2O    ','PAR     ','ETH     ', &
    &   'OLE     ','ALD2    ','PAN     ','ROOH    ','ORGNTR  ', &
    &   'ISOP    ','SO2     ','DMS     ','NH3     ','SO4     ', &
    &   'NH4     ','MSA     ','MGLY    ', &  
    &   'O3S     ','RN222   ','PB210   ', & 
    &   'NO      ','HO2     ','CH3O2   ','OH      ','NO2     ', & ! non transported tracers,
    &   'NO3     ','N2O5    ','HNO4    ','C2O3    ', &
    &   'ROR     ','RXPAR   ','XO2     ','XO2N    ','NH2     ', &
    &   'PSC     ','CH3OH   ','HCOOH   ','MCOOH   ','C2H6    ', &
    &   'ETHOOH  ','ETHOH   ','C3H8    ','C3H6    ','TERP    ', &
    &   'ETHP    ','NAP     ','ISPD    ','NO3_A   ' /)    
  !
  ! molar weights of components
  ! 
  REAL(KIND=JPRB),    PARAMETER :: xmair=28.9644_JPRB 
  !
  REAL(KIND=JPRB),    PARAMETER :: xmh=1.0079
  REAL(KIND=JPRB),    PARAMETER :: xmn=14.0067
  REAL(KIND=JPRB),    PARAMETER :: xmc=12.01115
  REAL(KIND=JPRB),    PARAMETER :: xms=32.064
  REAL(KIND=JPRB),    PARAMETER :: xmo=15.9994
  REAL(KIND=JPRB),    PARAMETER :: xmcl=35.453
  REAL(KIND=JPRB),    PARAMETER :: xmna=22.990
  REAL(KIND=JPRB),    PARAMETER :: xmnacl=xmna+xmcl
  REAL(KIND=JPRB),    PARAMETER :: xmo3=xmo*3
  REAL(KIND=JPRB),    PARAMETER :: xmnox=xmn
  REAL(KIND=JPRB),    PARAMETER :: xmh2o2=xmo*2.+xmh*2.
  REAL(KIND=JPRB),    PARAMETER :: xmch4=xmc+xmh*4.
  REAL(KIND=JPRB),    PARAMETER :: xmco=xmc+xmo
  REAL(KIND=JPRB),    PARAMETER :: xmhno3=xmh+xmn+xmo*3.
  REAL(KIND=JPRB),    PARAMETER :: xmmepe=xmc+xmh*4.+xmo*2.
  REAL(KIND=JPRB),    PARAMETER :: xmch2o=xmc+xmh*2.+xmo
  REAL(KIND=JPRB),    PARAMETER :: xmno=xmn+xmo
  REAL(KIND=JPRB),    PARAMETER :: xmho2=xmh+xmo*2.
  REAL(KIND=JPRB),    PARAMETER :: xmch3o2=xmc+2.*xmo+3.*xmh
  REAL(KIND=JPRB),    PARAMETER :: xmoh=xmo+xmh
  REAL(KIND=JPRB),    PARAMETER :: xmno2=xmn+2.*xmo
  REAL(KIND=JPRB),    PARAMETER :: xmno3=xmn+3.*xmo
  REAL(KIND=JPRB),    PARAMETER :: xmn2o5=2.*xmn+3.*xmo
  REAL(KIND=JPRB),    PARAMETER :: xmhno4=xmn+4.*xmo+xmh
  REAL(KIND=JPRB),    PARAMETER :: xmh2o=xmh*2+xmo
  ! xmpar is the results of the CBM4 implementation...calculate as C
  REAL(KIND=JPRB),    PARAMETER :: xmpar=xmc
  REAL(KIND=JPRB),    PARAMETER :: xmeth=2.*xmc 
  REAL(KIND=JPRB),    PARAMETER :: xmole=2.*xmc 
  REAL(KIND=JPRB),    PARAMETER :: xmisop=5.*xmc+8.*xmh
  REAL(KIND=JPRB),    PARAMETER :: xmgly=3.*xmc+4.*xmh+2.*xmo
  REAL(KIND=JPRB),    PARAMETER :: xmald2=2.*xmc 
  REAL(KIND=JPRB),    PARAMETER :: xmc2o3=2.*xmc+3.*xmo+3.*xmh 
  REAL(KIND=JPRB),    PARAMETER :: xmpan=2.*xmc+3.*xmh+3.*xmo+xmn+2.*xmo! ch3co-o2-no2 
  REAL(KIND=JPRB),    PARAMETER :: xmror=2.*xmc+4.*xmh
  REAL(KIND=JPRB),    PARAMETER :: xmrxpar=xmc 
  REAL(KIND=JPRB),    PARAMETER :: xmrooh=xmc+3.*xmh+2*xmo
  REAL(KIND=JPRB),    PARAMETER :: xmorgntr=xmn
  REAL(KIND=JPRB),    PARAMETER :: xmxo2=2.*xmo+xmc
  REAL(KIND=JPRB),    PARAMETER :: xmxo2n=2.*xmo+xmc
  REAL(KIND=JPRB),    PARAMETER :: xmbc=xmc
  REAL(KIND=JPRB),    PARAMETER :: xmpom=xmair
  ! attention xmso2: conversion emissions done when added...
  REAL(KIND=JPRB),    PARAMETER :: xmso2=xms+2.*xmo
  REAL(KIND=JPRB),    PARAMETER :: xmdms=xms+2*xmc+6*xmh
  ! attention xmnh3: conversion emissions when added...
  REAL(KIND=JPRB),    PARAMETER :: xmnh3=xmn+3.*xmh
  ! attention: conversion emissions when added...
  REAL(KIND=JPRB),    PARAMETER :: xmnh4=xmn+4.*xmh
  REAL(KIND=JPRB),    PARAMETER :: xmmsa=xms+xmc+3*xmo+4*xmh
  REAL(KIND=JPRB),    PARAMETER :: xmnh2=xmn+xmh*2.
  REAL(KIND=JPRB),    PARAMETER :: xmso4=xms+4.*xmo
  REAL(KIND=JPRB),    PARAMETER :: xmno3_a=xmn+xmo*3
  ! CBM_hybrid==============================
  REAL(KIND=JPRB),    PARAMETER :: xmch3oh=31.01
  REAL(KIND=JPRB),    PARAMETER :: xmhcooh=46.01
  ! CBM_hybrid==============================
  REAL(KIND=JPRB),    PARAMETER :: xmmcooh=62.02
  REAL(KIND=JPRB),    PARAMETER :: xmc2h6=30.02
  REAL(KIND=JPRB),    PARAMETER :: xmethoh=46.02
  REAL(KIND=JPRB),    PARAMETER :: xmethooh=62.02
  REAL(KIND=JPRB),    PARAMETER :: xmethp=61.02
  REAL(KIND=JPRB),    PARAMETER :: xmc3h8=44.03
  REAL(KIND=JPRB),    PARAMETER :: xmc3h6=42.03
  REAL(KIND=JPRB),    PARAMETER :: xmnap=xmorgntr+xmoh
  REAL(KIND=JPRB),    PARAMETER :: xmterp=2*xmisop
  REAL(KIND=JPRB),    PARAMETER :: xmispd=4*xmc+16+6.
  ! others ...

  
  
  REAL(KIND=JPRB),    PARAMETER :: xmrn222=222.
  REAL(KIND=JPRB),    PARAMETER :: xmpb210=210.
  ! this is a dummy molecular mass
  REAL(KIND=JPRB),    PARAMETER :: xmnmv=999.


  ! cbm4 split in hydrocarbons...

  INTEGER(KIND=JPIM), PARAMETER                  :: ncb4=15

  INTEGER(KIND=JPIM), PARAMETER, dimension(ncb4) :: nmhc= &
    &   (/ipar,ieth,iole,iald2,imgly,ich2o, & 
    &   ich3oh,ihcooh,imcooh,ic2h6, iethoh,ic3h8, &
    &   ic3h6,iterp,iispd/)

  REAL(KIND=JPRB), PARAMETER, dimension(ncb4)    :: xmcb4= &
    &   (/xmpar,xmeth,xmole,xmald2,xmgly,xmch2o, & 
    &     xmch3oh,xmhcooh,xmmcooh,xmc2h6,xmethoh,xmc3h8, &
    &     xmc3h6,xmterp,xmispd/)

  REAL(KIND=JPRB),dimension(ntrace),PARAMETER :: ra= &
    &   (/xmo3,xmnox,xmh2o2,xmch4,xmco,xmhno3,xmmepe,xmch2o,xmpar,&
    &     xmeth,xmole,xmald2,xmpan,xmrooh,xmorgntr,xmisop,        &
    &     xmso2,xmdms,xmnh3,xmso4,xmnh4,xmmsa,xmgly,              &
    &     xmo3,xmrn222,xmpb210,          &
    &     xmno,xmho2,xmch3o2,xmoh,xmno2, &
    &     xmno3,xmn2o5,xmhno4,xmc2o3,    &
    &     xmror,xmrxpar,xmxo2,xmxo2n,xmnh2, xmair, &
    &     xmch3oh,xmhcooh,xmmcooh,xmc2h6,xmethooh,xmethoh,xmc3h8, &
    &     xmc3h6,xmterp,xmethp,xmnap,xmispd,xmno3_a  /)

  !   fscale(ntrace) scaling factor for conversion of mixing ratios in 
  !   kg tracer per kg air to practical mixing ratio units (e.g. ppm)
  !   In this version: ratio of molecular weight  of tracer to that of air 
  REAL(KIND=JPRB),dimension(ntrace),PARAMETER      :: fscale = xmair/ra(:)

 
  
  !
  ! Reaction data:
  !
  
  
  
  INTEGER(KIND=JPIM), PARAMETER :: nreac=95       !number of thermal reactions
  INTEGER(KIND=JPIM), PARAMETER :: nreacw=4       !number of aqueous phase reactions
  INTEGER(KIND=JPIM), PARAMETER :: nthigh=320
  INTEGER(KIND=JPIM), PARAMETER :: ntlow=165
  INTEGER(KIND=JPIM), PARAMETER :: ntemp=155  ! = nthigh-ntlow
  INTEGER(KIND=JPIM), PARAMETER :: nrat=nreac+39
  CHARACTER(len=8), dimension(nreac),PARAMETER :: ratnam=(/&
    &   'RNOO3   ','RHO2NO  ','RMO2NO  ','RNO2OH  ','ROHHNO3 ',&
    &   'RNO2O3  ','RNONO3  ','RNO2NO3 ','RN2O5   ','RHNO4OH ',&
    &   'RNO2HO2 ','RHNO4M  ','RODM    ','RH2OOD  ','RO3HO2  ',&
    &   'RCOOH   ','RO3OH   ','RHPOH   ','RFRMOH  ','RCH4OH  ',&
    &   'ROHMPER ','ROHROOH ','RMO2HO2 ','RMO2MO2 ','RHO2OH  ',&
    &   'RHO2HO2 ','RN2O5AQ ','RN2O5L  ','RH2OH   ','RC41    ',&
    &   'RC43    ','RC44    ','RC46    ','RC47    ','RC48    ',&
    &   'RC49    ','RC50    ','RC52    ','RC53    ','RC54    ',&
    &   'RC57    ','RC58    ','RC59    ','RC61    ','RC62    ',&
    &   'RC73    ','RC76    ','RC77    ','RC78    ','RC79    ',&
    &   'RC80    ','RC81    ','RC82    ','RC83    ','RC84    ',&
    &   'RC85    ','RCdmsoha','RCdmsohb','RCdmsno3','RCso2oh ',&
    &   'RCnh3so4','RCnh3oh ','RCnh2no ','RCnh2no2','RCnh2ho2',&
    &   'RCnh2o2 ','RCnh2o3 ','ROHCH3OH','ROHHCOOH','RNO3HO2 ',&
    &   'RNO3MO2 ','RNO3C2O3','RNO3XO2 ','RMCOOH  ','ROHC2H6 ',&
    &   'RETHPNO ','RETHPNO3','RETHPHO2','OHETHO2H','ROHETHOH',&
    &   'ROHC3H8 ','ROHC3H6 ','RO3C3H6 ','RNO3C3H6','RNAPNO  ',&
    &   'RNAPHO2 ','RNAPNO3 ','R2ETHP  ','ROHTERP ','RO3TERP ',&
    &   'RNO3TERP','DRN222  ','ROHISPD ','RO3TERP ','RNO3TERP' /)
  CHARACTER(len=8), dimension(nreacw),PARAMETER :: rwnam = &
    &   (/'kso2o3  ','kso2hp  ','knh3so4 ','void    '/)
  !
  ! reaction rates
  !
  INTEGER(KIND=JPIM), PARAMETER :: KNOO3=1
  INTEGER(KIND=JPIM), PARAMETER :: KHO2NO=2
  INTEGER(KIND=JPIM), PARAMETER :: KMO2NO=3
  INTEGER(KIND=JPIM), PARAMETER :: KNO2OH=4
  INTEGER(KIND=JPIM), PARAMETER :: KOHHNO3=5 
  INTEGER(KIND=JPIM), PARAMETER :: KNO2O3=6
  INTEGER(KIND=JPIM), PARAMETER :: KNONO3=7
  INTEGER(KIND=JPIM), PARAMETER :: KNO2NO3=8
  INTEGER(KIND=JPIM), PARAMETER :: KN2O5=9
  INTEGER(KIND=JPIM), PARAMETER :: KHNO4OH=10 
  INTEGER(KIND=JPIM), PARAMETER :: KNO2HO2=11
  INTEGER(KIND=JPIM), PARAMETER :: KHNO4M=12
  INTEGER(KIND=JPIM), PARAMETER :: KODM=13
  INTEGER(KIND=JPIM), PARAMETER :: KH2OOD=14
  INTEGER(KIND=JPIM), PARAMETER :: KO3HO2=15 
  INTEGER(KIND=JPIM), PARAMETER :: KCOOH=16
  INTEGER(KIND=JPIM), PARAMETER :: KO3OH=17
  INTEGER(KIND=JPIM), PARAMETER :: KHPOH=18
  INTEGER(KIND=JPIM), PARAMETER :: KFRMOH=19
  INTEGER(KIND=JPIM), PARAMETER :: KCH4OH=20 
  INTEGER(KIND=JPIM), PARAMETER :: KOHMPER=21
  INTEGER(KIND=JPIM), PARAMETER :: KOHROOH=22
  INTEGER(KIND=JPIM), PARAMETER :: KMO2HO2=23
  INTEGER(KIND=JPIM), PARAMETER :: KMO2MO2=24 
  INTEGER(KIND=JPIM), PARAMETER :: KHO2OH=25 
  INTEGER(KIND=JPIM), PARAMETER :: KHO2HO2=26
  INTEGER(KIND=JPIM), PARAMETER :: KN2O5AQ=27
  INTEGER(KIND=JPIM), PARAMETER :: KN2O5L=28
  INTEGER(KIND=JPIM), PARAMETER :: KH2OH=29 
  INTEGER(KIND=JPIM), PARAMETER :: KC41=30
  INTEGER(KIND=JPIM), PARAMETER :: KC43=31
  INTEGER(KIND=JPIM), PARAMETER :: KC44=32
  INTEGER(KIND=JPIM), PARAMETER :: KC46=33
  INTEGER(KIND=JPIM), PARAMETER :: KC47=34 
  INTEGER(KIND=JPIM), PARAMETER :: KC48=35 
  INTEGER(KIND=JPIM), PARAMETER :: KC49=36
  INTEGER(KIND=JPIM), PARAMETER :: KC50=37
  INTEGER(KIND=JPIM), PARAMETER :: KC52=38
  INTEGER(KIND=JPIM), PARAMETER :: KC53=39
  INTEGER(KIND=JPIM), PARAMETER :: KC54=40
  INTEGER(KIND=JPIM), PARAMETER :: KC57=41 
  INTEGER(KIND=JPIM), PARAMETER :: KC58=42
  INTEGER(KIND=JPIM), PARAMETER :: KC59=43
  INTEGER(KIND=JPIM), PARAMETER :: KC61=44
  INTEGER(KIND=JPIM), PARAMETER :: KC62=45
  INTEGER(KIND=JPIM), PARAMETER :: KC73=46
  INTEGER(KIND=JPIM), PARAMETER :: KC76=47 
  INTEGER(KIND=JPIM), PARAMETER :: KC77=48
  INTEGER(KIND=JPIM), PARAMETER :: KC78=49
  INTEGER(KIND=JPIM), PARAMETER :: KC79=50
  INTEGER(KIND=JPIM), PARAMETER :: KC80=51
  INTEGER(KIND=JPIM), PARAMETER :: KC81=52
  INTEGER(KIND=JPIM), PARAMETER :: KC82=53 
  INTEGER(KIND=JPIM), PARAMETER :: KC83=54
  INTEGER(KIND=JPIM), PARAMETER :: KC84=55
  INTEGER(KIND=JPIM), PARAMETER :: KC85=56
  INTEGER(KIND=JPIM), PARAMETER :: Kdmsoha=57
  INTEGER(KIND=JPIM), PARAMETER :: Kdmsohb=58
  INTEGER(KIND=JPIM), PARAMETER :: Kdmsno3=59
  INTEGER(KIND=JPIM), PARAMETER :: Kso2oh=60
  INTEGER(KIND=JPIM), PARAMETER :: Knh3so4=61
  INTEGER(KIND=JPIM), PARAMETER :: Knh3oh=62
  INTEGER(KIND=JPIM), PARAMETER :: Knh2no=63
  INTEGER(KIND=JPIM), PARAMETER :: Knh2no2=64
  INTEGER(KIND=JPIM), PARAMETER :: Knh2ho2=65
  INTEGER(KIND=JPIM), PARAMETER :: Knh2o2=66
  INTEGER(KIND=JPIM), PARAMETER :: Knh2o3=67
  ! additional oxidation of BVOC
  INTEGER(KIND=JPIM), PARAMETER :: kohch3oh=68
  INTEGER(KIND=JPIM), PARAMETER :: kohhcooh=69
  !
  ! additional NO3 reactions
  !
  INTEGER(KIND=JPIM), PARAMETER :: kno3ho2=70
  INTEGER(KIND=JPIM), PARAMETER :: kno3mo2=71
  INTEGER(KIND=JPIM), PARAMETER :: kno3c2o3=72
  INTEGER(KIND=JPIM), PARAMETER :: kno3xo2=73
  !
  !
  INTEGER(KIND=JPIM), PARAMETER :: kohmcooh=74
  INTEGER(KIND=JPIM), PARAMETER :: kohc2h6=75
  INTEGER(KIND=JPIM), PARAMETER :: kethpno=76
  INTEGER(KIND=JPIM), PARAMETER :: kethpno3=77
  INTEGER(KIND=JPIM), PARAMETER :: kethpho2=78
  INTEGER(KIND=JPIM), PARAMETER :: kohethooh=79
  INTEGER(KIND=JPIM), PARAMETER :: kohethoh=80
  !
  ! C3 
  !
  INTEGER(KIND=JPIM), PARAMETER :: kohc3h8=81
  INTEGER(KIND=JPIM), PARAMETER :: kohc3h6=82
  INTEGER(KIND=JPIM), PARAMETER :: ko3c3h6=83
  INTEGER(KIND=JPIM), PARAMETER :: kno3c3h6=84 
  !
  ! NAP intermediate 
  !
  INTEGER(KIND=JPIM), PARAMETER :: knapno=85
  INTEGER(KIND=JPIM), PARAMETER :: knapho2=86
  INTEGER(KIND=JPIM), PARAMETER :: knapno3=87
  INTEGER(KIND=JPIM), PARAMETER :: kethpethp=88
  !
  ! TERP
  !
  INTEGER(KIND=JPIM), PARAMETER :: kohterp=89
  INTEGER(KIND=JPIM), PARAMETER :: ko3terp=90
  INTEGER(KIND=JPIM), PARAMETER :: kno3terp=91
  
  INTEGER(KIND=JPIM), PARAMETER :: krn222=92

  INTEGER(KIND=JPIM), PARAMETER :: kohispd=93
  INTEGER(KIND=JPIM), PARAMETER :: ko3ispd=94
  INTEGER(KIND=JPIM), PARAMETER :: kno3ispd=95

  
  !
  ! additional PARAMETERs needed for 3-body and other reactions
  !
  INTEGER(KIND=JPIM), PARAMETER :: KNO2OHA=nreac+1
  INTEGER(KIND=JPIM), PARAMETER :: KNO2OHB=nreac+2
  INTEGER(KIND=JPIM), PARAMETER :: KOHHNO3A=nreac+3
  INTEGER(KIND=JPIM), PARAMETER :: KOHHNO3B=nreac+4
  INTEGER(KIND=JPIM), PARAMETER :: KOHHNO3C=nreac+5
  INTEGER(KIND=JPIM), PARAMETER :: KNO2NO3A=nreac+6   
  INTEGER(KIND=JPIM), PARAMETER :: KNO2NO3B=nreac+7
  INTEGER(KIND=JPIM), PARAMETER :: KNO2HO2A=nreac+8
  INTEGER(KIND=JPIM), PARAMETER :: KNO2HO2B=nreac+9    
  INTEGER(KIND=JPIM), PARAMETER :: KHO2HO2A=nreac+10
  INTEGER(KIND=JPIM), PARAMETER :: KHO2HO2B=nreac+11
  INTEGER(KIND=JPIM), PARAMETER :: KHO2HO2C=nreac+12
  INTEGER(KIND=JPIM), PARAMETER :: KC47A=nreac+13
  INTEGER(KIND=JPIM), PARAMETER :: KC47B=nreac+14
  INTEGER(KIND=JPIM), PARAMETER :: KC48A=nreac+15
  INTEGER(KIND=JPIM), PARAMETER :: KC48B=nreac+16  
  INTEGER(KIND=JPIM), PARAMETER :: KC61A=nreac+17
  INTEGER(KIND=JPIM), PARAMETER :: KC61B=nreac+18 
  INTEGER(KIND=JPIM), PARAMETER :: kso2oha=nreac+19
  INTEGER(KIND=JPIM), PARAMETER :: kso2ohb=nreac+20
  INTEGER(KIND=JPIM), PARAMETER :: kdmsohc=nreac+21
  INTEGER(KIND=JPIM), PARAMETER :: kcooha=nreac+22 
  INTEGER(KIND=JPIM), PARAMETER :: kcoohb=nreac+23
  INTEGER(KIND=JPIM), PARAMETER :: kcoohc=nreac+24
  INTEGER(KIND=JPIM), PARAMETER :: kcoohd=nreac+25  
  INTEGER(KIND=JPIM), PARAMETER :: kohmcho=nreac+26 
  INTEGER(KIND=JPIM), PARAMETER :: kohmch2cho=nreac+27
  
  INTEGER(KIND=JPIM), PARAMETER  :: kno3mcho=nreac+28 
  INTEGER(KIND=JPIM), PARAMETER  :: kno3mch2cho=nreac+29
! JEW ; OLE reactions now calcuated using MVK and MACR rates to
!       account for link of OLE to ISOP oxidation . For NO3
!       these are fed directly into to rr in tm5_chem_rates.F90     
  INTEGER(KIND=JPIM), PARAMETER  :: kohmvk=nreac+30
  INTEGER(KIND=JPIM), PARAMETER  :: kohole=nreac+31
  INTEGER(KIND=JPIM), PARAMETER  :: kohmacr=nreac+32 
  
  INTEGER(KIND=JPIM), PARAMETER  :: ko3mvk=nreac+33 
  INTEGER(KIND=JPIM), PARAMETER  :: ko3ole=nreac+34
  INTEGER(KIND=JPIM), PARAMETER  :: ko3macr=nreac+35 
  
  INTEGER(KIND=JPIM), PARAMETER  :: kno3ole=nreac+36         

  INTEGER(KIND=JPIM), PARAMETER  :: kohc3h6a=nreac+37
  INTEGER(KIND=JPIM), PARAMETER  :: kohc3h6b=nreac+38       


  INTEGER(KIND=JPIM), PARAMETER :: kso2hp=1
  INTEGER(KIND=JPIM), PARAMETER :: kso2o3=2

!
! corresponding nrr used for reaction budget calculations
! This table contains the information about which species 
! are involved in each reaction.
!

  INTEGER(KIND=JPIM)         :: IACID, IAIR, IH2O

  INTEGER(KIND=JPIM), DIMENSION(NREAC,2) :: NRR 

  !
  ! heterogeneous chemistry
  !
  
  ! number of heterogeneous chemistry reactions
  INTEGER(KIND=JPIM), PARAMETER :: nhet = 1 

  ! heterogeneous chemistry reaction names
  CHARACTER(len=12), PARAMETER  ::  rhetnam(nhet) = (/'dummy       '/)
   
  REAL(KIND=JPRB),dimension(ntrace,ntemp) :: henry   ! heterogeneous removal rates

  ! rates_lut : for reaction rate look up table 
  REAL(KIND=JPRB),dimension(nrat,ntemp) :: rates_lut


  ! for N2O5 removal on aerosol parametrisation:
  ! nr_interval : number of interval for intergration over aerosol size 
  INTEGER(KIND=JPIM),PARAMETER          :: nr_interval=13
  ! np_interval : number of interval for integration over pressure 
  INTEGER(KIND=JPIM),PARAMETER          :: np_interval=11
  INTEGER(KIND=JPIM),PARAMETER          :: ncomponent=2
  ! aerdens : density of aerosols(g/cm3) (water 1.0 )
  REAL(KIND=JPRB),PARAMETER             :: aerdens=1.8
  ! rra     : lookup table radius..
  REAL(KIND=JPRB),dimension(nr_interval):: rra = &
    &   (/1.0,1.25,1.5,1.75,2.0,2.25,2.5,2.75,3.,4.,5.,10.,15./)
  ! hetrem  : heterogeneous removal coefficient [s-1]
  !           for 1 ppbv NH4HSO4 at given aerosol radius and pressure
  REAL(KIND=JPRB),dimension(nr_interval,np_interval,ncomponent) :: hetrem


  !
  ! additional fields used in chemistry routine alone
  ! (more meteo-like files in units different from #/cm3)
  !
  INTEGER(KIND=JPIM), PARAMETER :: n_extra = 6
  INTEGER(KIND=JPIM), PARAMETER :: irh     = 1   ! humidity; 0-100%
  INTEGER(KIND=JPIM), PARAMETER :: irinc   = 2   ! relative increas in aerosol radius
  INTEGER(KIND=JPIM), PARAMETER :: iairn   = 3   ! number density 
  INTEGER(KIND=JPIM), PARAMETER :: ilwc    = 4   ! liquid water content 
  INTEGER(KIND=JPIM), PARAMETER :: iiwc    = 5   ! liquid water content 
  INTEGER(KIND=JPIM), PARAMETER :: iph     = 6   ! pH for diagnostics

  ! PHOTOLYSIS DATA to be kept here?
  INTEGER(KIND=JPIM),PARAMETER          :: NPHOTO=18

  INTEGER(KIND=JPIM),PARAMETER :: jo3d  =  1
  INTEGER(KIND=JPIM),PARAMETER :: jno2  =  2
  INTEGER(KIND=JPIM),PARAMETER :: jh2o2 =  3
  INTEGER(KIND=JPIM),PARAMETER :: jhno3 =  4
  INTEGER(KIND=JPIM),PARAMETER :: jhno4 =  5
  INTEGER(KIND=JPIM),PARAMETER :: jn2o5 =  6
  INTEGER(KIND=JPIM),PARAMETER :: jach2o=  7
  INTEGER(KIND=JPIM),PARAMETER :: jbch2o=  8
  INTEGER(KIND=JPIM),PARAMETER :: jmepe =  9
  INTEGER(KIND=JPIM),PARAMETER :: jano3 = 10
  INTEGER(KIND=JPIM),PARAMETER :: jbno3 = 11
  INTEGER(KIND=JPIM),PARAMETER :: jpan  = 12
  INTEGER(KIND=JPIM),PARAMETER :: jorgn = 13
  INTEGER(KIND=JPIM),PARAMETER :: j45   = 14
  INTEGER(KIND=JPIM),PARAMETER :: j74   = 15
  INTEGER(KIND=JPIM),PARAMETER :: jrooh = 16
  INTEGER(KIND=JPIM),PARAMETER :: jethooh=17
  INTEGER(KIND=JPIM),PARAMETER :: jispd = 18

  ! nrj and nrr used for reaction budget calculations
  INTEGER(KIND=JPIM),DIMENSION(NPHOTO),PARAMETER    ::  NRJ=(/ &
  &         io3,ino2,ih2o2,ihno3,ihno4,in2o5,ich2o,ich2o, &
  &         ich3o2h,ino3,ino3,ipan,iorgntr,iald2,imgly,irooh,iethooh,iispd/)

  ! some additional information containing O3 production / loss budget terms
  ! these are stored in the empty entries from the photolysis budget array
  INTEGER(KIND=JPIM),PARAMETER :: N_O3_PROD_LOSS = 9
  INTEGER(KIND=JPIM),DIMENSION(N_O3_PROD_LOSS), PARAMETER :: O3_PROD_LOSS   = (/ &
  & KHO2NO, KMO2NO, KC79, KO3HO2,  KC58,   KC62,  KC77,  KN2O5L, KN2O5AQ /)
  INTEGER(KIND=JPIM),DIMENSION(N_O3_PROD_LOSS), PARAMETER :: O3_TRACE_STORE = (/ &
  & INO3,IC2O3,IROR,IRXPAR,IXO2,IXO2N,INH2,IPSC, IISOP/)


  ! uars climatology for HNO3: hno3/o3 ratio at 10 hPa 
  REAL(KIND=JPRB)            :: UARS_HNO3_O3(12,180)

  
END MODULE TM5_CHEM_MODULE
