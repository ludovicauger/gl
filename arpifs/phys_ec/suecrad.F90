SUBROUTINE SUECRAD (KULOUT, KLEV, PETAH )


!**** *SUECRAD*   - INITIALIZE COMMONS YOERxx CONTROLLING RADIATION

!     PURPOSE.
!     --------
!           INITIALIZE YOERAD, THE COMMON THAT CONTROLS THE
!           RADIATION OF THE MODEL, AND YOERDU THAT INCLUDES
!           ADJUSTABLE PARAMETERS FOR RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------
!        CALL *SUECRAD* FROM *SUPHEC*
!              -------        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOERAD, YOERDU

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        SUAER, SUAERH, SUAERV, SULW, SUSW, SUOCST, SUSAT
!        SUAERL, SUAERSN

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!        P.COURTIER AND M.HAMRUD NAME SURAD ALREADY USED
!        Modified 93-11-15 by Ph. Dandin : FMR scheme with MF
!        Modified 95-12 by PhD : Cloud overlapping hypothesis for FMR
!        980317 JJMorcrette clean-up (NRAD, NFLUX)
!        000118 JJMorcrette variable concentr. uniformly mixed gases
!        990525 JJMorcrette GISS volcanic and new tropospheric aerosols
!        990831 JJMorcrette RRTM
!        010129 JJMorcrette clean-up LERAD1H, NLNGR1H
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARRRTM  , ONLY : JPLAY
USE YOMCT0   , ONLY : LOUTPUT
USE YOMDIM   , ONLY : NDLON    ,NSMAX    ,LGPO3
USE YOMDYN   , ONLY : TSTEP
USE YOMLUN   , ONLY : NULNAM
USE YOMCST   , ONLY : RDAY     ,RG       ,RCPD
USE YOMCFU   , ONLY : NFRRC
USE YOMPHY   , ONLY : LRAYFM
USE YOEPHY   , ONLY : LEPHYS   ,LERADI
USE YOERAD   , ONLY : NAER     ,NMODE    ,NOZOCL   ,&
            &NRADFR   ,NRADPFR  ,NRADPLA  ,NRINT    ,&
            &NRADNFR  ,NRADSFR  ,NOVLP    ,NRPROMA  ,NRADF2C  ,&
            &NRADC2F  ,NLW      ,NSW      ,NTSW     ,NCSRADF  ,&
            &NLNGR1H  ,&
            &LERAD1H  ,LERADHS  ,LEPO3RA  ,LRADLB   ,LONEWSW  ,&
            &LOWASYF  ,LOWHSSS  ,LOIFUEC  ,LECO2VAR           ,&
            &LECSRAD  ,LHVOLCA  ,LNEWAER  ,LRRTM    ,LINHOM   ,&
            &LRADIP   ,LRADLP   ,LTEMPDS  ,LOPTRPROMA
USE YOERDU   , ONLY : NUAER    ,NTRAER   ,RCDAY    ,R10E     ,&
            &REPLOG   ,REPSC    ,REPSCO   ,REPSCQ   ,REPSCT   ,&
            &REPSCW   ,DIFF
USE YOEAERD  , ONLY : CVDAES   ,CVDAEL   ,CVDAEU   ,CVDAED   ,&
            &RCAEOPS  ,RCAEOPL  ,RCAEOPU  ,RCAEOPD  ,RCTRBGA  ,&
            &RCVOBGA  ,RCSTBGA  ,RCTRPT   ,RCAEADM  ,RCAEROS  ,&
            &RCAEADK
USE YOMPRAD  , ONLY : LODBGRADI,LODBGRADL


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KULOUT

REAL_B :: PETAH(KLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGEO, INBLW, IRADFR, IST1HR, ISTNHR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLGEOSE, LLGEOSW, LLGMS, LLINDSA, LLMTO

!     LOCAL REAL SCALARS
REAL_B :: ZSTPHR, ZTSTEP


!      ----------------------------------------------------------------

#include "naerad.h"

!*         1.       SET DEFAULT VALUES.
!                   -------------------


!*         1.1      PRESET INDICES IN *YOERAD*
!                   --------------------------


LERAD1H=.TRUE.
NLNGR1H=6

LERADHS=.TRUE.
LONEWSW=.TRUE.
LECSRAD=.FALSE.
LECO2VAR=.FALSE.

!- RRTM as LW scheme
LRRTM  =.TRUE.

!- LW optical properties for water clouds (T=H.Savijarvi or F=Smith-Shi)
LOWHSSS=.FALSE.

!- SW optical properties for water clouds (T=A.Slingo or F=Y.Fouquart)
LOWASYF=.FALSE.

!- LW & SW optical properties for ice clouds (T=Fu or F=Ebert-Curry)
LOIFUEC=.FALSE.

!- Different inhomogeneity factors in LW and SW (F=0.7 in both)
LINHOM =.FALSE.

!- diagnosed effective radius for ice and water clouds
LRADIP =.TRUE.
LRADLP =.FALSE.

!- temperature discontinuity at the surface
LTEMPDS=.FALSE.

!- history of volcanic aerosols, monthly climatol. of tropospheric aerosols
LHVOLCA=.FALSE.
LNEWAER=.FALSE.

LEPO3RA=.FALSE.
LRADLB=.TRUE.
NAER   =1
NMODE  =0
NOZOCL =1
NRADFR =-3
NRADPFR=0
NRADPLA=15
NRINT  =4
NRADF2C=2
NRADC2F=2
NUAER  = 24
NTRAER = 15
NOVLP = 1
NLW    = 6
NTSW   = 4
NSW    = 4
NCSRADF= 1
IF(NSMAX >= 106) THEN
  NRPROMA = 80
ELSEIF(NSMAX == 63) THEN
  NRPROMA=48
ELSE
  NRPROMA=64
ENDIF

!*         1.2      PRESET SWITCHES IN *YOESAT*
!                   ---------------------------


IGEO=0
LLGEOSE =.FALSE.
LLGEOSW =.FALSE.
LLGMS   =.FALSE.
LLINDSA =.FALSE.
LLMTO   =.FALSE.

!*         1.3      SET SECURITY PARAMETERS
!                   -----------------------


REPSC  = 1.E-12_JPRB
REPSCO = 1.E-12_JPRB
REPSCQ = 1.E-12_JPRB
REPSCT = 1.E-12_JPRB
REPSCW = 1.E-12_JPRB
REPLOG = 1.E-12_JPRB

!     ------------------------------------------------------------------

!*         2.       READ VALUES OF RADIATION CONFIGURATION
!                   --------------------------------------


CALL POSNAM(NULNAM,'NAERAD')
READ (NULNAM,NAERAD)

!     DETERMINE WHETHER NRPROMA IS NEGATIVE AND SET LOPTRPROMA

LOPTRPROMA=NRPROMA > 0
NRPROMA=ABS(NRPROMA)

!     INITIALISE DATA STRUCTURES REQUIRED FOR RADIATION INTERPOLATION

LODBGRADI=.FALSE.
CALL SUECRADI


!     INITIALISE DATA STRUCTURES REQUIRED FOR RADIATION COURSE GRID
!     LOAD BALANCING

LODBGRADL=.FALSE.
CALL SUECRADL

!      ----------------------------------------------------------------

!*       3.    INITIALIZE RADIATION COEFFICIENTS.
!              ----------------------------------


RCDAY   = RDAY * RG / RCPD
DIFF   = 1.66_JPRB
R10E   = 0.4342945_JPRB

CALL SURDI

!      ----------------------------------------------------------------

!*       4.    INITIALIZE RADIATION ABSORPTION COEFFICIENTS
!              --------------------------------------------

!*       4.1.  Initialization routine for RRTM
!              -------------------------------

IF (LRRTM) THEN
  IF (KLEV.GT.JPLAY) THEN
    WRITE(UNIT=KULOUT,&
     &FMT='('' RRTM MAXIMUM NUMBER OF LAYERS IS REACHED'',&
     &'' CALL ABORT'')')
    CALL ABOR1(' ABOR1 CALLED SUECRAD')
  ENDIF
    
  CALL SURRTAB
  CALL SURRTPK
  CALL SURRTRF
  CALL SURRTFTR

  CALL RRTM_KGB1
  CALL RRTM_KGB2
  CALL RRTM_KGB3
  CALL RRTM_KGB4
  CALL RRTM_KGB5
  CALL RRTM_KGB6
  CALL RRTM_KGB7
  CALL RRTM_KGB8
  CALL RRTM_KGB9
  CALL RRTM_KGB10
  CALL RRTM_KGB11
  CALL RRTM_KGB12
  CALL RRTM_KGB13
  CALL RRTM_KGB14
  CALL RRTM_KGB15
  CALL RRTM_KGB16

! Reduce absorption coefficient data from 256 to 140 g-points

  CALL RRTM_INIT_140GP

  INBLW=16

ELSE
  INBLW=6

ENDIF


CALL SULWN
CALL SUSWN   (NTSW,NSW)
CALL SUCLOPN (NTSW,NSW)
WRITE(UNIT=KULOUT,FMT='('' NLW,NSW SET EQUAL TO:'',2I3)') INBLW,NSW
IF (.NOT.LONEWSW .OR. ((NSW /= 2).AND.(NSW /= 4)) ) THEN
  WRITE(UNIT=KULOUT,FMT='(''Wrong SW Configuration'',L8,I3)')LONEWSW,NSW
ENDIF

!      ----------------------------------------------------------------

!*       5.    INITIALIZE AEROSOL OPTICAL PARAMETERS AND DISTRIBUTION
!              ------------------------------------------------------


!- optical properties
CALL SUAERL
CALL SUAERSN (NTSW,NSW)

!- horizontal distribution      
CALL SUAERH

!- vertical distribution
CALL SUAERV ( KLEV  , PETAH &
  &, CVDAES , CVDAEL , CVDAEU , CVDAED &
  &, RCTRBGA, RCVOBGA, RCSTBGA, RCAEOPS, RCAEOPL, RCAEOPU &
  &, RCAEOPD, RCTRPT , RCAEADK, RCAEADM, RCAEROS &
  &)

!      ----------------------------------------------------------------

!*       6.    INITIALIZE SATELLITE GEOMETRICAL/RADIOMETRIC PARAMETERS
!              -------------------------------------------------------


IF (LEPHYS .AND. NMODE > 1) THEN
  CALL SUSAT
ENDIF

!      ----------------------------------------------------------------

!*       7.    INITIALIZE CLIMATOLOGICAL OZONE DISTRIBUTION
!              --------------------------------------------
!                  (not done here!!!  called from APLPAR as it depends
!                     on model pressure levels!)

!      ----------------------------------------------------------------

!*       8.    SET UP MODEL CONFIGURATION FOR TIME-SPACE INTERPOLATION
!              -------------------------------------------------------


ZTSTEP=MAX(TSTEP,_ONE_)
ZSTPHR=3600._JPRB/ZTSTEP
IRADFR=NRADFR
IF(NRADFR < 0) THEN
  NRADFR=-NRADFR*ZSTPHR+_HALF_
ENDIF
NRADPFR=NRADPFR*NRADFR
IF (MOD(NRADPLA,2) == 0.AND. NRADPLA /= 0) THEN
  NRADPLA=NRADPLA+1
ENDIF

IST1HR=ZSTPHR+0.05_JPRB
ISTNHR=  NLNGR1H *ZSTPHR+0.05_JPRB
IF (MOD(3600._JPRB,ZTSTEP) > 0.1_JPRB) THEN
  801 CONTINUE
  IST1HR=IST1HR+1
  IF (MOD(ISTNHR,IST1HR) /= 0) GO TO 801
ENDIF
NRADSFR=IST1HR
NRADNFR=NRADFR

IF(LRAYFM) THEN
  NRPROMA=NDLON+6+(1-MOD(NDLON,2))
ENDIF

IF(NFRRC /= 0) THEN
  NFRRC=NRADFR
ENDIF


!      ----------------------------------------------------------------

!*       9.    PRINT FINAL VALUES.
!              -------------------

IF (LOUTPUT) THEN
  WRITE(UNIT=KULOUT,FMT='('' COMMON YOERAD '')')
  WRITE(UNIT=KULOUT,FMT='('' LERADI  = '',L5 &
   &,'' LERAD1H = '',L5,'' LECO2VAR = '',L5 &
   &,'' NLNGR1H = '',I2,'' NRADSFR = '',I2)')&
   &LERADI,LERAD1H,LECO2VAR,NLNGR1H,NRADSFR
  WRITE(UNIT=KULOUT,FMT='('' LEPO3RA  = '',L5)')LEPO3RA
  IF(LEPO3RA.AND..NOT.LGPO3) THEN
    WRITE(UNIT=KULOUT,&
     &FMT='('' PROGNOSTIC OZONE PASSED TO RADIATION'',&
     &''(LEPO3RA=.T.) BUT LGPO3=.F.!, CALL ABORT'')')
    CALL ABOR1(' ABOR1 CALLED SUECRAD')
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' NRADFR  = '',I2 &
   &,'' NRADPFR = '',I3 &
   &,'' NRADPLA = '',I2 &
   &,'' NRINT   = '',I1 &
   &,'' NRPROMA = '',I5 &
   &,'' NRADF2C = '',I1 &
   &,'' NRADC2F = '',I1 &
   &)')&
   &NRADFR,NRADPFR,NRADPLA,NRINT,&
   &NRPROMA,NRADF2C,NRADC2F
  WRITE(UNIT=KULOUT,FMT='('' LERADHS= '',L5 &
   &,'' LRRTM = '',L5 &
   &,'' LINHOM= '',L5 &
   &,'' NMODE = '',I1 &
   &,'' NOZOCL= '',I1 &
   &,'' NAER  = '',I1 &
   &)')&
   &LERADHS,LRRTM,LINHOM,NMODE,NOZOCL,NAER
  IF (LHVOLCA) THEN
    WRITE(UNIT=KULOUT,FMT='('' HISTORY OF VOLCANIC AEROSOLS= '',L5)')LHVOLCA
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' LONEWSW= '',L5 &
   &,'' LOWASYF = '',L5 &
   &,'' LOWHSSS = '',L5 &
   &,'' LOIFUEC= '',L5 &
   &)')&
   &LONEWSW,LOWASYF,LOWHSSS,LOIFUEC
  WRITE(UNIT=KULOUT,FMT='('' WARNING! NFRRC SET EQUAL TO NRADFR:''&
   &,'' NFRRC   = '',I2 &
   &)')&
   &NFRRC
  WRITE(UNIT=KULOUT,FMT='('' WARNING! CLOUD OVERLAP ASSUMPT. IS''&
   &,'' NOVLP   = '',I2 &
   &)')&
   &NOVLP
  WRITE(UNIT=KULOUT,FMT='('' IGEO  = '',I1 &
   &,'' LLGEOSE = '',L5 &
   &,'' LLGEOSW = '',L5 &
   &,'' LLGMS   = '',L5 &
   &,'' LLINDSA = '',L5 &
   &,'' LLMTO   = '',L5 &
   &)')&
   &IGEO,LLGEOSE,LLGEOSW,LLGMS,LLINDSA,LLMTO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUECRAD
