SUBROUTINE SUCUMF(KSMAX)

!     THIS ROUTINE DEFINES DISPOSABLE PARAMETERS FOR MASSFLUX SCHEME

!          M.TIEDTKE         E.C.M.W.F.    2/89

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *INIPHY*

!          MODIFICATIONS
!          -------------
!          P. Bechtold 2003-2013       Cleaning and revision of entrainment rates
!                                      options implicit, tracers, perturb, stand atmos
!                                      adding scaling factors for different planet
!                                      (modified gravity)
!                                      add options for diurnal cycle over land
!          P. Lopez, ECMWF (Oct 2007)  Put reading of NAMCUMF back in.
!          R. Forbes, May 2008         Changed factor in RTAUMEL from 
!                                      1.5 to 0.66
!          N. Semane+P.Bechtold     04-10-2012 Add RCORIOI/RPLRG/RPLDARE/RHOUR/RCVRFACTOR for small planet
!          T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG,RHOUR
USE YOMLUN   , ONLY : NULOUT, NULNAM
USE YOMDIMV  , ONLY : YRDIMV
USE YOECUMF  , ONLY : ENTRORG   ,ENTRDD   ,&
 & ENTSHALP ,DETRPEN  ,RMFCMAX  ,RMFCMIN  ,RMFDEPS  ,RDEPTHS  ,&
 & ENTSTPC1 ,ENTSTPC2 ,&
 & RPRCON   ,RTAU     ,RTAUA    ,RTAU0     ,RCAPDCYCL,&
 & RCUCOV   ,RCPECONS ,RTAUMEL  ,RHEBC    ,RCVRFACTOR,&
 & LMFPEN   ,LMFSCV   ,LMFMID   ,LMFSMOOTH,LMFWSTAR ,LMFUVDIS,&
 & LMFDD    ,LMFDUDV  ,LMFCUCA  ,LMFPROFP ,&
 & RMFSOLUV ,RMFSOLTQ ,RMFSOLCT,&
 & RMFCFL   ,RMFLIC   ,RMFLIA   ,RUVPER   ,&
 & NJKT1    ,NJKT2    ,NJKT3    ,NJKT4    ,NJKT5    ,NJKT6
USE YOMSTA  , ONLY : YRSTA
USE YOMDYNCORE, ONLY : RPLRADI, RPLRG, RPLDARE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX
INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "namcumf.nam.h"
#include "posnam.intfb.h"

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG)
IF (LHOOK) CALL DR_HOOK('SUCUMF',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

!     1.           SPECIFY PARAMETERS FOR MASSFLUX-SCHEME
!                  --------------------------------------
!Nota:     RPLRG is a scaling factor when gravity or scale height of planet
!          is changed (eg for small planet), but for earth =1


!     DETRPEN: AVERAGE DETRAINMENT RATE FOR PENETRATIVE CONVECTION (1/M)
!     -------

DETRPEN=0.75E-4_JPRB*RPLRG

!         NOTA:SHALLOW/DEEP ENTRAINMENT RATES ARE 
!              VERTICALLY SCALED BY FUNCTION  (qs/qsb)**3

!     ENTRORG: ENTRAINMENT FOR POSITIVELY BUOYANT DEEP/SHALLOW CONVECTION 1/(M)
!     -------
ENTRORG =1.75E-3_JPRB*RPLRG

!     ENTSHALP: SHALLOW ENTRAINMENT DEFINED AS ENTSHALP*ENTRORG
ENTSHALP=2.0_JPRB

!     ENTSTPC1,2: SHALLOW ENTRAINMENT CONSTANTS FOR TRIGGER TEST PARCEL ONLY
ENTSTPC1=0.8_JPRB
ENTSTPC2=2.E-4_JPRB

!     ENTRDD: AVERAGE ENTRAINMENT RATE FOR DOWNDRAFTS
!     ------

ENTRDD =3.0E-4_JPRB*RPLRG

!     RMFCMAX:   MAXIMUM MASSFLUX VALUE ALLOWED FOR UPDRAFTS ETC
!     -------

RMFCMAX=1._JPRB*RPLDARE

!     RMFCMIN:   MINIMUM MASSFLUX VALUE (FOR SAFETY)
!     -------

RMFCMIN=1.E-10_JPRB

!     RMFDEPS:   FRACTIONAL MASSFLUX FOR DOWNDRAFTS AT LFS
!     -------

RMFDEPS=0.30_JPRB

!     RDEPTHS:   MAXIMUM ALLOWED SHALLOW CLOUD DEPTH (Pa)
!     -------

RDEPTHS=2.E4_JPRB

!     RPRCON:    COEFFICIENTS FOR DETERMINING CONVERSION FROM CLOUD WATE
!     ------

RPRCON =1.4E-3_JPRB*RPLRG

!                COEFFICIENTS FOR RAIN EVAPORATION BELOW CLOUD
!                AND MELTING
!                ---------------------------------------------
!     RCPECONS:  KESSLER COEFFICIENT
!     RCVRFACTOR:  KESSLER FACTOR FOR EVAPORATION (KESSLER,1969): CONVECTIVE RAIN FLUX (R)--> R/RCVRFACTOR
!     RCUCOV:    ASSUMED CONVECTIVE CLOUD COVER
!     RTAUMEL:   MELTING TIME SCALE
!     RHEBC:     CRITICAL RELATIVE HUMIDITY BELOW CLOUD  FOR EVAPORATION

RCUCOV=0.05_JPRB
RCPECONS=5.44E-4_JPRB/RG
RCVRFACTOR=5.09E-3_JPRB/RPLRG
RTAUMEL=5._JPRB*RHOUR*RPLDARE*0.66_JPRB
RHEBC=0.9_JPRB !for water, for land it is  modified in cuflxn

!     SET ADJUSTMENT TIME SCALE FOR CAPE CLOSURE AS A FUNCTION
!     OF MODEL RESOLUTION

!     Cy32r1 and earlier:
!     convective adjustment time TAU=RTAU
!     RTAU IS 20 MINUTES FOR RESOLUTIONS HIGHER THAN TL319
!     RTAU IS 10 MINUTES FOR RESOLUTIONS HIGHER THAN TL511
!     RTAU IS 1 HOUR FOR ANY OTHER RESOLUTION
!     --------------------------------------------------------

RTAU=3600.0_JPRB
IF (KSMAX > 319) RTAU=1200.0_JPRB
IF (KSMAX > 511) RTAU=600.0_JPRB

!     from Cy32r3 onward:
!     CONVECTIVE ADJUSTMENT TIME TAU=Z_cld/W_cld*rtau
!     WHERE RTAU (unitless) NOW ONLY REPRESENTS THE RESOLUTION DEPENDENT PART

RTAU=1.0_JPRB+0.33_JPRB*RPLRADI*REAL(799)/REAL(KSMAX)
RTAU=MIN(3.0_JPRB,RTAU)
! RTAU might be optimised by RTAU*RTAUA
RTAUA=1.0_JPRB

!     LOGICAL SWITCHES
!     ----------------

LMFPEN  =.TRUE.   ! deep convection
LMFSCV  =.TRUE.   ! shallow convection
LMFMID  =.TRUE.   ! mid-level convection
LMFDD   =.TRUE.   ! use downdrafts
LMFDUDV =.TRUE.   ! use convective momentum transport
LMFUVDIS=.TRUE.   ! use kinetic energy dissipation (addit T-tendency)
LMFCUCA =.FALSE.  ! modulate cloud base mass flux with CA or other 2D field
LMFPROFP=.FALSE.  ! perturb input T,q profile


!     MASSFLUX SOLVERs FOR MOMEMTUM AND TRACERS
!     0: EXPLICIT 0-1 SEMI-IMPLICIT >=1: IMPLICIT
!     -------------------------------------------

RMFSOLUV=1.0_JPRB  ! mass flux solver for momentum
RMFSOLTQ=1.0_JPRB  ! mass flux solver for T and q 
RMFSOLCT=1.0_JPRB  ! mass flux solver for chemical tracers
LMFSMOOTH=.FALSE.  ! Smoothing of mass fluxes top/bottom for Tracers
LMFWSTAR=.FALSE.   ! Grant w* closure for shallow convection

RCAPDCYCL=2.0_JPRB ! 0= no CAPE diurnal cycle correction
                   ! 1=    CAPE - HS
                   ! 2=    CAPE - subcloud CAPE

RMFLIC=1.0_JPRB    ! use CFL mass flux limit (1) or absolut limit (0)
RMFLIA=0.0_JPRB    ! value of absolut mass flux limit


!     RMFCFL:     MASSFLUX MULTIPLE OF CFL STABILITY CRITERIUM
!     -------

IF (RMFSOLTQ > 0.5_JPRB) THEN
  IF( REAL(KSMAX)/RPLRADI>=511 ) THEN
    RMFCFL=3.0_JPRB
  ELSE
    RMFCFL=5.0_JPRB
  ENDIF
ELSE
  RMFCFL=1.0_JPRB
ENDIF

!     UPDRAUGHT VELOCITY PERTURBATION FOR IMPLICIT (M/S)
!     --------------------------------------------------

RUVPER=0.3_JPRB


CALL POSNAM(NULNAM,'NAMCUMF')
READ(NULNAM,NAMCUMF)
RTAU=RTAU*RTAUA

IF(RCAPDCYCL==1.0_JPRB) THEN
  RTAU0=3.0_JPRB
ELSEIF(RCAPDCYCL==2.0_JPRB) THEN
  RTAU0=1.0_JPRB/RTAU
ENDIF

!     TOP INTEGER LEVELS (cheaper computations)
!     -----------------------------------------

NJKT1=2
NJKT2=2
NJKT3=NFLEVG-2
DO JLEV=NFLEVG,2,-1
  IF(YRSTA%STPRE(JLEV) > 350.E2_JPRB)NJKT1=JLEV
  IF(YRSTA%STPRE(JLEV) >  60.E2_JPRB)NJKT2=JLEV
  IF(YRSTA%STPRE(JLEV) > 950.E2_JPRB)NJKT3=JLEV
  IF(YRSTA%STPRE(JLEV) > 850.E2_JPRB)NJKT4=JLEV
  IF(YRSTA%STPRE(JLEV) > 500.E2_JPRB)NJKT5=JLEV
  IF(YRSTA%STPRE(JLEV) > 700.E2_JPRB)NJKT6=JLEV
ENDDO
NJKT3=MIN(NFLEVG-2,NJKT3)

WRITE(NULOUT,*)'SUCUMF: NJKT1=',NJKT1,' NJKT2=',NJKT2,' NJKT3=',NJKT3
WRITE(UNIT=NULOUT,FMT='('' COMMON YOECUMF '')')
WRITE(UNIT=NULOUT,FMT='('' LMFMID = '',L5 &
 & ,'' LMFDD = '',L5,'' LMFDUDV = '',L5 &
 & ,'' RTAU = '',E12.5,'' s-1'')') &
 & LMFMID,LMFDD,LMFDUDV,RTAU  
WRITE(UNIT=NULOUT,FMT='('' RMFSOLUV = '',E12.5 &
 & ,'' RMFSOLTQ = '',E12.5,'' RMFSOLCT = '',E12.5)') &
 & RMFSOLUV ,RMFSOLTQ ,RMFSOLCT  

IF (LHOOK) CALL DR_HOOK('SUCUMF',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUCUMF
