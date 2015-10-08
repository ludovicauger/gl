SUBROUTINE SUFPWFPBUF(YDGEOMETRY)

!**** *SUFPWFPBUF*  - INITIALIZE BUFFER WFPBUF, WHICH CONTAINS THE WORKING FIELDS
!                   FOR HORIZONTAL INTERPOLATIONS : SIZE OF THE BOX, INDEXES
!                   AND WEIGHTS

!     PURPOSE.
!     --------
!        READ OR COMPUTE INPUT/OUTPUT LAND-SEA MASK, COMPUTE WEIGHTS AND INDEX,
!        (computes MLAT,MLON,MLOS,MLONN,MLOSS,WSTD04,WSTD12,WSTDML).

!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.
!       All points are used for multi-linear interpolations.

!       DM-environment is the one of departure geometry.


!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      see below.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-01-29 Remove SM aspects.
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      K.Yessad : 27-02-2007  Optimisations of distributed memory in FULL-POS.
!      K. Yessad (oct 2010): multi-linear interpolations.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TMWFPB and TCSGLEG
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      P.Marguinaud (Oct 2014) Initializations for PREP fields interpolations
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM    ,LALLOPR
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMFPC   , ONLY : LFPML_STD,RFPCR_STD, NFPSFXINT
USE YOMFPG   , ONLY : NFPRGPL_DEP,RFPLA_DEP,RFPLO_DEP,RFPGMS_DEP,LFPOSBUF
USE YOMWFPDS , ONLY : LWSTD12  ,LWSTD04  ,LQUAD
USE YOMWFPB  , ONLY : YRMWFPB  ,WSTD04   ,WSTD12   ,WSTDML
USE YEMGEO   , ONLY : YREGEO
USE YOMCST   , ONLY : RPI      ,RA
USE EINT_MOD , ONLY : YRFP

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZDLAT(NFPRGPL_DEP,4),ZDLO(NFPRGPL_DEP,0:3,4)
REAL(KIND=JPRB) :: ZRGMSD(NFPRGPL_DEP)
REAL(KIND=JPRB) :: ZMSD

INTEGER(KIND=JPIM) :: IBINL, J
LOGICAL :: LLML

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "suhow1.intfb.h"
#include "suhox1.intfb.h"
#include "suhow2.intfb.h"
#include "suehow1.intfb.h"
#include "suehox1.intfb.h"
#include "suehow2.intfb.h"

!-----------------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('SUFPWFPBUF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGENFPH=>YDDIM%NDGENFPH, NDGLG=>YDDIM%NDGLG, &
 & NDGSAFPH=>YDDIM%NDGSAFPH, NDGUXG=>YDDIM%NDGUXG, NDLUXG=>YDDIM%NDLUXG, &
 & EDELX=>YREGEO%EDELX, EDELY=>YREGEO%EDELY, &
 & NLOENG=>YDGEM%NLOENG, R4JP=>YDGEM%R4JP, RC2M1=>YDGEM%RC2M1, &
 & RC2P1=>YDGEM%RC2P1, RSTRET=>YDGEM%RSTRET, &
 & NFRSTLOFF=>YDMP%NFRSTLOFF)
!-----------------------------------------------------------------------------

! 1. Compute adresses & linear weights
!    ---------------------------------

LLML=LFPML_STD

! * departure grid: 1/(local geographic mesh-size).
IF (LWSTD04.OR.LWSTD12) THEN
  IF (LELAM) THEN
    ! * departure grid mapping factor is assumed to be close to 1 everywhere.
    ZMSD=SQRT(0.5_JPRB*(EDELX*EDELX+EDELY*EDELY))
    ZRGMSD(:)=1._JPRB/ZMSD
  ELSE
    ZMSD=RPI*RA/REAL(NDGLG,JPRB)
    DO J=1,NFPRGPL_DEP
      ZRGMSD(J)=(RC2P1+RC2M1*SIN(RFPLA_DEP(J)))/(2._JPRB*RSTRET*ZMSD)
    ENDDO
  ENDIF
ENDIF

IF (LFPOSBUF) THEN
  IF (LQUAD) THEN
    IBINL=0
  ELSE
    IBINL=1
  ENDIF
  ALLOCATE(YRMWFPB%MLAT(NFPRGPL_DEP),YRMWFPB%MLON(NFPRGPL_DEP),YRMWFPB%MLOS(NFPRGPL_DEP))
  ! allocated anyway because they are dummies:
  ALLOCATE(YRMWFPB%MLONN(NFPRGPL_DEP),YRMWFPB%MLOSS(NFPRGPL_DEP))

  IF (NFPSFXINT > 0) THEN
    ALLOCATE(YRMWFPB%MLATA(NFPRGPL_DEP))
    ALLOCATE(YRMWFPB%MLONA(NFPRGPL_DEP,2*YRFP%NSLWIDE))
  ELSE
    ALLOCATE(YRMWFPB%MLATA(0))
    ALLOCATE(YRMWFPB%MLONA(0,0))
  ENDIF

  IF (LALLOPR) THEN
    WRITE(NULOUT,9990) 'MLAT     ',SIZE(YRMWFPB%MLAT),SHAPE(YRMWFPB%MLAT)
    WRITE(NULOUT,9990) 'MLON     ',SIZE(YRMWFPB%MLON),SHAPE(YRMWFPB%MLON)
    WRITE(NULOUT,9990) 'MLOS     ',SIZE(YRMWFPB%MLOS),SHAPE(YRMWFPB%MLOS)
    WRITE(NULOUT,9990) 'MLONN    ',SIZE(YRMWFPB%MLONN),SHAPE(YRMWFPB%MLONN)
    WRITE(NULOUT,9990) 'MLOSS    ',SIZE(YRMWFPB%MLOSS),SHAPE(YRMWFPB%MLOSS)
    WRITE(NULOUT,9990) 'MLATA    ',SIZE(YRMWFPB%MLATA),SHAPE(YRMWFPB%MLATA)
    WRITE(NULOUT,9990) 'MLONA    ',SIZE(YRMWFPB%MLONA),SHAPE(YRMWFPB%MLONA)
  ENDIF
  IF (LELAM) THEN

    CALL SUEHOW1(NDGSAFPH,NDGENFPH,NFRSTLOFF,NFPRGPL_DEP,&
     & IBINL,LLML,RFPLA_DEP,RFPLO_DEP,&
     & EDELX,EDELY,1,NDLUXG,1,NDGUXG,&
     & YRMWFPB%MLAT,YRMWFPB%MLON,YRMWFPB%MLONN,YRMWFPB%MLOS,YRMWFPB%MLOSS,ZDLAT,ZDLO)

    IF (NFPSFXINT > 0) THEN
      CALL SUEHOX1(NDGSAFPH,NDGENFPH,NFRSTLOFF,NFPRGPL_DEP,&
       & RFPLA_DEP,RFPLO_DEP,&
       & EDELX,EDELY,1,NDLUXG,1,NDGUXG,YRMWFPB%MLATA,YRMWFPB%MLONA)
    ENDIF

  ELSE

    CALL SUHOW1(NDGSAFPH,NDGENFPH,NFRSTLOFF,NFPRGPL_DEP,&
     & R4JP,RPI,NLOENG(NDGSAFPH+NFRSTLOFF:),YRCSGLEG%RLATIG(NDGSAFPH+NFRSTLOFF:),&
     & IBINL,LLML,RFPLA_DEP,RFPLO_DEP,&
     & YRMWFPB%MLAT,YRMWFPB%MLON,YRMWFPB%MLONN,YRMWFPB%MLOS,YRMWFPB%MLOSS,ZDLAT,ZDLO)

    IF (NFPSFXINT > 0) THEN
      CALL SUHOX1(NDGSAFPH,NDGENFPH,NFRSTLOFF,NFPRGPL_DEP,&
       & R4JP,RPI,NLOENG(NDGSAFPH+NFRSTLOFF),YRCSGLEG%RLATIG(NDGSAFPH+NFRSTLOFF:),&
       & RFPLA_DEP,RFPLO_DEP,&
       & YRMWFPB%MLATA,YRMWFPB%MLONA)
    ENDIF

  ENDIF
ENDIF


! 3. Compute weights without mask
!    ----------------------------

IF (LWSTD04.OR.LWSTD12) THEN
  WRITE (NULOUT,*) ' SUFPWFPBUF: max ratio DX_arr/DX_dep:',MAXVAL(ZRGMSD*RFPGMS_DEP)
  WRITE (NULOUT,*) ' SUFPWFPBUF: min ratio DX_arr/DX_dep:',MINVAL(ZRGMSD*RFPGMS_DEP)
ENDIF

! 3.1 For quadratic interpolations or mixed quadratic+multi-linear interpolations

IF (LWSTD12) THEN
  WRITE (NULOUT,*) ' SUFPWFPBUF: weights STD12 computed'
  IBINL=12
  ALLOCATE(WSTD12(NFPRGPL_DEP,IBINL))
  ALLOCATE(WSTDML(NFPRGPL_DEP,5:16))
  IF (LALLOPR) THEN
    WRITE(NULOUT,9990) 'WSTD12   ',SIZE(WSTD12),SHAPE(WSTD12)
    WRITE(NULOUT,9990) 'WSTDML   ',SIZE(WSTDML),SHAPE(WSTDML)
  ENDIF
  IF (LELAM) THEN
    CALL SUEHOW2(NFPRGPL_DEP,RFPCR_STD,ZRGMSD,RFPGMS_DEP,IBINL,LLML,&
     & ZDLAT,ZDLO,EDELY,WSTD12,WSTDML)  
  ELSE
    CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,NFPRGPL_DEP,RFPCR_STD,&
     & YRCSGLEG%RLATIG(NDGSAFPH+NFRSTLOFF:),ZRGMSD,RFPGMS_DEP,IBINL,LLML,YRMWFPB%MLAT,&
     & ZDLAT,ZDLO,WSTD12,WSTDML)
  ENDIF
ENDIF

! 3.2 For bilinear interpolations or multi-linear interpolations

IF (LWSTD04) THEN
  WRITE (NULOUT,*) ' SUFPWFPBUF: weights STD04 computed'
  IBINL=4
  ALLOCATE(WSTD04(NFPRGPL_DEP,IBINL))
  IF (.NOT. ALLOCATED (WSTDML)) THEN
  ALLOCATE(WSTDML(NFPRGPL_DEP,5:16))
  ENDIF
  IF (LALLOPR) THEN
    WRITE(NULOUT,9990) 'WSTD04   ',SIZE(WSTD04),SHAPE(WSTD04)
    WRITE(NULOUT,9990) 'WSTDML   ',SIZE(WSTDML),SHAPE(WSTDML)
  ENDIF
  IF (LELAM) THEN
    CALL SUEHOW2(NFPRGPL_DEP,RFPCR_STD,ZRGMSD,RFPGMS_DEP,IBINL,LLML,&
     & ZDLAT,ZDLO,EDELY,WSTD04,WSTDML)  
  ELSE
    CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,NFPRGPL_DEP,RFPCR_STD,&
     & YRCSGLEG%RLATIG(NDGSAFPH+NFRSTLOFF:),ZRGMSD,RFPGMS_DEP,IBINL,LLML,YRMWFPB%MLAT,&
     & ZDLAT,ZDLO,WSTD04,WSTDML)
  ENDIF
ENDIF


9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!-----------------------------------------------------------------------------


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPWFPBUF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPWFPBUF
