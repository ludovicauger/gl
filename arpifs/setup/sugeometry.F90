SUBROUTINE SUGEOMETRY

!**** *SUGEOMETRTRY*  - SETUP MODEL GEOMETRY

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SUGEOMETRY*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      TOMAS WILHELMSSON *ECMWF*
!      Assembled from parts of SU0YOMA and SU0YOMB  2013-08-20

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : LRWSDLR
USE YOMDYNCORE,ONLY : LDYNCORE
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMVV1   , ONLY : DVALH, DVBH
USE YOMVERT  , ONLY : YRVAB
USE SPGEOM_MOD,ONLY : SUSPGEOM
USE IOSTREAM_MIX, ONLY : INI_IOSTREAM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB), ALLOCATABLE :: ZGM(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGNORX(:,:), ZGNORY(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGELAM(:,:), ZGELAT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVALH(:), ZVBH(:)

INTEGER(KIND=JPIM) :: JLEV
CHARACTER(LEN=35)  ::  CLINE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sudim.intfb.h"
#include "suegem_naml.intfb.h"
#include "suegem1a.intfb.h"
#include "suegem1b.intfb.h"
#include "suegem2.intfb.h"
#include "suegeolbc.intfb.h"
#include "suelap.intfb.h"
#include "sugem_naml.intfb.h"
#include "sugem1a.intfb.h"
#include "sugem1b.intfb.h"
#include "sugem2.intfb.h"
#include "sugem3.intfb.h"
#include "suemp.intfb.h"
#include "suetrans.intfb.h"
#include "suinterpolator.intfb.h"
#include "sulap.intfb.h"
#include "sulega.intfb.h"
#include "suelega.intfb.h"
#include "sump.intfb.h"
#include "susta.intfb.h"
#include "sustadlr.intfb.h"
#include "sutrans.intfb.h"
#include "suvert.intfb.h"
#include "suvert2.intfb.h"
#include "suvertdlr.intfb.h"
#include "suvv1.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NIOLEVG=>YRDIMV%NIOLEVG, NFLEVG=>YRDIMV%NFLEVG, &
 & NDGENG=>YRDIM%NDGENG, NDGLG=>YRDIM%NDGLG, NDGSAG=>YRDIM%NDGSAG, &
 & NDLSUR=>YRDIM%NDLSUR)
IF (LHOOK) CALL DR_HOOK('SUGEOMETRY',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CLINE='----------------------------------'

!*    Initialize geometry dimensions
WRITE(NULOUT,*) '------ Set up geometry dimensions  ------',CLINE
CALL SUDIM

!*    Allocate and initialize vertical coordinate
WRITE(NULOUT,*) '---- Set up vertical coordinate -------',CLINE
CALL SUVV1

!*    Initialize geometry (namelist variables); read NAMGEM and NEMGEO
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry (namelist variables) for LAM model -----',CLINE
  ALLOCATE(ZGM(0:NDLSUR,NDGSAG:NDGENG))
  ALLOCATE(ZGNORX(0:NDLSUR,NDGSAG:NDGENG))
  ALLOCATE(ZGNORY(0:NDLSUR,NDGSAG:NDGENG))
  ALLOCATE(ZGELAM(0:NDLSUR,NDGSAG:NDGENG))
  ALLOCATE(ZGELAT(0:NDLSUR,NDGSAG:NDGENG))
  CALL SUEGEM_NAML(ZGM,ZGNORX,ZGNORY,ZGELAM,ZGELAT)
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, (namelist variables) for global model -----',CLINE
  CALL SUGEM_NAML
ENDIF

!*    Setup transforms for this resolution
WRITE(NULOUT,*) '------ Set up transforms for this resolution --',CLINE
IF (LELAM) THEN
  CALL SUETRANS
ELSE
  CALL SUTRANS
ENDIF

!*    Initialize geometry (very first part)
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry, part 1a for LAM model -----',CLINE
  CALL SUEGEM1A
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, part 1a for global model -----',CLINE
  CALL SUGEM1A
ENDIF

!*    Initialize distributed memory partitioning parameters
WRITE(NULOUT,*) '-- Set up distributed mem partition -',CLINE
IF (LELAM) THEN
  CALL SUEMP
ELSE
  CALL SUMP
ENDIF

!*    Initialize geometry variables used for LBC
IF (LELAM) THEN
  WRITE(NULOUT,*) '-- Set up geometry variables used for LBC -',CLINE
  CALL SUEGEOLBC
ENDIF

IF (LELAM) THEN
  !*    Initialize YRCSGLEG (YOMLEG) for LAM models
  WRITE(NULOUT,*) '---- Set up YRCSGLEG for LAM models ----',CLINE
  CALL SUELEGA
ELSE
  !*    Initialize Legendre polynomials and YRCSGLEG (YOMLEG) for spherical geometry
  WRITE(NULOUT,*) '---- Set up Legendre polynomials and YRCSGLEG ----',CLINE
  CALL SULEGA
ENDIF

!*    Initialize Laplace space constants commons
WRITE(NULOUT,*) '---- Set up Laplace space constants -',CLINE
CALL SULAP
IF (LELAM) CALL SUELAP

!*    Initialize vertical geometry
WRITE(NULOUT,*) '---- Set up vertical geometry -------',CLINE
IF (NIOLEVG == 1 .AND. NFLEVG == 1) THEN
  ! for example: 2D models (LR2D=T), conf 923,931,932.
  CALL SUVERT2

  CALL INI_IOSTREAM(PVAH=YRVAB%VAH(0:1),PVBH=YRVAB%VBH(0:1))
ELSE
  CALL SUVERT

  IF (NIOLEVG == NFLEVG) THEN
    CALL INI_IOSTREAM(PVAH=YRVAB%VAH(:),PVBH=YRVAB%VBH(:))
  ELSE
    ! This case is general ; but the case above is kept for safety
    ALLOCATE(ZVALH(0:NIOLEVG))
    ALLOCATE(ZVBH(0:NIOLEVG))
    DO JLEV=0,NIOLEVG
      ZVALH(JLEV)=REAL(DVALH(JLEV),JPRB)/YRVAB%VP00
      ZVBH (JLEV)=REAL(DVBH(JLEV),JPRB)
    ENDDO
    CALL INI_IOSTREAM(KFLEVG=NIOLEVG,PVAH=ZVALH,PVBH=ZVBH)
    DEALLOCATE(ZVALH,ZVBH)
  ENDIF
ENDIF

!*    Initialize standard atmosphere
WRITE(NULOUT,*) '---- Set up standard atmosphere -----',CLINE
CALL SUSTA
IF(LRWSDLR) CALL SUSTADLR

!*    Reset vertical geometry for NH deep-layer model and small planet
IF (LRWSDLR.AND.LDYNCORE) THEN
  WRITE(NULOUT,*) '---- Reset vertical geometry (NH deep-layer) -------',CLINE
  IF (LRWSDLR.AND.LDYNCORE) CALL SUVERTDLR
ENDIF

!*    Initialize horizontal geometry (part 1b) and Legendre polynomials
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry, part 1b for LAM model -----',CLINE
  CALL SUEGEM1B
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, part 1b for global model -------',CLINE
  WRITE(NULOUT,*) '---- Set up Legendre polynomials ----',CLINE
  CALL SUGEM1B
  CALL INI_IOSTREAM(PLATIG=YRCSGLEG%RLATIG(1:NDGLG))
ENDIF

!*    Initialize spectral geometry (GMR,(E)SCGMAP)
WRITE(NULOUT,*) '---- Set up spectral geometry (GMR,(E)SCGMAP) ----',CLINE
CALL SUSPGEOM

!*    Initialize geometry (second part)
!     in particuliar, allocate and fill YRGSGEOM and YRCSGEOM
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry, part 2 for LAM (+ set up biper. fit of gm) ----',CLINE
  CALL SUEGEM2(ZGM,ZGNORX,ZGNORY,ZGELAM,ZGELAT)
  DEALLOCATE(ZGM,ZGNORX,ZGNORY,ZGELAM,ZGELAT)
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, part 2 for global model --------',CLINE
  CALL SUGEM2
ENDIF

!*    Initialize geometry (third part)
!     in particuliar, reallocate and fill NLOEN, NMEN, YRCSGLEG%RLATI
WRITE(NULOUT,*) '---- Set up geometry, part 3 --------',CLINE
CALL SUGEM3

!*    Initialize vertical interpolator
WRITE(NULOUT,*) '---- Set up vertical interpolator -------',CLINE
CALL SUINTERPOLATOR

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGEOMETRY',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUGEOMETRY
