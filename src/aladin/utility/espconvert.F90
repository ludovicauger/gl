SUBROUTINE ESPCONVERT(YDGEOMETRY,LDMODEL_TO_FILE)

!**** *ESPCONVERT*  - Spectral array conversion

!     Purpose.
!     --------
!        To convert model spectral fields into the fields actually written on file
!        NH variables are scaled.

!**   Interface.
!     ----------
!        *CALL* *ESPCONVERT(LDMODEL_TO_FILE)

!        Explicit arguments :
!        --------------------
!           LDMODEL_TO_FILE : .TRUE. to convert from model to file

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        EUVGEOVD - compute geographical wind from Vor, Div & mean wind
!        EVDUVGEO - compute Vor, Div & mean wind from geographical wind

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30
!    R. El Khatib : 03-05-14 New interfaces euvgeovd/evduvgeo
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   07-Oct-2004  Cleaning interfaces
!        A.Bogatchev   15-04-2013 NFLEVL and NFLSUR => YOMDIMV
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  
USE YOMSP    , ONLY : SPA3

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
LOGICAL           ,INTENT(IN)    :: LDMODEL_TO_FILE 

!     ------------------------------------------------------------------

REAL(KIND=JPRB), ALLOCATABLE :: ZSPUGEO(:,:), ZSPVGEO(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPVOR (:,:), ZSPDIV (:,:)

INTEGER(KIND=JPIM) :: JJ, JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "evduvgeo.intfb.h"
#include "euvgeovd.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCONVERT',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, NFLSUR=>YDGEOMETRY%YRDIMV%NFLSUR, &
 & NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2)
!     ------------------------------------------------------------------

IF (LDMODEL_TO_FILE) THEN

!*       1.    FROM MODEL FIELDS TO FILE
!              -------------------------

  ALLOCATE(ZSPUGEO(NFLSUR,NSPEC2))
  ALLOCATE(ZSPVGEO(NFLSUR,NSPEC2))
  CALL EVDUVGEO(YDGEOMETRY,SPA3%VOR,SPA3%DIV,SPA3%UB,SPA3%VB,ZSPUGEO,ZSPVGEO)
  DO JLEV=1,NFLEVL
    DO JJ=1,NSPEC2
      SPA3%VOR(JLEV,JJ)=ZSPUGEO(JLEV,JJ) ! overwrite SPA3%VOR with U.GEO
      SPA3%DIV(JLEV,JJ)=ZSPVGEO(JLEV,JJ) ! overwrite SPA3%DIV with V.GEO
    ENDDO
  ENDDO
  DEALLOCATE(ZSPUGEO)
  DEALLOCATE(ZSPVGEO)

ELSE

!*       2.    FROM FILE FIELDS TO MODEL
!              -------------------------

  ALLOCATE(ZSPVOR(NFLSUR,NSPEC2))
  ALLOCATE(ZSPDIV(NFLSUR,NSPEC2))
! Actually : SPA3%VOR=U.GEO, SPA3%DIV=V.GEO
  CALL EUVGEOVD(YDGEOMETRY,SPA3%VOR,SPA3%DIV,ZSPVOR,ZSPDIV,SPA3%UB,SPA3%VB)
  DO JLEV=1,NFLEVL
    DO JJ=1,NSPEC2
      SPA3%VOR(JLEV,JJ)=ZSPVOR(JLEV,JJ)
      SPA3%DIV(JLEV,JJ)=ZSPDIV(JLEV,JJ)
    ENDDO
  ENDDO
  DEALLOCATE(ZSPVOR)
  DEALLOCATE(ZSPDIV)

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPCONVERT',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCONVERT
