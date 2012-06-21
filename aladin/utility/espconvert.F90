SUBROUTINE ESPCONVERT(LDMODEL_TO_FILE)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SPVOR    ,SPDIV
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMDIM   , ONLY : NSPEC2   ,NFLEVL   ,NFLSUR

#ifdef DOC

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
LOGICAL,     INTENT(IN) :: LDMODEL_TO_FILE

REAL_B, ALLOCATABLE :: ZSPUGEO(:,:), ZSPVGEO(:,:)
REAL_B, ALLOCATABLE :: ZSPVOR (:,:), ZSPDIV (:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ, JLEV


INTERFACE
#include "evduvgeo.h"
#include "euvgeovd.h"
END INTERFACE
!      -----------------------------------------------------------


IF (LDMODEL_TO_FILE) THEN

!*       1.    FROM MODEL FIELDS TO FILE
!              -------------------------

  ALLOCATE(ZSPUGEO(NFLSUR,NSPEC2))
  ALLOCATE(ZSPVGEO(NFLSUR,NSPEC2))
  CALL EVDUVGEO(SPVOR,SPDIV,SPUB,SPVB,ZSPUGEO,ZSPVGEO)
  DO JLEV=1,NFLEVL
    DO JJ=1,NSPEC2
      SPVOR(JLEV,JJ)=ZSPUGEO(JLEV,JJ) ! overwrite SPVOR with U.GEO
      SPDIV(JLEV,JJ)=ZSPVGEO(JLEV,JJ) ! overwrite SPDIV with V.GEO
    ENDDO
  ENDDO
  DEALLOCATE(ZSPUGEO)
  DEALLOCATE(ZSPVGEO)

ELSE

!*       2.    FROM FILE FIELDS TO MODEL
!              -------------------------

  ALLOCATE(ZSPVOR(NFLSUR,NSPEC2))
  ALLOCATE(ZSPDIV(NFLSUR,NSPEC2))
! Actually : SPVOR=U.GEO, SPDIV=V.GEO
  CALL EUVGEOVD(SPVOR,SPDIV,ZSPVOR,ZSPDIV,SPUB,SPVB)
  DO JLEV=1,NFLEVL
    DO JJ=1,NSPEC2
      SPVOR(JLEV,JJ)=ZSPVOR(JLEV,JJ)
      SPDIV(JLEV,JJ)=ZSPDIV(JLEV,JJ)
    ENDDO
  ENDDO
  DEALLOCATE(ZSPVOR)
  DEALLOCATE(ZSPDIV)

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPCONVERT
