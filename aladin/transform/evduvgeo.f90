SUBROUTINE EVDUVGEO(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)


#include "tsmbkind.h"

USE YOMLAP   , ONLY : MYMS
USE YOMDIM   , ONLY : NSPEC2   ,NDGLG    ,NUMP
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ   ,NSTAGP   ,NLOENG
USE YOMGC    , ONLY : GM
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *EVDUVGEO*  - Compute spectral geographical wind from spectral Vor, Div & real mean wind.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EVDUVGEO(KFLSUR,KLEV,PVOR,PDIV,PMEANU,PMEANV,PU,PV)

!        Explicit arguments :
!        --------------------
!           KFLSUR : overdimension for levels
!           KLEV   : actual number of levels
!           PVOR   : Vorticity
!           PDIV   : Divergence
!           PMEANU : Mean U
!           PMEANV : Mean V
!           PU     : Geographical wind along X axis
!           PV     : Geographical wind along Y axis


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 98-03-30 from espvduv etc.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KFLSUR, KLEV
REAL_B, INTENT(IN)  :: PVOR(KFLSUR,NSPEC2), PDIV(KFLSUR,NSPEC2)
REAL_B, INTENT(IN)  :: PMEANU(KFLSUR), PMEANV(KFLSUR)
REAL_B, INTENT(OUT) :: PU(KFLSUR,NSPEC2), PV(KFLSUR,NSPEC2)


! === END OF INTERFACE BLOCK ===
REAL_B :: ZUB(KFLSUR), ZVB(KFLSUR)
REAL_B, ALLOCATABLE :: ZUVR(:,:), ZSPEC(:,:)
REAL_B, ALLOCATABLE :: ZFFTUV(:,:), ZFFTVD(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, ILEI, IM, IU, IV, IVOR, JGL, JLEV, JLON, JMLOC


INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
END INTERFACE
!      -----------------------------------------------------------


!*       1.    TRANSFORM VOR, DIV & MEAN WIND INTO REDUCED WIND
!              ------------------------------------------------

IVOR=1
IDIV=2*KLEV+1
IU  =1
IV  =2*KLEV+1

ILEI=4*KLEV
ALLOCATE(ZFFTUV(NDGLSUR,ILEI))
ALLOCATE(ZFFTVD(NDGLSUR,ILEI))

DO JMLOC=1,NUMP

  IM=MYMS(JMLOC)
  ZFFTVD(:,:)=_ZERO_
  ZFFTUV(:,:)=_ZERO_

  CALL EPRFI1B(IM,ZFFTVD(1,IVOR),PVOR,1,KLEV)
  CALL EPRFI1B(IM,ZFFTVD(1,IDIV),PDIV,1,KLEV)

  ZUB(1:KLEV)=PMEANU(1:KLEV) ! copy to avoid an explicit interface
  ZVB(1:KLEV)=PMEANV(1:KLEV) ! copy to avoid an explicit interface
  CALL EVDUV(IM,KLEV,ZFFTVD(1,IVOR),ZFFTVD(1,IDIV),ZFFTUV(1,IU),&
   &ZFFTUV(1,IV),ZUB,ZVB)

  CALL EUPDSPB(IM,1,KLEV,ZFFTUV(1,IU),PU)
  CALL EUPDSPB(IM,1,KLEV,ZFFTUV(1,IV),PV)

ENDDO

DEALLOCATE(ZFFTUV)
DEALLOCATE(ZFFTVD)

!*       2.    MULTIPLY BY MAP FACTOR
!              ----------------------

ALLOCATE(ZSPEC(KFLSUR,NSPEC2))

IF (LMESSP) THEN

  ALLOCATE(ZUVR(NGPTOT,KLEV))

  ZSPEC(:,:)=PU(:,:) ! copy to avoid an explicit interface
  CALL ESPEREEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
  DO JLEV = 1,KLEV
    ZUVR(1:NGPTOT,JLEV) = ZUVR(1:NGPTOT,JLEV)*GM(1:NGPTOT)
  ENDDO
  CALL EREESPEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
  PU(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

  ZSPEC(:,:)=PV(:,:) ! copy to avoid an explicit interface
  CALL ESPEREEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
  DO JLEV = 1,KLEV
    ZUVR(1:NGPTOT,JLEV) = ZUVR(1:NGPTOT,JLEV)*GM(1:NGPTOT)
  ENDDO
  CALL EREESPEDM(KFLSUR,KLEV,ZSPEC,ZUVR)
  PV(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

ELSE

  ALLOCATE(ZUVR(NBDYSZ,KLEV))

  ZSPEC(:,:)=PU(:,:) ! copy to avoid an explicit interface
  CALL ESPEREESM(KFLSUR,KLEV,ZSPEC,ZUVR)
  DO JGL = 1, NDGLG
    DO JLEV = 1, KLEV
      DO JLON = 1, NLOENG(JGL)
        ZUVR(JLON+NSTAGP(JGL),JLEV) = ZUVR(JLON+NSTAGP(JGL),JLEV)&
         &*GM(JLON+NSTAGP(JGL))
      ENDDO
    ENDDO
  ENDDO
  CALL EREESPESM(KFLSUR,KLEV,ZSPEC,ZUVR)
  PU(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

  ZSPEC(:,:)=PV(:,:) ! copy to avoid an explicit interface
  CALL ESPEREESM(KFLSUR,KLEV,ZSPEC,ZUVR)
  DO JGL = 1, NDGLG
    DO JLEV = 1, KLEV
      DO JLON = 1, NLOENG(JGL)
        ZUVR(JLON+NSTAGP(JGL),JLEV) = ZUVR(JLON+NSTAGP(JGL),JLEV)&
         &*GM(JLON+NSTAGP(JGL))
      ENDDO
    ENDDO
  ENDDO
  CALL EREESPESM(KFLSUR,KLEV,ZSPEC,ZUVR)
  PV(:,:)=ZSPEC(:,:) ! copy to avoid an explicit interface

ENDIF

DEALLOCATE(ZUVR)
DEALLOCATE(ZSPEC)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EVDUVGEO
