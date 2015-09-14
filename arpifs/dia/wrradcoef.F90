SUBROUTINE WRRADCOEF(YDGEOMETRY,KSTA,KEND,KJUMP,KFIELDSS,PRADTC,PAC)

!**** *WRRADCOEF* - Write out the constants for solar and thermal radiation
!                   MF physics-dynamics interface, level 1

!     Purpose.  Write out the constants for solar and thermal radiation
!     --------  (grid-point transmission coefficients) from work file.

!**   Interface.
!     ----------
!        *CALL* *WRRADCOEF(...)*

!        Explicit arguments :
!        --------------------

!          KSTA          : start adress               (input)
!          KEND          : end adress                 (input)
!          KJUMP         : offset into gp array       (input)
!          KFIELDSS      : number of fields           (input)
!          PRADTC and PAC: transmission coefficients  (input, inout for PAC)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. FILLB - interface to packing routines
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Janiskova

!     Modifications.
!     --------------
!        Original : 99-02-05
!        Modified :
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        K.Yessad (Feb 2010): use YM_RADTC and PRADTC.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMRCOEF , ONLY : YRRCOEF
USE MODULE_RADTC_MIX, ONLY : YM_RADTC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDSS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRADTC(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YM_RADTC%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAC(YDGEOMETRY%YRDIMV%NFLEVG+1,YDGEOMETRY%YRDIMV%NFLEVG+1) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IJUMP, ISTAGPSB,&
 & ISTAGPTB, IWORDS, IWORDT, JLEV, JJ, JK, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fillb.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRRADCOEF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LGLOBRAD=>YRRCOEF%LGLOBRAD, NLATWR=>YRRCOEF%NLATWR, &
 & NLENGTRB=>YRRCOEF%NLENGTRB, SOLRAD=>YRRCOEF%SOLRAD, THERRAD=>YRRCOEF%THERRAD, &
 & TRMATSUM=>YRRCOEF%TRMATSUM, TRWEIGHT=>YRRCOEF%TRWEIGHT)
!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

IF (KFIELDSS /= NFLEVG*YM_RADTC%NDIM) THEN
  ! YM_RADTC%NDIM should be equal to NG3SR if LRCOEF=T.
  CALL ABOR1('WRRADCOEF 1.1: YM_RADTC%NDIM should be equal to NG3SR')
ENDIF

NLATWR=NLATWR+1

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1
IWORDT = NFLEVG+1

!*       1.2       WRITE OUT BUFFER

IJUMP=KJUMP-1
ISTAGPSB = 1+IJUMP*KFIELDSS
ISTAGPTB = 1

!        1.3      SOLAR RADIATION COEFFICIENTS, CORRECTION FACTOR
!                 FOR THERMAL RADIATION AND MATRIX OF THERMAL
!                 RADIATION COEFFICIENTS

! * Radiation transmission coefficients other than Curtis matrix.
DO JLEV=1,NFLEVG
  DO JF=1,YM_RADTC%NDIM
    CALL FILLB(IWORDS,PRADTC(KSTA,JLEV,JF),SOLRAD(:),ISTAGPSB)  
  ENDDO
ENDDO

! * Curtis matrix for thermal radiation for clear sky.
IF (LGLOBRAD) THEN
  IF (NLATWR == NLENGTRB) THEN
    DO JJ=1,NFLEVG+1
      DO JK=1,NFLEVG+1
        PAC(JJ,JK)=TRMATSUM(JJ,JK)/TRWEIGHT(JJ,JK)
      ENDDO
    ENDDO
    DO JLEV=1,NFLEVG+1
      CALL FILLB(IWORDT,PAC(1,JLEV),THERRAD(1,:),ISTAGPTB)  
    ENDDO
  ENDIF
ELSE
  DO JLEV=1,NFLEVG+1
    CALL FILLB(IWORDT,PAC(1,JLEV),THERRAD(NLATWR,:),ISTAGPTB)  
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRRADCOEF',1,ZHOOK_HANDLE)
END SUBROUTINE WRRADCOEF

