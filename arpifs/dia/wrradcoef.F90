SUBROUTINE WRRADCOEF(KSTA,KEND,KJUMP,KFIELDSS,PRADTC,PAC)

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMRCOEF , ONLY : LGLOBRAD, SOLRAD, NLENGTRB, THERRAD, &
 & NPCKFSR, NEXPBSR, NPCKFTHR, NEXPBTHR, NLATWR, TRWEIGHT, TRMATSUM
USE MODULE_RADTC_MIX, ONLY : YM_RADTC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDSS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRADTC(YRDIM%NPROMA,YRDIMV%NFLEVG,YM_RADTC%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAC(YRDIMV%NFLEVG+1,YRDIMV%NFLEVG+1) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBLOCKSS, IJUMP, IPCKUNITS, ISTAGPSB, &
 & ISTAGPTB, IWORDS, IWORDT, JLEV, JJ, JK, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fillb.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA)
IF (LHOOK) CALL DR_HOOK('WRRADCOEF',0,ZHOOK_HANDLE)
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

IF (NPCKFSR == 1) THEN
  ISTAGPSB = 1+IJUMP*KFIELDSS
ELSE
  IBLOCKSS=IJUMP/NPROMA
  IF (IBLOCKSS*NPROMA /= IJUMP)&
   & CALL ABOR1('WRRADCOEF 1.2a: INCONSISTENT WRITING OF PACKED DATA')  
  IPCKUNITS = (NPROMA+NPCKFSR-1)/NPCKFSR
  ISTAGPSB = 1+IPCKUNITS*IBLOCKSS*KFIELDSS
ENDIF

IF (NPCKFTHR == 1) THEN
  ISTAGPTB = 1
ELSE
  CALL ABOR1('WRRADCOEF 1.2b: NPCKFTHR CANNOT BE DIFFERENT THAN 1')
ENDIF

!        1.3      SOLAR RADIATION COEFFICIENTS, CORRECTION FACTOR
!                 FOR THERMAL RADIATION AND MATRIX OF THERMAL
!                 RADIATION COEFFICIENTS

! * Radiation transmission coefficients other than Curtis matrix.
DO JLEV=1,NFLEVG
  DO JF=1,YM_RADTC%NDIM
    CALL FILLB(IWORDS,PRADTC(KSTA,JLEV,JF),SOLRAD(:),&
     & ISTAGPSB,NPCKFSR,NEXPBSR)  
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
      CALL FILLB(IWORDT,PAC(1,JLEV),THERRAD(1,:),&
       & ISTAGPTB,NPCKFTHR,NEXPBTHR)  
    ENDDO
  ENDIF
ELSE
  DO JLEV=1,NFLEVG+1
    CALL FILLB(IWORDT,PAC(1,JLEV),THERRAD(NLATWR,:),&
     & ISTAGPTB,NPCKFTHR,NEXPBTHR)  
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRRADCOEF',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE WRRADCOEF

