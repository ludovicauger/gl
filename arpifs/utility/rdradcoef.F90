SUBROUTINE RDRADCOEF(KSTA,KEND,KJUMP,KFIELDSS,PRADTC,PAC)

!**** *RDRADCOEF* - Read out the constants for solar and thermal radiation
!                   MF physics-dynamics interface, level 1

!     Purpose.  Read out the constants for solar and thermal radiation
!     --------  (grid-point transmission coefficients) from work file:
!               they are used in the simplified physics.

!**   Interface.
!     ----------
!        *CALL* *RDRADCOEF(...)*

!        Explicit arguments :
!        --------------------
!          KSTA          : start adress               (input)
!          KEND          : end adress                 (input)
!          KJUMP         : offset into gp array       (input)
!          KFIELDSS      : number of fields           (input)
!          PRADTC and PAC: transmission coefficients  (output)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. EMPTB - interface to packing routines
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Janiskova

!     Modifications.
!     --------------
!        Original : 99-02-09
!        Modified :
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        K.Yessad (Feb 2010): use YM_RADTC and PRADTC.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMRCOEF , ONLY : LGLOBRAD, SOLRAD, THERRAD, NPCKFSR, NEXPBSR, &
 & NPCKFTHR, NEXPBTHR, NLATWR, NLATRD  
USE MODULE_RADTC_MIX, ONLY : YM_RADTC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDSS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRADTC(YRDIM%NPROMA,YRDIMV%NFLEVG,YM_RADTC%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAC(YRDIMV%NFLEVG+1,YRDIMV%NFLEVG+1) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBLOCKSS, IJUMP, IPCKUNITS, ISTAGPSB, &
 & ISTAGPTB, IWORDS, IWORDT, JLEV, JF 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "emptb.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA)
IF (LHOOK) CALL DR_HOOK('RDRADCOEF',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

IF (KFIELDSS /= NFLEVG*YM_RADTC%NDIM) THEN
  ! YM_RADTC%NDIM should be equal to NG3SR if LRCOEF=T.
  CALL ABOR1('RDRADCOEF 1.1: YM_RADTC%NDIM should be equal to NG3SR')
ENDIF

NLATRD=NLATRD+1

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1
IWORDT = NFLEVG+1

!*       1.2       READ OUT BUFFER

IJUMP=KJUMP-1

IF (NPCKFSR == 1) THEN
  ISTAGPSB = 1+IJUMP*KFIELDSS
ELSE
  IBLOCKSS=IJUMP/NPROMA
  IF (IBLOCKSS*NPROMA /= IJUMP)&
   & CALL ABOR1('RDRADCOEF 1.2a: INCONSISTENT WRITING OF PACKED DATA')  
  IPCKUNITS = (NPROMA+NPCKFSR-1)/NPCKFSR
  ISTAGPSB = 1+IPCKUNITS*IBLOCKSS*KFIELDSS
ENDIF

IF (NPCKFTHR == 1) THEN
  ISTAGPTB = 1
ELSE
  CALL ABOR1('RDRADCOEF 1.2b: NPCKFTHR CANNOT BE DIFFERENT THAN 1')
ENDIF

!        1.3      SOLAR RADIATION COEFFICIENTS, CORRECTION FACTOR
!                 FOR THERMAL RADIATION AND MATRIX OF THERMAL
!                 RADIATION COEFFICIENTS

! * Radiation transmission coefficients other than Curtis matrix.
DO JLEV=1,NFLEVG
  DO JF=1,YM_RADTC%NDIM
    CALL EMPTB(IWORDS,PRADTC(KSTA,JLEV,JF),SOLRAD(:),&
     & ISTAGPSB,NPCKFSR,NEXPBSR)  
  ENDDO
ENDDO

! * Curtis matrix for thermal radiation for clear sky.
IF (LGLOBRAD) THEN
  DO JLEV=1,NFLEVG+1
    CALL EMPTB(IWORDT,PAC(1,JLEV),THERRAD(1,:),&
     & ISTAGPTB,NPCKFTHR,NEXPBTHR)  
  ENDDO
ELSE
  DO JLEV=1,NFLEVG+1
    CALL EMPTB(IWORDT,PAC(1,JLEV),THERRAD(NLATRD,:),&
     & ISTAGPTB,NPCKFTHR,NEXPBTHR)  
  ENDDO
ENDIF

!       1.4  UPDATE FOR LATITUDE

IF (NLATRD == NLATWR) THEN
  NLATRD=0
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDRADCOEF',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE RDRADCOEF

