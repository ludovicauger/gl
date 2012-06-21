SUBROUTINE GPNORM3(PGP,KDIM3,KRET,CDLABEL)

!**** *GPNORM3*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                  ARRAYS PGP(NPROMA,NFLEVG,KDIM3,NGPBLKS)

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        *CALL* *GPNORM3(...)*

!        INPUT:

!        KRET      - field number whose norm is to be computed
!        PGP       - Input array

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        M. Hortal  *ECMWF* after L. Isaksen's GPNORM2

!     MODIFICATIONS.
!     --------------
!       Original : 02-03-19  
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     -----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA, NFLEVG, NGPBLKS
USE YOMGEM   , ONLY : NGPTOT
USE YOMCT0   , ONLY : NSPPR


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM3 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP(NPROMA,NFLEVG,KDIM3,NGPBLKS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRET 
CHARACTER(LEN=*)  ,INTENT(IN),OPTIONAL :: CDLABEL
REAL(KIND=JPRB) :: ZFIELD(NGPTOT,NFLEVG)

INTEGER(KIND=JPIM) :: IEND, IST, JF, JK, JKGLO, IBL, ISTGLO, ITYPE
LOGICAL            :: LLEVELS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "gpnorm1.intfb.h"


!     -----------------------------------------------------------------

!--- LOOP OVER NPROMA PACKETS

IF (LHOOK) CALL DR_HOOK('GPNORM3',0,ZHOOK_HANDLE)
IF(KRET > KDIM3) THEN
  CALL ABOR1(' KRET > KDIM3 in GPNORM3')
ENDIF

CALL GSTATS(1223,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IST,IEND,JF,JK,IBL)
DO JKGLO=1,NGPTOT,NPROMA
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

!---      LOOP OVER NPROMA PACKAGE (Message Passing version)

  DO JF=1,NFLEVG
    DO JK=IST,IEND
      ZFIELD(JKGLO-1+JK,JF) = PGP(JK,JF,KRET,IBL)
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1223,1)

!--- Now we have all the points in an NGPTOT data structure form
!    and we can calculate grid point norms

ISTGLO=1
ITYPE=1
LLEVELS=NSPPR>0
CALL GPNORM1(ZFIELD,NGPTOT,NFLEVG,ISTGLO,ITYPE,LLEVELS,CDLABEL)

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPNORM3',1,ZHOOK_HANDLE)
END SUBROUTINE GPNORM3
