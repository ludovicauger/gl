SUBROUTINE GPNORM3(PGP,KDIM3,KRET,CDLABEL,KLEVS,LDLEVELS)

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
!        M.Hamrud      01-Jul-2006 Revised surface fields

!     -----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA, NFLEVG
USE YOMGEM   , ONLY : NGPTOT
USE YOMCT0   , ONLY : NSPPR


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM3 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP(:,:,:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRET 
CHARACTER(LEN=*)  ,INTENT(IN),OPTIONAL :: CDLABEL
INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL :: KLEVS
LOGICAL           ,INTENT(IN),OPTIONAL :: LDLEVELS
 
REAL(KIND=JPRB),ALLOCATABLE :: ZFIELD(:,:)

INTEGER(KIND=JPIM) :: IEND, IST, JF, JK, JKGLO, IBL, ISTGLO, ITYPE,ILEVS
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
IF(PRESENT(KLEVS)) THEN
  ILEVS = KLEVS
ELSE
  ILEVS = NFLEVG
ENDIF
IF(PRESENT(LDLEVELS)) THEN
  LLEVELS = LDLEVELS
ELSE
  LLEVELS = NSPPR>0
ENDIF
  
ALLOCATE(ZFIELD(NGPTOT,ILEVS))
CALL GSTATS(1223,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IST,IEND,JF,JK,IBL)
DO JKGLO=1,NGPTOT,NPROMA
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

!---      LOOP OVER NPROMA PACKAGE (Message Passing version)

  DO JF=1,ILEVS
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
CALL GPNORM1(ZFIELD,NGPTOT,ILEVS,ISTGLO,ITYPE,LLEVELS,CDLABEL)
DEALLOCATE(ZFIELD)

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPNORM3',1,ZHOOK_HANDLE)
END SUBROUTINE GPNORM3
