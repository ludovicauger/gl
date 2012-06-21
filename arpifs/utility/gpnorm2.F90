SUBROUTINE GPNORM2(KFIELDS,KSTAF,YD_PGPBUF,CDLABEL)

!**** *GPNORM2*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                  DATA STRUCTURES WRITTEN WITH SC2WRG

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        *CALL* *GPNORM2(...)*

!        INPUT:

!        KFIELDS   - number of fields to be extracted from wrk file
!        KSTAF     - first field to be extracted
!        PGPBUF    - memory buffer ( used in case of no real IO)

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        L. Isaksen *ECMWF*

!     MODIFICATIONS.
!     --------------
!       Original : 96-07-07  Based on extgpf.F
!       Y.Tremolet: 03-11-19 Special case when buffer not filled.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     -----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOMLUN, ONLY: NULOUT
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAF 
TYPE(GRIDPOINT_BUFFER),INTENT(IN)    :: YD_PGPBUF 
CHARACTER(LEN=*)  ,INTENT(IN),OPTIONAL :: CDLABEL
REAL(KIND=JPRB) :: ZFIELD(NGPTOT,KFIELDS)
REAL(KIND=JPRB) :: ZGPP(NPROMA,YD_PGPBUF%IFIELDS)

INTEGER(KIND=JPIM) ::  IEND, IPCT, IST, ISTGLO, ITYPE, &
 & JF, JK, JKGLO  
LOGICAL :: LLEVELS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpnorm1.intfb.h"
#include "sc2rdg.intfb.h"

!     -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPNORM2',0,ZHOOK_HANDLE)
IF (.NOT.YD_PGPBUF%LFILLED) THEN
  WRITE(NULOUT,*)'GPNORM2: ',YD_PGPBUF%CLNAME,' not filled.'
ELSE

!--- LOOP OVER NPROMA PACKETS

  IPCT=1
  CALL GSTATS(1216,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IST,IEND,ZGPP,JF,JK)
  DO JKGLO=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(YD_PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)

!---      LOOP OVER NPROMA PACKAGE (Message Passing version)

    DO JF=1,KFIELDS
      DO JK=IST,IEND
        ZFIELD(JKGLO-1+JK,JF) = ZGPP(JK,JF+KSTAF-1)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1216,1)

!--- Now we have all the points in an NGPTOT data structure form
!    and we can calculate grid point norms

  ISTGLO=1
  ITYPE=1
  LLEVELS=.TRUE.
  CALL GPNORM1(ZFIELD,NGPTOT,KFIELDS,ISTGLO,ITYPE,LLEVELS,CDLABEL)

!     -----------------------------------------------------------------
ENDIF ! buffer not filled

IF (LHOOK) CALL DR_HOOK('GPNORM2',1,ZHOOK_HANDLE)
END SUBROUTINE GPNORM2
