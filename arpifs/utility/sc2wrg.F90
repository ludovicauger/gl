SUBROUTINE SC2WRG(YDDIM,YD_PGPBUF,KJUMP,KSTA,KEND,PGP,KFSTA,KFEND,KPROMA)

!**** *SC2WRG* - Write out gridpoint array to work file

!     Purpose.  Write out the gridpoint array to work file
!     --------  or alternativly copy to grid-point buffer.
!               Optionally the fields are packed before writing out.

!**   Interface.
!     ----------
!        *CALL* *SC2WRG(...)*

!        Explicit arguments :  
!        --------------------  PGPBUF - grid-point buffer     (output)
!                              KJUMP - points to first column 
!                                    processed by this call   (input)
!                              KSTA    - start address        (input)
!                              KEND    - end adress           (input)
!                              PGP     - input array          (input)
!                              KFSTA   - starting field       (input,optional)
!                              KFEND   - ending field         (input,optional)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. 
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud  *ECMWF*
!      Original : 92-08-01

!     Modifications.
!     --------------
!      Modified : 02-03-19 G Mozdzynski - support KFSTA, KFEND
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE GRIDPOINT_BUFFERS_MIX , ONLY : GRIDPOINT_BUFFER

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
TYPE(GRIDPOINT_BUFFER),INTENT(INOUT) :: YD_PGPBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN),OPTIONAL    :: KPROMA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP(YDDIM%NPROMA,YD_PGPBUF%IFIELDS) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KFSTA 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KFEND 

INTEGER(KIND=JPIM) :: IJUMP,ISTA,IWORDS,JF,ISTAGPB,II,J,I1,I2
INTEGER(KIND=JPIM) :: IPROMA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SC2WRG',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDDIM%NPROMA)
!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

IF(PRESENT(KPROMA))THEN
  IPROMA=KPROMA
ELSE
  IPROMA=NPROMA
ENDIF

IF( .NOT. ASSOCIATED (YD_PGPBUF%GPBUF)) THEN
  WRITE(NULERR,*)'SC2WRG:GRID-POINT BUFFER NOT ALLOCATED',YD_PGPBUF%CLNAME
  CALL ABOR1('SC2WRG:GRID-POINT BUFFER NOT ALLOCATED')
ENDIF

!*       1.1       CALCULATE LENGTHS

ISTAGPB = 0
IWORDS  = KEND-KSTA+1

!*       1.3       COPY TO GRIDPOINT BUFFER

IJUMP = KJUMP-1
ISTA = ISTAGPB+1+IJUMP*YD_PGPBUF%IFIELDS

IF( PRESENT(KFSTA).AND.PRESENT(KFEND) )THEN
  I1=KFSTA
  I2=KFEND
ELSE
  I1=1
  I2=YD_PGPBUF%IFIELDS
ENDIF
II = ISTA
DO JF=I1,I2
  II=ISTAGPB+1+IJUMP*YD_PGPBUF%IFIELDS+(JF-1)*IWORDS
  DO J=1,IWORDS
    YD_PGPBUF%GPBUF(II) = PGP(KSTA+J-1,JF)
    II = II+1
  ENDDO
ENDDO
ISTA = II

IF(ISTA > YD_PGPBUF%IBLEN+1) THEN
  WRITE(NULERR,*)YD_PGPBUF%CLNAME, ISTA,YD_PGPBUF%IBLEN
  CALL ABOR1('SC2WRG:GRID-POINT BUFFER TOO SMALL')
ENDIF

YD_PGPBUF%LFILLED = .TRUE.

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SC2WRG',1,ZHOOK_HANDLE)
END SUBROUTINE SC2WRG
