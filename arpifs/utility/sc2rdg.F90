SUBROUTINE SC2RDG(YDDIM,YD_PGPBUF,KJUMP,KSTA,KEND,PGP,KFSTA,KFEND,KPROMA)

!**** *SC2RDG* - Read in gridpoint array from work file

!     Purpose.  Read in gridpoint array from
!     --------  workfile or alternativly copy from grid-point buffer.

!**   Interface.
!     ----------
!        *CALL* *SC2RDG(...)

!        --------------------  PGPBUF  - grid-point buffer
!                              KJUMP   - points to first column
!                                        processed by this call
!                              KSTA    - starting point in pct
!                              KEND    - end point in pct     
!                              PGP     - output array   
!                              KFSTA   - starting field (optional)
!                              KFEND   - ending field (optional)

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
!      G Mozdzynski : 02-03-19 - support KFSTA, KFEND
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
TYPE(GRIDPOINT_BUFFER),INTENT(IN)    :: YD_PGPBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGP(YDDIM%NPROMA,YD_PGPBUF%IFIELDS) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KFSTA 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KFEND 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: KPROMA 

INTEGER(KIND=JPIM) :: IJUMP, ISTA, IWORDS, JF, J,&
 & ISTAGPB,II,I1,I2,IPROMA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SC2RDG',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDDIM%NPROMA)
!     ------------------------------------------------------------------

!*       1.    READ IN GRIDPOINT ARRAY.
!              ------------------------

IF(PRESENT(KPROMA))THEN
  IPROMA=KPROMA
ELSE
  IPROMA=NPROMA
ENDIF
IF( .NOT. ASSOCIATED (YD_PGPBUF%GPBUF)) THEN
  WRITE(NULERR,*)'SC2RDG:GRID-POINT BUFFER NOT ALLOCATED ',YD_PGPBUF%CLNAME
  CALL ABOR1('SC2RDG:GRID-POINT BUFFER NOT ALLOCATED')
ENDIF
IF( .NOT.YD_PGPBUF%LFILLED) THEN
  WRITE(NULERR,*)'SC2RDG:GRID-POINT BUFFER NOT FILLED ',YD_PGPBUF%CLNAME
  CALL ABOR1('SC2RDG:GRID-POINT BUFFER NOT FILLED')
ENDIF
ISTAGPB = 0
IWORDS = KEND-KSTA+1

!*       1.3       COPY FROM GRIDPOINT BUFFER

IJUMP=KJUMP-1
ISTA=ISTAGPB+1+IJUMP*YD_PGPBUF%IFIELDS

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
      PGP(KSTA+J-1,JF) = YD_PGPBUF%GPBUF(II)
      II = II+1
    ENDDO
ENDDO
ISTA = II

IF(ISTA > YD_PGPBUF%IBLEN+1) THEN
  WRITE(NULERR,*)YD_PGPBUF%CLNAME, ISTA,YD_PGPBUF%IBLEN
  CALL ABOR1('SC2RDG:GRID-POINT BUFFER TOO SMALL')
ENDIF
  
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SC2RDG',1,ZHOOK_HANDLE)
END SUBROUTINE SC2RDG
