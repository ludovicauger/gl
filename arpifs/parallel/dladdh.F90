SUBROUTINE DLADDH(KLALIST)

!**** *DLADDH* Communicate communication tables for
!              latitude bands to master process


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *dladdh(..)

!        Explicit arguments : KLALIST    - Array of latitude band numbers
!        -------------------- 


!        Implicit arguments :
!        --------------------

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original: 95-10-01 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULERR
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDDH2
USE YOMMPI   , ONLY : MINTET
USE YOMMDDH  , ONLY : NDHKD
USE YOMPADDH , ONLY : NGLALIST
USE MPL_MODULE


IMPLICIT NONE


INTEGER_M :: KLALIST(NDHKD+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IBFLEN, IERR, IMSGLEN, ITAG1, JROC


IBFLEN=NDHKD+1

ITAG1=MTAGDDH2

!    master creates global communication table

IF (MYPROC == 1) THEN
  DO I=1,NDHKD+1
    NGLALIST(I,1)=KLALIST(I)
  ENDDO

!    master receives local tables

  DO JROC=2,NPROC
    CALL MPL_RECV(NGLALIST(1:IBFLEN,JROC),KSOURCE=NPRCIDS(JROC),KTAG=ITAG1, &
     & KOUNT=IMSGLEN,CDSTRING='DLADDH:')
    IF (IMSGLEN /= IBFLEN) THEN
      WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,IBFLEN
      CALL ABOR1('DLADDH: RECEIVED'//' MESSAGE LENGTH OF WRONG SIZE')
    ENDIF

  ENDDO
  IBFLEN=(NDHKD+1)*NPROC
  DO JROC=2,NPROC
    CALL MPL_SEND(NGLALIST(1:IBFLEN,1),KDEST=NPRCIDS(JROC),KTAG=ITAG1, &
             &   CDSTRING='DLADDH:')
  ENDDO

ELSE

!     IF NOT MASTER SEND LOCAL TABLE TO MASTER AND RECEIVE GLOBAL TABLE

  CALL MPL_SEND(KLALIST(1:IBFLEN),KDEST=NPRCIDS(1),KTAG=ITAG1, &
           &   CDSTRING='DLADDH:')
  IBFLEN=(NDHKD+1)*NPROC
  CALL MPL_RECV(NGLALIST(1:IBFLEN,1),KSOURCE=NPRCIDS(1),KTAG=ITAG1, &
   & KOUNT=IMSGLEN,CDSTRING='DLADDH:')
  IF (IMSGLEN /= IBFLEN) THEN
    WRITE(NULERR,*)' MASTERRECV: IMSGLEN,IBFLEN ',IMSGLEN,IBFLEN
    CALL ABOR1('DLADDH: RECEIVED'//' MESSAGE LENGTH OF WRONG SIZE')
  ENDIF
ENDIF

RETURN
END SUBROUTINE DLADDH




