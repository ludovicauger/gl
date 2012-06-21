SUBROUTINE CASNDR1(PLOC,PTOT,KDIM,KTAG)


!**** *CASNDR1*  Communicate one real array to the first processor

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CASNDR1(PLOC,PTOT,KDIM,KTAG)

!        Explicit arguments : 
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
!        MPP Group Meteo-France

!     Modifications.
!     --------------
!        Original: 98-02-19 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KTAG



REAL_B :: PLOC(KDIM),PTOT(KDIM),ZBUF(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMSGLEN, ISENDR, ITAG1, ITAGR, JROC

!     ------------------------------------------------------------------

IBFLEN=KDIM

IF ( NPROC > 1 ) THEN

  ITAG1=MTAGGSUM+KTAG
  IF (MYPROC == 1) THEN
    PTOT=PLOC
    DO JROC=1,NPROC-1
      CALL MPL_RECV(ZBUF(1:IBFLEN),KTAG=ITAG1, &
       & KOUNT=IMSGLEN,CDSTRING='CASNDR1:')
      IF (IMSGLEN /= IBFLEN) CALL ABOR1('CASNDR1 : RECEIVED'//&
       &' MESSAGE LENGTH OF WRONG SIZE')
      PTOT=PTOT+ZBUF
    ENDDO
  ELSE
    CALL MPL_SEND(PLOC(1:KDIM),KDEST=NPRCIDS(1),KTAG=ITAG1, &
             &   CDSTRING='CASNDR1:')
  ENDIF
ELSE
  PTOT(:)=PLOC(:)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CASNDR1
