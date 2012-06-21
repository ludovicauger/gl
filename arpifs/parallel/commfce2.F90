SUBROUTINE COMMFCE2(PEGRID,KNPTE,KNFLDS)

!**** *COMMFCE2* Communicates Forecast error grid parameters - part 2


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMFCE2(..) 

!        Explicit arguments : PEGRID  - data
!        -------------------- KNPTE, KNFLDS  - dimensions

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
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-05-05 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC  ,NCOMBFLEN
USE YOMTAG   , ONLY : MTAGFCE
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNFLDS
INTEGER_M :: KNPTE



REAL_B :: PEGRID(KNPTE*KNFLDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLENR, ICHUNK, IERR, ILEN, ILREC, IMSGLEN,&
             &IOMASTER, ISENDR, ITAG1, ITAGR, JOFF, JROC,IEND,ISIGN

!     LOCAL REAL SCALARS


IBFLENR=KNPTE*KNFLDS
ICHUNK=MAX(1, NCOMBFLEN/MAX((NPROC-1),1) )
ISIGN=1

IOMASTER=1
ITAG1=MTAGFCE+2

IF (MYPROC == IOMASTER) THEN

  DO JROC=2,NPROC
    DO JOFF=1,IBFLENR,ICHUNK
      ILEN=MIN(ICHUNK,IBFLENR-JOFF+1)
      IEND=JOFF+ILEN-1
      CALL MPL_SEND(PEGRID(JOFF:IEND),KDEST=NPRCIDS(JROC),KTAG=ITAG1, &
             &   CDSTRING='COMMFCE2:')
      CALL MPL_RECV(ISIGN,KSOURCE=NPRCIDS(JROC),KTAG=ITAG1, &
       & KOUNT=ILREC,CDSTRING='COMMFCE2:')
    ENDDO
  ENDDO

ELSE

  IMSGLEN=0
  DO JOFF=1,IBFLENR,ICHUNK
    ILEN=MIN(ICHUNK,IBFLENR-JOFF+1)
    IEND=JOFF+ILEN-1
    CALL MPL_RECV(PEGRID(JOFF:IEND),KSOURCE=NPRCIDS(IOMASTER),KTAG=ITAG1, &
     & KOUNT=ILREC,CDSTRING='COMMFCE2:')
    IMSGLEN=IMSGLEN+ILREC
    CALL MPL_SEND(ISIGN,KDEST=NPRCIDS(IOMASTER),KTAG=ITAG1, &
     & CDSTRING='COMMFCE2:')
  ENDDO
  IF (IMSGLEN /= IBFLENR) CALL ABOR1('COMMFCE2 : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')

ENDIF

! Perform barrier synchronisation to guarantee all processors have
! completed communication

IF( NPROC > 1 )THEN
  CALL MPL_BARRIER(CDSTRING='COMMFCE2:')
ENDIF

RETURN
END SUBROUTINE COMMFCE2
