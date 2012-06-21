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
USE YOMGSTATS, ONLY : LSYNCSTATS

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

IF (NPROC > 1) THEN

  DO JOFF=1,IBFLENR,ICHUNK
    ILEN=MIN(ICHUNK,IBFLENR-JOFF+1)
    IEND=JOFF+ILEN-1
    IF (.NOT.LSYNCSTATS) CALL GSTATS(665,0)
    CALL MPL_BROADCAST(PEGRID(JOFF:IEND),KROOT=IOMASTER,KTAG=ITAG1, &
     & CDSTRING='COMMFCE2:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(665,1)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(743,0)
    CALL MPL_BARRIER(CDSTRING='COMMFCE2:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(743,1)
  ENDDO

ENDIF


RETURN
END SUBROUTINE COMMFCE2
