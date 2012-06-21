SUBROUTINE STORE (KN,KFLAG,KREC,PFIELD)

!***  *STORE* - store/retrieve state vector for Lanczos routines

!**   Purpose.
!     --------

!**   Interface.
!     *CALL* *STORE(..)*

!        Explicit arguments :
!        --------------------
!        KN     : length of state vector
!        KFLAG  : mode flag
!               : KFLAG=1 - store Q
!               : KFLAG=2 - retrieve Q
!               : KFLAG=3 - store P
!               : KFLAG=4 - retrieve P
!        KREC   : record number                                  
!        PFIELD : state vector

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See Lanczos code

!     Externals.
!     ----------
!      MIO routines

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Roberto Buizza  and Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-08-24


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMLCZ   , ONLY : RLANBUF  ,NITERL   ,NFLAN    ,NBLLAN   ,LIOLAN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLAG
INTEGER_M :: KN
INTEGER_M :: KREC



!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPMAXLL

PARAMETER (JPMAXLL=2)
REAL_B :: ZBUF(NBLLAN)
REAL_B :: PFIELD(KN)
INTEGER_M :: LOC

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IBUFS, ILEN, IMAXRECS, IREC, J

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSTORE

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


!     --------------------------------------------------

!*    1.  PREPARE IO BUFFERS.
!     -----------------------

IF(LIOLAN.AND.KN > NBLLAN) THEN
  WRITE(NULOUT,*) 'STORE: KN > NBLLAN ',KN,NBLLAN
  CALL ABOR1 ('STORE: KN > NBLLAN')
ENDIF
IF(KFLAG <= 2) THEN
  IREC=JPMAXLL+KREC
ELSE
  IF(KREC > JPMAXLL) THEN
    WRITE(NULOUT,*) 'STORE: KREC > JPMAXLL',KREC,JPMAXLL
    CALL ABOR1 ('STORE: KREC > JPMAXLL')
  ENDIF
  IREC=KREC
ENDIF
IF(IREC > NITERL+2) THEN
  WRITE(NULOUT,*) 'STORE: IREC > NITERL+2 ',IREC,NITERL+2
  CALL ABOR1('STORE: IREC > NITERL+2')
ENDIF

!     --------------------------------------------------

!*    2.  ACTUAL STORE/RESTORE OF THE PAIR OF VECTORS.
!     ------------------------------------------------


LLSTORE=KFLAG == 1.OR.KFLAG == 3
IF (LLSTORE) THEN

  IF(LIOLAN) THEN
    DO J=1,KN
      ZBUF(J)=PFIELD(J)
    ENDDO
    IMAXRECS=NITERL
    IBUFS=1
    CALL MIOBUFR(NFLAN,IBUFS,ZDUM,ZDUM,NBLLAN)
    CALL MIOSREC(NFLAN,0,0,IMAXRECS,0,0)
    IBUF=LOC(ZBUF)
    CALL MIOWRITE(NFLAN,IREC,NBLLAN,IBUF,'WAIT')
  ELSE
    DO J=1,KN
      RLANBUF(J,IREC)=PFIELD(J)
    ENDDO
  ENDIF
ELSE
  IF(LIOLAN) THEN
    IMAXRECS=NITERL
    IBUFS=1
    CALL MIOBUFR(NFLAN,IBUFS,ZDUM,ZDUM,NBLLAN)
    CALL MIOSREC(NFLAN,0,0,IMAXRECS,0,0)
    IBUF=LOC(ZBUF)
    ILEN=0
    CALL MIOREAD(NFLAN,IREC,ILEN,IBUF,'WAIT')
    IF(ILEN /= NBLLAN) CALL ABOR1 ('STORE: ILEN /= NBLLAN')
    DO J=1,KN
      PFIELD(J)=ZBUF(J)
    ENDDO
  ELSE
    DO J=1,KN
      PFIELD(J)=RLANBUF(J,IREC)
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE STORE
