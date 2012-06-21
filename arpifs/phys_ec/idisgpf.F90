SUBROUTINE IDISGPF(PGLOBAL,PLOCAL)

!**** *isndgpf * - Routine to distribute an input grid point field

!     Purpose.
!     --------
! distribute an input global grid point field to the current processor, 
! as per the NPRGPNS/NPRGPEW distribution.

!**   Interface.
!     ----------
!        *CALL* *isndgpf *

!        Explicit arguments :
!        --------------------
!        PGLOBAL   : grid point field to distribute
!        PLOCAL   : if nproc is 1 then PLOCAL is the distributed field

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-19
!    R. El Khatib : 99-12-28 remove poles rows
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NSTA     ,NONL     ,&
            &NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG


IMPLICIT NONE


REAL_B :: PGLOBAL(NGPTOTG)
REAL_B :: PLOCAL (NGPTOT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IB, IGL1, IGL2, IGLOFF, ILAST, ILEN,&
             &ILOFF, IOFF, J, JGL, JLON


IA=MYSETA
IB=MYSETB

IGLOFF=NPTRFRSTLAT(IA)
IGL1 = NFRSTLAT(IA)
IGL2 = NLSTLAT(IA)

IOFF=0
IF(IA > 1) THEN
  IF( NLSTLAT(IA-1) == NFRSTLAT(IA) )THEN
    ILAST=NLSTLAT(IA-1)-1
  ELSE
    ILAST=NLSTLAT(IA-1)
  ENDIF
  DO J=NFRSTLAT(1),ILAST
    IOFF=IOFF+NLOENG(J)
  ENDDO
ENDIF

ILEN = 0
ILOFF = 0
DO JGL=IGL1,IGL2
  DO JLON=1,NONL(IGLOFF+JGL-IGL1,IB)
    PLOCAL(ILEN+JLON)=PGLOBAL(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,IB)+JLON-1)
  ENDDO
  ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,IB)
  ILOFF = ILOFF + NLOENG(JGL)
ENDDO

RETURN
END SUBROUTINE IDISGPF
