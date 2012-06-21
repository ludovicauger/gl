SUBROUTINE COSSMQ(PGLOB,PDOM,PCOL)
!**** *COSSMQ*  - SURFACE OF LOCAL MASQ

!     Purpose.
!     --------
!     EVALUATE THE SURFACE OF THE LOCAL MASQ

!**   Interface.
!     ----------
!        *CALL* *COSSMQ

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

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


!     Modifications.
!     --------------

!                  Original : 98-02-15 
!     ------------------------------------------------------------------
#include "tsmbkind.h"

USE YOMCT0    , ONLY : LMESSP,NPRGPEW
USE YOMDIM    , ONLY : NFLEVL,NDGENL,NDGSAG,NDGENG
USE YOMDYN    , ONLY : SIDELP
USE YOMLUN    , ONLY : NULOUT
USE YOMGEM    , ONLY : NSTAGP,NLOENG
USE YOMGC     , ONLY : GELAM,GELAT,GM
USE YOMLEG    , ONLY : RW
USE YOMCST    , ONLY : RPI
USE YOMLCZ    , ONLY : NLEVMIN ,NLEVMAX,ALON1,ALON3,ALAT1,ALAT3
USE YOMMP     , ONLY : MYLEVS,MYLATS,MYSETB,NSTA,NONL,NPTRFLOFF
!     ------------------------------------------------------------------

IMPLICIT NONE
REAL_B, INTENT(OUT) :: PGLOB,PDOM,PCOL
REAL_B :: ZGM,ZGELAM,ZGELAT
REAL_B :: ZSGLOBL,ZSDOML,ZDPL

!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDLAT, IENDLON, IGLG, ILEV, IROF, ISTLAT,&
             &ISTLON, JGL, JLEV, JLON


!     0. init part
!     ----------------      
ZGM=_ZERO_
ZGELAT=_ZERO_
ZGELAM=_ZERO_
ZSGLOBL=_ZERO_
ZSDOML=_ZERO_
ZDPL=_ZERO_

WRITE(*,*)ALAT1,ALAT3,ALON1,ALON3

!     1. vertical part
!     ----------------
DO JLEV=1,NFLEVL
  ILEV=MYLEVS(JLEV)
  IF((ILEV >= NLEVMIN).AND.(ILEV <= NLEVMAX)) THEN
    ZDPL=ZDPL+SIDELP(ILEV)
  ENDIF
ENDDO
WRITE(NULOUT,*)"COSSMQ ZDPL",ZDPL
WRITE(*,*)"COSSMQ ZDPL",ZDPL
IF(NPRGPEW > 1) THEN
  CALL GATHERSUM(ZDPL,PCOL,1)
ELSE
  PCOL=ZDPL
ENDIF


!     2. horizontal part
!     ------------------
IF(LMESSP) THEN
  ISTLAT=1
  IENDLAT=NDGENL
ELSE
  ISTLAT=NDGSAG
  IENDLAT=NDGENG
ENDIF

DO JGL=ISTLAT,IENDLAT
  IGLG=MYLATS(JGL)
  IF(LMESSP) THEN
    IROF=NSTAGP(JGL)-1
  ELSE
    IROF=NSTAGP(JGL)
  ENDIF
  ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
  IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
  DO JLON=ISTLON,IENDLON
    IROF=IROF+1
    ZGM=GM(IROF)
    ZGELAT=GELAT(IROF)
    ZGELAM=GELAM(IROF)
    ZSGLOBL=ZSGLOBL+RW(IGLG)/(ZGM**2*NLOENG(IGLG))

    IF(ALON1 < ALON3) THEN
      IF (ZGELAT >= ALAT3.AND.&
       &ZGELAT <= ALAT1.AND.&
       &(ZGELAM >= ALON1.AND.&
       &ZGELAM <= ALON3)    ) THEN

        ZSDOML=ZSDOML+RW(IGLG)/(ZGM**2*NLOENG(IGLG))

      ENDIF
    ELSE
      IF (ZGELAT >= ALAT3.AND.&
       &ZGELAT <= ALAT1.AND.&
       &((ZGELAM >= ALON1.AND.&
       &ZGELAM <= _TWO_*RPI).OR.&
       &(ZGELAM >= _ZERO_  .AND.&
       &ZGELAM <= ALON3))  ) THEN

        ZSDOML=ZSDOML+RW(IGLG)/(ZGM**2*NLOENG(IGLG))
      ENDIF
    ENDIF
  ENDDO
ENDDO

WRITE(NULOUT,*)"COSSMQ ZSGLOBL",ZSGLOBL
CALL GATHERSUM(ZSGLOBL,PGLOB,1)
CALL GATHERSUM(ZSDOML,PDOM,1)

RETURN
END SUBROUTINE COSSMQ
