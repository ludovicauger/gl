SUBROUTINE EINTER0(KPX,KPY,KPINT)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGUNG    ,NDGUXG    ,NDLUNG    ,NDLUXG, &
         &NDGLG
USE YOMCT0   , ONLY : LRPLANE
USE YOMGEM   , ONLY : NTSTAGP
USE YEMGEO   , ONLY : ELAT1    ,ELAT2    ,EDELX    ,EDELY
USE YOMGC    , ONLY : GM
USE YOMCST   , ONLY : RPI      ,RA

#ifdef DOC

!     PURPOSE.
!     --------
!       Determination of the size of interpolation boxes.

!**   INTERFACE.
!     ----------
!      CALL EINTER0 (KPX,KPY,KPINT)
!     Input :
!       KPX,KPY : equivalent global resolution of data (longitude,latitude)
!     Output :
!       KPINT :  minimum size of interpolation boxes

!     METHOD.
!     -------
!       KPINT must be odd and at least max( KPX*EDELX/(2*PI) , KPY*EDELY/PI) )

!     EXTERNALS : None.
!     ----------

!     AUTHORS.
!     --------

!         D. Giard  MARCH 97 (from INCLI0)
!         Modified 00/09/15 by D. Giard (message passing)
!         Modified 01/03/15 by M. Szczech phasing->al15 (lmessp cleaning)
!    R. El Khatib : 01-12-06 Cleaning sm variables

#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPINT
INTEGER_M :: KPX
INTEGER_M :: KPY


INTEGER_M :: IADL(NDGLG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IP, JI, JJ

!     LOCAL REAL SCALARS
REAL_B :: ZD, ZEPS, ZM, ZP, ZR


ZEPS=1.E-12_JPRB

IADL(1:NDGLG)=NTSTAGP(1:NDGLG)-1

IF (LRPLANE) THEN
  ZM= 1.E10_JPRB
  DO JJ=NDGUNG,NDGUXG
    DO JI=NDLUNG,NDLUXG
      ZM= MIN(ZM,GM(JI+IADL(JJ)))
    ENDDO
  ENDDO
  ZM= ZM*RA
  ZM= MAX(ZEPS,ZM)
  ZR= COS(MAX(ABS(ELAT1),ABS(ELAT2)))
  ZR= MAX(ZEPS,ZR)
ELSE
  ZM= _ONE_
  ZR= _ONE_
ENDIF
ZD= MAX(REAL(KPX,JPRB)/ZR,REAL(2*KPY,JPRB))
ZP= ZD*MAX(EDELX,EDELY)/(_TWO_*RPI*ZM)

IP= MAX(1,INT(ZP))
IF ((ABS(IP-ZP) <= ZEPS) .AND. (MOD(IP,2) == 1)) THEN
  KPINT= IP
ELSE
  KPINT= ((IP+1)/2)*2+1
ENDIF

RETURN
END SUBROUTINE EINTER0
