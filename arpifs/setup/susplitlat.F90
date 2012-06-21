SUBROUTINE SUSPLITLAT

!**** *susplitlat * - Calculate switches that control split latitude logic

!     Purpose.
!     --------
!           Initialize variables in yommp

!**   Interface.
!     ----------
!        *CALL* *SUSPLITLAT *

!        Explicit arguments :
!        --------------------  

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
!        Original : 95-10-01
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,LOUTPUT
USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NULTPP   ,NPTRLS   ,&
            &NONL     ,NPTRLSTLAT,NFRSTLAT ,NLSTLAT  ,LSNDS    ,&
            &LRCVS    ,LSNDN    ,LRCVN    ,NSNDS    ,NSNDN    ,&
            &NPTRFLOFF
USE YOMDIM   , ONLY : NDGENL
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JB


!      -----------------------------------------------------------------

!     Set up switches to control split latitude communication

IF (NPRGPNS == 1) THEN
  LSNDS = .FALSE.
  LRCVS = .FALSE.
  LSNDN = .FALSE.
  LRCVN = .FALSE.
ELSE
  IF (MYSETA == 1) THEN
    LSNDS = .FALSE.
    LRCVS = .FALSE.
  ELSE
    IF (NLSTLAT(MYSETA-1) == NPTRLS(MYSETA)) THEN
      LSNDS = .TRUE.
      LRCVS = .FALSE.
    ELSEIF (NFRSTLAT(MYSETA) ==  NPTRLS(MYSETA-1)+NULTPP(MYSETA-1)-1) THEN
      LSNDS = .FALSE.
      LRCVS = .TRUE.
    ELSE
      LSNDS = .FALSE.
      LRCVS = .FALSE.
    ENDIF
  ENDIF
  IF (MYSETA == NPRGPNS) THEN
    LSNDN = .FALSE.
    LRCVN = .FALSE.
  ELSE
    IF (NLSTLAT(MYSETA) == NPTRLS(MYSETA+1)) THEN
      LSNDN = .FALSE.
      LRCVN = .TRUE.
    ELSEIF (NFRSTLAT(MYSETA+1) ==  NPTRLS(MYSETA)+NULTPP(MYSETA)-1) THEN
      LSNDN = .TRUE.
      LRCVN = .FALSE.
    ELSE
      LSNDN = .FALSE.
      LRCVN = .FALSE.
    ENDIF
  ENDIF
ENDIF
IF (LRCVS) THEN
  IF (NONL(NPTRFLOFF+1,MYSETB) == 0) LRCVS = .FALSE.
ENDIF
IF (LRCVN) THEN
  IF (NONL(NPTRFLOFF+NDGENL,MYSETB) == 0) LRCVN = .FALSE.
ENDIF
NSNDS = 0
NSNDN = 0
DO JB=1,NPRGPEW
  IF (MYSETA > 1) THEN
    IF (NONL(NPTRFLOFF,JB) > 0) THEN
      NSNDS=NSNDS+1
    ENDIF
  ENDIF
  IF (MYSETA < NPRGPNS) THEN
    IF (NONL(NPTRLSTLAT(MYSETA)+1,JB) > 0) THEN
      NSNDN=NSNDN+1
    ENDIF
  ENDIF
ENDDO

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='('' OUTPUT FROM ROUTINE SUSPLITLAT '')')
  WRITE(UNIT=NULOUT,FMT='('' LSNDS, LSNDN, LRCVS, LRCVN ,NSNDS, NSNDN'')')
  WRITE(UNIT=NULOUT,FMT='(1X,4L7,2I7)') LSNDS, LSNDN, LRCVS,&
   &LRCVN,&
   &NSNDS, NSNDN
ENDIF

RETURN
END SUBROUTINE SUSPLITLAT
