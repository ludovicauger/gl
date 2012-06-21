SUBROUTINE GATHERBDY(PRBDY,PRBDYG)

!**** *GATHERBDY*  - Gather a partitioned boundary array to global form

!     Purpose.
!     --------
!           Gather global version of a boundary field RXXX(NGPTOT) array
!           on each PE

!**   Interface.
!     ----------
!        *CALL* *GATHERBDY(PRBDY,PRBDYG)

!        Explicit arguments :
!        --------------------
!        PRBDY (NGPTOT)  : Local version of PRBDY (input)
!        PRBDYG(NGPTOTG) : Global version of PRBDY (output)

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
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original  : 96-05-05
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,MYSETB   ,&
            &MYSENDG  ,MYRECVG  ,NSTA     ,NONL     ,NPTRFRSTLAT,&
            &NFRSTLAT ,NLSTLAT
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGBDY
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NGPTOT   ,NGPTOTMX   ,NGPTOTG
USE YOMLUN   , ONLY : NULERR
USE MPL_MODULE


IMPLICIT NONE

REAL_B ,INTENT(IN)  :: PRBDY(:)
REAL_B ,INTENT(OUT) :: PRBDYG(:)

! === END OF INTERFACE BLOCK ===
REAL_B :: ZPRBDY(NGPTOTG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAPROC, IBPROC, IBUFLEN, IFPT, IGL1,&
             &IGL2, IGLOFF, ILAST, ILEN, ILOFF, ILREC, &
             &IOFF, IRECV, IRECVID, ISEND, ITAG, &
             &ITOTADD, ITOTREC, IV, IW, J, JGL, JLON, JROC

INTEGER_M :: JERR,JTOT,JLEN(NPROC),JOFF(NPROC)

!     ------------------------------------------------------------------

!     1.    Send local spectral arrays to all PEs
!           --------------------------------------------------------
CALL GSTATS(603,0)
JTOT=1
DO JROC=1,NPROC
  CALL PE2SET(JROC,IAPROC,IBPROC,IW,IV)
  IGL1 = NFRSTLAT(IAPROC)
  IGL2 = NLSTLAT(IAPROC)
  IGLOFF = NPTRFRSTLAT(IAPROC)
  JLEN(JROC)=0
  DO JGL=IGL1,IGL2
    JLEN(JROC) = JLEN(JROC)+NONL(IGLOFF+JGL-IGL1,IBPROC)
  ENDDO
  JOFF(JROC)=JTOT-1
  JTOT=JTOT+JLEN(JROC)
ENDDO
CALL GSTATS(603,1)

IF(JTOT-1 /= NGPTOTG) THEN
  WRITE(NULERR,*)'JTOT-1= ',JTOT-1,' NGPTOTG=',NGPTOTG
  CALL ABOR1(' GATHERBDY : COMPUTED WRONG DATA LENGTH')
ENDIF

CALL GSTATS(609,0)
CALL MPL_ALLGATHERV(PRBDY,ZPRBDY,JLEN,KRECVDISPL=JOFF,CDSTRING='GATHERBDY:')
CALL GSTATS(609,1)

IFPT = 1
ITOTREC = 0
ITOTADD = 0

CALL GSTATS(603,0)
DO JROC=1,NPROC
  CALL PE2SET(JROC,IAPROC,IBPROC,IW,IV)
  IOFF = 0
  IF(IAPROC > 1) THEN
    IF( NLSTLAT(IAPROC-1) == NFRSTLAT(IAPROC) )THEN
      ILAST = NLSTLAT(IAPROC-1)-1
    ELSE
      ILAST = NLSTLAT(IAPROC-1)
    ENDIF
    DO J=NFRSTLAT(1),ILAST
      IOFF = IOFF+NLOENG(J)
    ENDDO
  ENDIF
  IGLOFF = NPTRFRSTLAT(IAPROC)
  IGL1 = NFRSTLAT(IAPROC)
  IGL2 = NLSTLAT(IAPROC)
  
!   Store the received data in the global array

  ILEN = 0
  ILOFF = 0
  DO JGL=IGL1,IGL2
    ITOTADD = ITOTADD+NONL(IGLOFF+JGL-IGL1,IBPROC)
    DO JLON=1,NONL(IGLOFF+JGL-IGL1,IBPROC)
      PRBDYG(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,IBPROC)+JLON-1)=&
       &ZPRBDY(JOFF(JROC)+ILEN+JLON+IFPT-1)
    ENDDO
    ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,IBPROC)
    ILOFF = ILOFF + NLOENG(JGL)
  ENDDO
ENDDO
CALL GSTATS(603,1)

IF(ITOTADD /= NGPTOTG) THEN
  WRITE(NULERR,*)'ITOTADD= ',ITOTADD,' NGPTOTG=',NGPTOTG
  CALL ABOR1(' GATHERBDY : DID NOT WORK')
ENDIF

RETURN
END SUBROUTINE GATHERBDY
