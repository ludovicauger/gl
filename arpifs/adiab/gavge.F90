SUBROUTINE GAVGE(PAVE,PSTOBUF)


!**** *gavge * - Routine to calculate reproducible global average

!     Purpose.
!     --------
! Routine to calculate reproducible global average for one field

!**   Interface.
!     ----------
!        *CALL* *GAVGE(GAVGE(PAVE,PSTOBUF)*

!        Explicit arguments :
!        --------------------
!        PAVE      : The global average of the field (output)
!        PSTOBUF   : Local field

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
!        B.P.Edgington *UGAMP*

!     Modifications.
!     --------------
!        This routine : 97-01-30, Based on GPNORM1
!        GPNORM1 : 96-07-07 L. Isaksen *ECMWF*
!        L. Isaksen 98-01-01 : Fix for NPRTRV>1
!        G. Mozdzynski 99-10-06 : reorganisation for OpenMP
!        D.Dent        00-09-01 : MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,&
            &NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NCOMBFLEN,  NPROCM,&
            &NBSETSP
USE YOMTAG   , ONLY : MTAGGPNORM
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
USE YOMDIM   , ONLY : NDGLG
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG  ,NGPTOTMX
USE YOMLEG   , ONLY : RW
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS


IMPLICIT NONE

!     ------------------------------------------------------------------

! * DUMMY:
REAL_B,INTENT(OUT)   :: PAVE
REAL_B,INTENT(INOUT) :: PSTOBUF(NGPTOTMX)

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZGPNAUX(NGPTOTG)
REAL_B,ALLOCATABLE :: ZCOMBUF(:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBUFLEN, IEND, IENLOOP, IGL1,&
             &IGL2, IGLG, IGLOFF, IGPNMASTER, IGPPC, ILAST, &
             &ILEN, ILOFF, INUMCOM, IOFF, &
             &IPOS, IRCV, IST, ISTLOOP, &
             &ITAG, J, JA, JB, JCOM, JGL, JLON, ICOMBFLENP, ITAGGPNORM

! * LOCAL REAL SCALARS:
REAL_B :: ZAVE, ZLATOT

!     ------------------------------------------------------------------

ICOMBFLENP=NCOMBFLEN/NPROC
ITAGGPNORM=MTAGGPNORM

!     Default the average to 0.
PAVE=_ZERO_

!     The global surface pressure average has to be available on the PE that owns
!     wavenumber zero (a_set=NPROCM(0)) and the surface pressure (b_set=NBSETSP)
CALL SET2PE(IGPNMASTER,0,0,NPROCM(0),NBSETSP)
IOFF=0

!     Send data to IGPNMASTER

IF (NPROC > 1) THEN
  IGPPC=ICOMBFLENP
  INUMCOM=(NGPTOTMX-1)/IGPPC+1
  IBUFLEN=IGPPC
  ALLOCATE (ZCOMBUF(IGPPC))
  DO JCOM=1,INUMCOM
    ITAG = ITAGGPNORM
    IST=(JCOM-1)*IGPPC+1
    IEND=MIN(IST+IGPPC-1,NGPTOTMX)
    ZCOMBUF(1:IEND-IST+1)=PSTOBUF(IST:IEND)
    CALL MPL_SEND(ZCOMBUF(1:IBUFLEN),KDEST=NPRCIDS(IGPNMASTER),KTAG=ITAG, &
             &   CDSTRING='GAVGE:')

    IF (MYPROC == IGPNMASTER) THEN
      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS

          CALL SET2PE(IRCV,JA,JB,0,0)
          ITAG = ITAGGPNORM
          CALL MPL_RECV(ZCOMBUF(1:IBUFLEN),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
           & CDSTRING='GAVGE:')
          PSTOBUF(IST:IEND)=ZCOMBUF(1:IEND-IST+1)

!             Take split latitudes into account

          IOFF = 0
          IF(JA > 1) THEN
            IF( NLSTLAT(JA-1) == NFRSTLAT(JA) )THEN
              ILAST = NLSTLAT(JA-1)-1
            ELSE
              ILAST = NLSTLAT(JA-1)
            ENDIF
            DO J=1,ILAST
              IOFF = IOFF+NLOENG(J)
            ENDDO
          ENDIF

          IGLOFF = NPTRFRSTLAT(JA)
          IGL1 = MAX(1,NFRSTLAT(JA))
          IGL2 = MIN(NDGLG,NLSTLAT(JA))
          ILEN = 0
          ILOFF = 0
          DO JGL=IGL1,IGL2
            IGLG=IGLOFF+JGL-IGL1
            ISTLOOP=MAX(1,IST-ILEN)
            IENLOOP=MIN(NONL(IGLG,JB),IEND-ILEN)
            DO JLON=ISTLOOP,IENLOOP
              ZGPNAUX(IOFF+ILOFF+NSTA(IGLG,JB)+JLON-1)=PSTOBUF(ILEN+JLON)
            ENDDO
            ILEN = ILEN + NONL(IGLG,JB)
            ILOFF = ILOFF + NLOENG(JGL)
          ENDDO
        ENDDO
      ENDDO
    ENDIF
    IF (.NOT.LSYNCSTATS) CALL GSTATS(735,0)
    CALL MPL_BARRIER(CDSTRING='GAVGE:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(735,1)
  ENDDO
  DEALLOCATE (ZCOMBUF)
ELSE
  ZGPNAUX(:) = PSTOBUF(:)
ENDIF

! Now PGPNAUX contains the core region for the whole Globe organised
! from N-S and E-W

IF (MYPROC == IGPNMASTER.OR.NPROC == 1) THEN


!       Calculate global average
  IPOS=1
  ZAVE=_ZERO_
  DO JGL=1,NDGLG
    ZLATOT=_ZERO_
    DO JLON=1,NLOENG(JGL)
      ZLATOT=ZLATOT+ZGPNAUX(IPOS)
      IPOS=IPOS+1
    ENDDO
    ZAVE=ZAVE+ZLATOT*RW(JGL)/NLOENG(JGL)
  ENDDO
  IF ((IPOS-1) /= NGPTOTG) THEN
    CALL ABOR1(' GAVGE: ERROR IN CALCULATING AVERAGE')
  ENDIF

  WRITE(NULOUT,'(A,E21.15)') '  GAVGE OUTPUT: AVERAGE= ',ZAVE

  PAVE=ZAVE

ENDIF


RETURN
END SUBROUTINE GAVGE
