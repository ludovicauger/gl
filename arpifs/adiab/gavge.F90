SUBROUTINE GAVGE(PAVE,KGL1,KGL2,PGPNAUX,PSTOBUF)


!**** *gavge * - Routine to calculate reproducible global average

!     Purpose.
!     --------
! Routine to calculate reproducible global average for one field

!**   Interface.
!     ----------
!        *CALL* *GAVGE(GAVGE(PAVE,KGL1,KGL2,PGPNAUX,PSTOBUF)*

!        Explicit arguments :
!        --------------------
!        PAVE      : The global average of the field (output)
!        KGL1,KGL2 : first and last latitudes
!        PGPNAUX   : Global field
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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,&
            &NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NCOMBFLEN,  NPROCM,&
            &NBSETSP
USE YOMTAG   , ONLY : MTAGGPNORM
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
USE YOMDIM   , ONLY : NDGL
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMLEG   , ONLY : RW


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2


REAL_B :: PGPNAUX (NGPTOTG), PSTOBUF(NGPTOTMX)
REAL_B,INTENT(OUT)   :: PAVE

REAL_B,ALLOCATABLE :: ZCOMBUF(:)

INTEGER_M :: ICOMBFLENP, ITAGGPNORM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IEND, IENLOOP, IERR, IGL1,&
             &IGL2, IGLG, IGLOFF, IGPNMASTER, IGPPC, ILAST, &
             &ILEN, ILENR, ILOFF, INUMCOM, IOFF, &
             &IPOS, IRCV, ISENDER, IST, ISTLOOP, &
             &ITAG, ITAGR, J, JA, JB, JCOM, JGL, JLON, IOFF

!     LOCAL REAL SCALARS
REAL_B :: ZAVE, ZLATOT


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
    ITAG = ITAGGPNORM+MYPROC*200+JCOM
    IST=(JCOM-1)*IGPPC+1
    IEND=MIN(IST+IGPPC-1,NGPTOTMX)
    ZCOMBUF(1:IEND-IST+1)=PSTOBUF(IST:IEND)
    CALL MPE_SEND(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IGPNMASTER),ITAG,0,0,0,IERR)
    IF( IERR < 0 )THEN
      CALL ABOR1(' GAVGE: ERROR IN MPE_SEND')
    ENDIF

    IF (MYPROC == IGPNMASTER) THEN
      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS

          CALL SET2PE(IRCV,JA,JB,0,0)
          ITAG = ITAGGPNORM+IRCV*200+JCOM
          CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IRCV),&
           &ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
          IF( IERR < 0 )THEN
            CALL ABOR1(' GAVGE: ERROR IN MPE_RECV')
          ENDIF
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
          IGL2 = MIN(NDGL,NLSTLAT(JA))
          ILEN = 0
          ILOFF = 0
          DO JGL=IGL1,IGL2
            IGLG=IGLOFF+JGL-IGL1
            ISTLOOP=MAX(1,IST-ILEN)
            IENLOOP=MIN(NONL(IGLG,JB),IEND-ILEN)
            DO JLON=ISTLOOP,IENLOOP
              PGPNAUX(IOFF+ILOFF+NSTA(IGLG,JB)+JLON-1)=PSTOBUF(ILEN+JLON)
            ENDDO
            ILEN = ILEN + NONL(IGLG,JB)
            ILOFF = ILOFF + NLOENG(JGL)
          ENDDO
        ENDDO
      ENDDO
    ENDIF
    CALL MPE_BARRIER(IERR)
    IF( IERR < 0 )THEN
      CALL ABOR1(' GAVGE: ERROR IN MPE_BARRIER')
    ENDIF
  ENDDO
  DEALLOCATE (ZCOMBUF)
ENDIF

! Now PGPNAUX contains the core region for the whole Globe organised
! from N-S and E-W

IF (MYPROC == IGPNMASTER.OR.NPROC == 1) THEN


!       Calculate global average
  IPOS=1
  ZAVE=_ZERO_
  DO JGL=1,NDGL
    ZLATOT=_ZERO_
    DO JLON=1,NLOENG(JGL)
      ZLATOT=ZLATOT+PGPNAUX(IPOS)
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
