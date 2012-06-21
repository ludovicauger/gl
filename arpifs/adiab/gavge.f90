SUBROUTINE GAVGE(PAVE,PFLD,KDIM,KSTGLO,KTYPE,KGL1,KGL2)

!**** *gavge * - Routine to calculate reproducible global average

!     Purpose.
!     --------
! Routine to calculate reproducible global average for one field

!**   Interface.
!     ----------
!        *CALL* *GAVGE(PFLD,KDIM,KSTGLO,KTYPE) *

!        Explicit arguments :
!        --------------------
!        PAVE     : The global average of the field (output)
!        PFLD     : if nproc is > 1 then PFLD is the distributed field
!        KDIM     : work dimension
!        KSTGLO   : Offset identifying where actual work package starts
!        KTYPE    : =1 If field only contains points from real Globe
!                   =2 If field contains extension point and latitudes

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,&
            &NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NCOMBFLEN,  NPROCM,&
            &NBSETSP
USE YOMTAG   , ONLY : MTAGGPNORM
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
USE YOMDIM   , ONLY : NDGL
USE YOMSC2   , ONLY : NSTABUF
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMLEG   , ONLY : RW


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2



INTEGER_M,INTENT(IN) :: KDIM,KSTGLO,KTYPE
REAL_B,INTENT(IN)    :: PFLD (KDIM)
REAL_B,INTENT(OUT)   :: PAVE

REAL_B,ALLOCATABLE :: ZCOMBUF(:)

!     ZSTOBUF and ZGPNAUX should persist between calls when NPROMA
!     striding is used.
REAL_B,POINTER :: ZSTOBUF(:)
REAL_B,POINTER :: ZGPNAUX(:)
SAVE ZSTOBUF,ZGPNAUX,IOFF
DATA IOFF/0/

INTEGER_M :: ICOMBFLENP, ITAGGPNORM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IEND, IENDP, IENLOOP, IERR, IGL1,&
             &IGL2, IGLG, IGLOFF, IGPNMASTER, IGPPC, ILAST, &
             &ILEN, ILENR, ILOFF, INMAX, INUMCOM, IOFF, &
             &IPOS, IRCV, ISENDER, IST, ISTLOOP, ISTP, &
             &ITAG, ITAGR, J, JA, JB, JCOM, JGL, JL, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZAVE, ZLATOT


ICOMBFLENP=NCOMBFLEN/NPROC
ITAGGPNORM=MTAGGPNORM

!     Default the average to 0.
PAVE=_ZERO_

!     The global surface pressure average has to be available on the PE that owns
!     wavenumber zero (a_set=NPROCM(0)) and the surface pressure (b_set=NBSETSP)
CALL SET2PE(IGPNMASTER,0,0,NPROCM(0),NBSETSP)
INMAX=KSTGLO+KDIM-1

IF (.NOT.ASSOCIATED(ZGPNAUX)) ALLOCATE (ZGPNAUX(NGPTOTG))
IF (.NOT.ASSOCIATED(ZSTOBUF)) ALLOCATE (ZSTOBUF(NGPTOTMX))

IF (NPROC == 1) THEN
!       Serial
  IF (KTYPE == 2) THEN
    DO JGL=KGL1,KGL2
      ISTP=NSTABUF(JGL)+1
      IENDP=ISTP+NLOEN(JGL)-1
      DO JL=ISTP,IENDP
        IOFF=IOFF+1
        ZGPNAUX(IOFF)=PFLD(JL)
      ENDDO
    ENDDO
  ELSE
    DO JL=KSTGLO,MIN(INMAX,NGPTOT)
      ZGPNAUX(JL)=PFLD(JL-KSTGLO+1)
    ENDDO
  ENDIF
ELSE
!       Parallel
  DO JL=KSTGLO,MIN(INMAX,NGPTOT)
    ZSTOBUF(JL)=PFLD(JL-KSTGLO+1)
  ENDDO
ENDIF

!     If NPROMA striding is not finished then return
IF (KTYPE == 1.AND.INMAX < NGPTOT) RETURN
IF (KTYPE == 2.AND.IOFF < NGPTOT) RETURN
IF(NPROC == 1.AND.KTYPE == 2.AND.IOFF /= NGPTOT) THEN
!        This should not happen
  CALL ABOR1('GAVGE problem')
ENDIF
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
    ZCOMBUF(1:IEND-IST+1)=ZSTOBUF(IST:IEND)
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
          ZSTOBUF(IST:IEND)=ZCOMBUF(1:IEND-IST+1)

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
              ZGPNAUX(IOFF+ILOFF+NSTA(IGLG,JB)+JLON-1)=ZSTOBUF(ILEN+JLON)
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

! Now ZGPNAUX contains the core region for the whole Globe organised
! from N-S and E-W

IF (MYPROC == IGPNMASTER.OR.NPROC == 1) THEN


!       Calculate global average
  IPOS=1
  ZAVE=_ZERO_
  DO JGL=1,NDGL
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

DEALLOCATE (ZGPNAUX)
DEALLOCATE (ZSTOBUF)

RETURN
END SUBROUTINE GAVGE
