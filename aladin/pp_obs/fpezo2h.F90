SUBROUTINE FPEZO2H(CDCONF)

#include "tsmbkind.h"

USE YOMMUL   , ONLY : MLAT     ,NSTKSZ   ,NSTKINC  ,NTSKCA
USE YOMCT0   , ONLY : NTASKS   ,LMLTSK
USE YOMDIM   , ONLY : NFPPHYB, NFPDYNB
USE YOMFP4   , ONLY : NPHYFPB,NCFUFPB, NXFUFPB
USE YOMFP4L  , ONLY : NDYNFPL
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPSC2 , ONLY : NFPTBSRL ,NFPROMAL
USE YOMFPEZO , ONLY : GFPAUXBUF,NSTAFPAUX,NLENAUXFPBL &
           &,EZOBUF   ,NSTAEDFPB,NSTAEPFPB,NLENEDFPBL,NLENEPFPBL &
           &,NFPROMEL ,NFPEBLKS
USE YOMFPIOS , ONLY : NPCKFFPD ,NEXPBFPD ,NPCKFFPP ,NEXPBFPP
USE YOMFPIOE , ONLY : NPCKFFP2 ,NEXPBFP2

#ifdef DOC

!**** *FPEZO2H: Post-processing of extension zone

!     Purpose.
!     --------

!          Head subroutine for post-processing of extension zone :
!          Fill a buffer with fields to biperiodicise
!          (main buffer only ; the secondary one is resulting out of FPOSHOR),
!          then biperiodicise, then finally apply a correction to control
!          the non-physical overshoots of biperiodicisation.

!**   Interface.
!     ----------
!        *CALL* *FPEZO2H(CDCONF)*

!     Explicit arguments :
!     --------------------
!        CDCONF - Configuration of work : 'I'=> phys. ; else => dyn.

!     Implicit arguments :  See modules above
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      FPEZO2M, TSKSTART, TSKWAIT, SUFPSC2B, SUEFPBIP, FPEZONE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        G. Radnoti

!     Modifications.
!     --------------
!        Original : 98-09-29
!                   00-11-03 R. Randriamampianina remove all *IO*... 
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


CHARACTER, INTENT(IN) :: CDCONF*1

EXTERNAL FPEZO2M

!     ZBIBUF1 : main biperiodicisation buffer
!     ISTABUF1: start adress of packets in main biperiodicisation buffer
!     ILEN1   : lenghth of main biperiodicisation buffer
!     IPCK1   : packing factor for main biperiodicisation data
!     IEXP1   : number of bit for exponent when packing main biperiodicisation data
!     IFLDROW : total number of fields in a row of main biperiodicisation buffer/workfile
!     IFIELDS : number of fields to treat in a row of main biperiodicisation buffer/workfile

!     ZEZOBF2 : secondary E-zone buffer
!     ISTAEBF2: start adress of packets in secondary E-zone buffer
!     ILENE2  : lenghth of secondary E-zone buffer

!     LLBIP1  : logical array telling which fields to biperiodicise - main buffer
!     LLBIP2  : logical array telling which fields to biperiodicise - secondary buffer

!     LLBUF2  : .TRUE. to signal use of secondary data
!     LLAG    : logical flag ;
!               .FALSE to fill main biperiodicisation buffer/workfile
!               .TRUE. to correct E-zone data
!     ILEN0   : useless

REAL_B, ALLOCATABLE :: ZBIBUF1(:), ZEZOBF2(:)
INTEGER_M :: IPCK1, IEXP1, IFLDROW, IFIELDS, ILEN1
INTEGER_M :: ILENE2, ILEN0

LOGICAL, ALLOCATABLE :: LLBIP1(:)
LOGICAL  LLBUF2, LLBIP2(NFPVT0)

INTEGER_M :: ISTABUF1(NFPTBSRL), ISTAEBF2(NFPEBLKS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JTASK

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLAG


!     ------------------------------------------------------------------

!*       1.    SETUP FOR BIPERIODICISATION
!              ---------------------------

!        1.1  Setup biperiodicisation buffer

IF (CDCONF /= 'I') THEN
  IPCK1=NPCKFFPD
  IEXP1=NEXPBFPD
  IFLDROW=NFPDYNB
  IFIELDS=NDYNFPL
  ILENE2=0
  ALLOCATE(LLBIP1(IFIELDS))
  LLBIP1(:)=.TRUE.
ELSE
  IPCK1=NPCKFFPP
  IEXP1=NEXPBFPP
  IFLDROW=NFPPHYB
  IFIELDS=NPHYFPB+NCFUFPB+NXFUFPB
  CALL SUFPSC2B(NFPVT0,ISTAEBF2,ILENE2,ILEN0,NFPROMEL,NFPEBLKS)
  IF (NFPVT0 > 0) THEN
    LLBUF2=.TRUE.
    CALL SUEFPBIP(LLBUF2,LLBIP2,NFPVT0)
  ENDIF
  ALLOCATE(LLBIP1(IFIELDS))
  LLBUF2=.FALSE.
  CALL SUEFPBIP(LLBUF2,LLBIP1,IFIELDS)
ENDIF
CALL SUFPSC2B(IFLDROW,ISTABUF1,ILEN1,ILEN0,NFPROMAL,NFPTBSRL)


!*       2.    FILL MAIN BIPERIODICISATION BUFFER
!              ----------------------------------

ALLOCATE(ZBIBUF1(ILEN1))
LLAG=.FALSE.
MLAT=0
IF (LMLTSK) THEN
  DO JTASK=1,NTASKS-1
    NTSKCA(3,JTASK)=JTASK
    NTSKCA(5,JTASK)=NSTKSZ
    NTSKCA(7,JTASK)=NSTKINC
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JTASK),NTSKCA(3,JTASK),&
#else
    CALL TSKSTART(NTSKCA(1,JTASK),&
#endif
     &FPEZO2M,CDCONF,LLAG,ZBIBUF1,ILEN1,NFPTBSRL,IPCK1,&
     &IEXP1,ISTABUF1)
  ENDDO
  CALL FPEZO2M(CDCONF,LLAG,ZBIBUF1,ILEN1,NFPTBSRL,&
   &IPCK1,IEXP1,ISTABUF1)
  DO JTASK=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JTASK))
  ENDDO
ELSE
  CALL FPEZO2M(CDCONF,LLAG,ZBIBUF1,ILEN1,NFPTBSRL,&
   &IPCK1,IEXP1,ISTABUF1)
ENDIF


!*       2.    BIPERIODICISE FIELDS
!              --------------------

IF (CDCONF /= 'I') THEN
  CALL FPEZONE(LLBIP1,IFLDROW,IFIELDS,&
   &ZBIBUF1,ILEN1,ISTABUF1,IPCK1,IEXP1,&
   &EZOBUF,NLENEDFPBL,NSTAEDFPB,NPCKFFPD,NEXPBFPD)
  ALLOCATE(ZEZOBF2(ILENE2))
ELSE
  CALL FPEZONE(LLBIP1,IFLDROW,IFIELDS,&
   &ZBIBUF1,ILEN1,ISTABUF1,IPCK1,IEXP1,&
   &EZOBUF,NLENEPFPBL,NSTAEPFPB,NPCKFFPP,NEXPBFPP)
  ALLOCATE(ZEZOBF2(ILENE2))
  IF (NFPVT0 > 0) THEN
    CALL FPEZONE(LLBIP2,NFPVT0,NFPVT0,&
     &GFPAUXBUF,NLENAUXFPBL,NSTAFPAUX,NPCKFFP2,NEXPBFP2,&
     &ZEZOBF2,ILENE2,ISTAEBF2,NPCKFFP2,NEXPBFP2)
  ENDIF
ENDIF

DEALLOCATE(ZBIBUF1)
DEALLOCATE(LLBIP1)


!*       3.    APPLY FINAL CORRECTION TO BIPERIODICISED FIELDS
!              -----------------------------------------------

LLAG=.TRUE.
MLAT=0
IF (LMLTSK) THEN
  DO JTASK=1,NTASKS-1
    NTSKCA(3,JTASK)=JTASK
    NTSKCA(5,JTASK)=NSTKSZ
    NTSKCA(7,JTASK)=NSTKINC
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JTASK),NTSKCA(3,JTASK),&
#else
    CALL TSKSTART(NTSKCA(1,JTASK),&
#endif
     &FPEZO2M,CDCONF,LLAG,ZEZOBF2,ILENE2,NFPEBLKS,&
     &NPCKFFP2,NEXPBFP2,ISTAEBF2)
  ENDDO
  CALL FPEZO2M(CDCONF,LLAG,ZEZOBF2,ILENE2,NFPEBLKS,&
   &NPCKFFP2,NEXPBFP2,ISTAEBF2)
  DO JTASK=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JTASK))
  ENDDO
ELSE
  CALL FPEZO2M(CDCONF,LLAG,ZEZOBF2,ILENE2,NFPEBLKS,&
   &NPCKFFP2,NEXPBFP2,ISTAEBF2)
ENDIF

DEALLOCATE(ZEZOBF2)

RETURN
END SUBROUTINE FPEZO2H
