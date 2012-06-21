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
USE YOMFPIOS , ONLY : NPCKFFPD ,NEXPBFPD ,NPCKFFPP ,NEXPBFPP,LIOFPD   ,LIOFPP
USE YOMFPIOE , ONLY : NPCKFFP2 ,NEXPBFP2 ,LIOFP2    ,LIOFPED &
           &,LIOFPEP  ,NIOFP2   ,NIOFPED  ,NIOFPEP   ,NBLIOFP2 &
           &,NBLIOEDFP,NBLIOEPFP,NIOBFFP2 ,NIOBFFPED ,NIOBFFPEP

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
!      FPEZO2M, TSKSTART, TSKWAIT, SUFPSC2B, SUEFPBIP, FPEZONE, MIOCLOSE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        G. Radnoti

!     Modifications.
!     --------------
!        Original : 98-09-29
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


CHARACTER, INTENT(IN) :: CDCONF*1

EXTERNAL FPEZO2M

!     LLIO1   : .TRUE. for I/O scheme on main biperiodicisation data
!     CLIO1   : name for main biperiodicisation workfile
!     ZBIBUF1 : main biperiodicisation buffer
!     ISTABUF1: start adress of packets in main biperiodicisation buffer
!     ILEN1   : lenghth of main biperiodicisation buffer
!     IPCK1   : packing factor for main biperiodicisation data
!     IEXP1   : number of bit for exponent when packing main biperiodicisation data
!     IBLIO1  : buffer length for I/O on main biperiodicisation data
!     IIOBF1  : number of buffers used for main biperiodicisation workfile
!     IIO1    : I/O workfile number for main biperiodicisation data
!     IFLDROW : total number of fields in a row of main biperiodicisation buffer/workfile
!     IFIELDS : number of fields to treat in a row of main biperiodicisation buffer/workfile

!     LLIOE2  : .TRUE. for I/O scheme on secondary E-zone data
!     CLIOE2  : name for secondary E-zone workfile
!     ZEZOBF2 : secondary E-zone buffer
!     ISTAEBF2: start adress of packets in secondary E-zone buffer
!     ILENE2  : lenghth of secondary E-zone buffer
!     IBLIOE2 : buffer length for I/O on secondary E-zone data
!     IIOBFE2 : number of buffers used for secondary E-zone workfile
!     IIOE2   : I/O workfile number for secondary E-zone data

!     LLBIP1  : logical array telling which fields to biperiodicise - main buffer
!     LLBIP2  : logical array telling which fields to biperiodicise - secondary buffer

!     LLBUF2  : .TRUE. to signal use of secondary data
!     LLAG    : logical flag ;
!               .FALSE to fill main biperiodicisation buffer/workfile
!               .TRUE. to correct E-zone data
!     ILEN0   : useless

CHARACTER*120 CLIO1, CLIOE2
REAL_B, ALLOCATABLE :: ZBIBUF1(:), ZEZOBF2(:)
LOGICAL LLIO1, LLIOE2
INTEGER_M :: IPCK1, IEXP1, IBLIO1, IIOBF1, IIO1,IFLDROW, IFIELDS, ILEN1
INTEGER_M :: ILENE2, IBLIOE2, IIOBFE2, IIOE2, ILEN0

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
  LLIO1=LIOFPD
  IPCK1=NPCKFFPD
  IEXP1=NEXPBFPD
  IFLDROW=NFPDYNB
  IFIELDS=NDYNFPL
  LLIOE2=.FALSE.
  ILENE2=0
  ALLOCATE(LLBIP1(IFIELDS))
  LLBIP1(:)=.TRUE.
ELSE
  LLIO1=LIOFPP
  IPCK1=NPCKFFPP
  IEXP1=NEXPBFPP
  IFLDROW=NFPPHYB
  IFIELDS=NPHYFPB+NCFUFPB+NXFUFPB
  LLIOE2=.FALSE.
  CLIOE2='mioEzoaux'
  CALL SUFPSC2B(LLIOE2,NFPVT0,IBLIOE2,IIOBFE2,CLIOE2,IIOE2,&
   &ISTAEBF2,ILENE2,ILEN0,NFPROMEL,NFPEBLKS)
  IF (NFPVT0 > 0) THEN
    LLBUF2=.TRUE.
    CALL SUEFPBIP(LLBUF2,LLBIP2,NFPVT0)
  ENDIF
  ALLOCATE(LLBIP1(IFIELDS))
  LLBUF2=.FALSE.
  CALL SUEFPBIP(LLBUF2,LLBIP1,IFIELDS)
ENDIF
CLIO1='miobiper1'
CALL SUFPSC2B(LLIO1,IFLDROW,IBLIO1,IIOBF1,CLIO1,IIO1,ISTABUF1,&
 &ILEN1,ILEN0,NFPROMAL,NFPTBSRL)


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
     &FPEZO2M,CDCONF,LLAG,ZBIBUF1,ILEN1,NFPTBSRL,LLIO1,IIO1,IPCK1,&
     &IEXP1,ISTABUF1)
  ENDDO
  CALL FPEZO2M(CDCONF,LLAG,ZBIBUF1,ILEN1,NFPTBSRL,LLIO1,IIO1,&
   &IPCK1,IEXP1,ISTABUF1)
  DO JTASK=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JTASK))
  ENDDO
ELSE
  CALL FPEZO2M(CDCONF,LLAG,ZBIBUF1,ILEN1,NFPTBSRL,LLIO1,IIO1,&
   &IPCK1,IEXP1,ISTABUF1)
ENDIF


!*       2.    BIPERIODICISE FIELDS
!              --------------------

IF (CDCONF /= 'I') THEN
  CALL FPEZONE(LLBIP1,IFLDROW,IFIELDS,LLIO1,IIO1,IBLIO1,IIOBF1,&
   &ZBIBUF1,ILEN1,ISTABUF1,IPCK1,IEXP1,LIOFPED,NIOFPED,NBLIOEDFP,&
   &NIOBFFPED,EZOBUF,NLENEDFPBL,NSTAEDFPB,NPCKFFPD,NEXPBFPD)
  ALLOCATE(ZEZOBF2(ILENE2))
ELSE
  CALL FPEZONE(LLBIP1,IFLDROW,IFIELDS,LLIO1,IIO1,IBLIO1,IIOBF1,&
   &ZBIBUF1,ILEN1,ISTABUF1,IPCK1,IEXP1,LIOFPEP,NIOFPEP,NBLIOEPFP,&
   &NIOBFFPEP,EZOBUF,NLENEPFPBL,NSTAEPFPB,NPCKFFPP,NEXPBFPP)
  ALLOCATE(ZEZOBF2(ILENE2))
  IF (NFPVT0 > 0) THEN
    CALL FPEZONE(LLBIP2,NFPVT0,NFPVT0,LIOFP2,NIOFP2,NBLIOFP2,&
     &NIOBFFP2,GFPAUXBUF,NLENAUXFPBL,NSTAFPAUX,NPCKFFP2,NEXPBFP2,&
     &LLIOE2,IIOBFE2,IBLIOE2,IIOBFE2,ZEZOBF2,ILENE2,ISTAEBF2,&
     &NPCKFFP2,NEXPBFP2)
  ENDIF
ENDIF

DEALLOCATE(ZBIBUF1)
IF (LLIO1) THEN
  CALL MIOCLOSE(IIO1,'SCRATCH')
ENDIF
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
     &FPEZO2M,CDCONF,LLAG,ZEZOBF2,ILENE2,NFPEBLKS,LLIOE2,IIOE2,&
     &NPCKFFP2,NEXPBFP2,ISTAEBF2)
  ENDDO
  CALL FPEZO2M(CDCONF,LLAG,ZEZOBF2,ILENE2,NFPEBLKS,LLIOE2,IIOE2,&
   &NPCKFFP2,NEXPBFP2,ISTAEBF2)
  DO JTASK=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JTASK))
  ENDDO
ELSE
  CALL FPEZO2M(CDCONF,LLAG,ZEZOBF2,ILENE2,NFPEBLKS,LLIOE2,IIOE2,&
   &NPCKFFP2,NEXPBFP2,ISTAEBF2)
ENDIF

DEALLOCATE(ZEZOBF2)
IF (LLIOE2) THEN
  CALL MIOCLOSE(IIOE2,'SCRATCH')
ENDIF

RETURN
END SUBROUTINE FPEZO2H
