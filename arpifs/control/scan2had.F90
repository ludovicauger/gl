SUBROUTINE SCAN2HAD(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSUR   ,&
            &NPROMA   ,NGPBLKS
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,LMLTSK    ,&
            &LSLAG    ,&
            &LMESSP   ,LALLOPR
USE YOMFFT   , ONLY : NFFTW
USE YOMMUL   , ONLY : NTSKCA   ,MLAT     ,NSTKSZ   ,NSTKINC
USE YOMSC2   , ONLY : NBFPSL1  ,NBFPSL2  ,NBFPOB1  ,NSC2EV   ,&
            &NSC2EVO  ,NSLWIDE  ,NSLB1    ,NSLB2    ,NOBB1    ,&
            &NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1
USE YOMSC2O  , ONLY : NSC2EVOU ,NSC2EVOV ,NSC2EVOT ,NSC2EVOQ ,NSC2EVOS
USE YOMGEM   , ONLY : NGPTOT

#ifdef DOC

!**** *SCAN2HAD* - Caller for SCAN2MAD

!     Purpose.
!     --------
!        Prepare for calling SCAN2MAD by setting
!        up IO-scheme etc. Call SCAN2MAD - multi-tasking interface
!        to Fourier and grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2HAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MAD  - comp. in fourier/grid-point space
!     ----------   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        D. Giard : 93-05-24 CDCONF(8)='T'
!        Modified : 93-01-18 M.Hamrud (use only one Fourier file)
!        Modified : 95-10-30 M.Hamrud (Change CDCONF def.)
!        Modified : 96-02-20 L.Isaksen (Message Passing option added)
!        Modified : 97-10-02 D.Dent    (SECOND replaced by USER_CLOCK)
!        Modified : 98-10-22 C.Temperton (adjoint of semi-Lagrangian)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified : 99-03-15 C.Temperton (adjoint of s-L, LMESSP=.T.)
!        Modified : 99-11-22 C.Temperton (adjoint of s-L, bugfix)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



CHARACTER*9 CDCONF
INTEGER_M :: IADDRESS(NDGL),IRECLEN(NDGL)
REAL_B,ALLOCATABLE :: ZSLBUF1(:,:,:), ZSLBUF2(:,:,:)
REAL_B,ALLOCATABLE :: ZOBBUF1(:,:,:)
EXTERNAL SCAN2MAD

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCKS, IDUM, IGLN, IGLX, IMAXRECS, IOBB1,&
             &IREADS, ISLB1, ISLB2, IWORK, J, JGL, JROC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLAUXMLT

!     LOCAL REAL SCALARS
REAL_B :: ZDUM

!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT/FOURIER SPACE.
!              ---------------------------------------------------


!*       1.2   ZERO BUFFERS,RESET BUFFER POINTERS

IF (LMESSP) THEN
  ISLB1=NGPBLKS
  ISLB2=NGPBLKS
  IBLOCKS=NGPBLKS
ELSE
  ISLB1=NSLB1
  ISLB2=NSLB2
  IBLOCKS=1
ENDIF

IF(CDCONF(4:4) /= '0')THEN
  IF(LSLAG.AND..NOT.LMESSP) THEN
    ALLOCATE(ZSLBUF1(NPROMA,NFLDSLB1,ISLB1))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZSLBUF1  ',SIZE(ZSLBUF1),SHAPE(ZSLBUF1)
    ZSLBUF1(:,:,:)=_ZERO_
  ENDIF
  ALLOCATE(ZSLBUF2(NPROMA,NFLDSLB2,ISLB2))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSLBUF2  ',SIZE(ZSLBUF2),SHAPE(ZSLBUF2)
  ZSLBUF2(:,:,:)=_ZERO_
  IF (.NOT.LMESSP) THEN
    DO J=1,NSLB1
      NBFPSL1(1,J)=-99
      NBFPSL1(2,J)=0
    ENDDO
    DO J=1,NSLB2
      NBFPSL2(1,J)=-99
      NBFPSL2(2,J)=0
    ENDDO
  ENDIF
ENDIF
IF(CDCONF(6:6) == 'V' .OR. CDCONF(6:6) == 'F') THEN
  IF (LMESSP) THEN
    IOBB1=(NGPTOT-1)/NPROMA+1
  ELSE
    IOBB1=NOBB1
  ENDIF
  ALLOCATE(ZOBBUF1(NPROMA,NFLDOBB1,IOBB1))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZOBBUF1  ',SIZE(ZOBBUF1),SHAPE(ZOBBUF1)
  ZOBBUF1(:,:,:)=_ZERO_
  IF (.NOT.LMESSP) THEN
    DO J=1,NOBB1
      NBFPOB1(1,J)=-99
      NBFPOB1(2,J)=0
    ENDDO
  ENDIF
ENDIF


!*    1.3   MULTI-TASKING

IWORK=NDLSUR*NFFTW*NFFTCR
IF (LSLAG) THEN
  MLAT=NDGSA-NSLWIDE+1
ELSE
  MLAT=NDGSA-1  
ENDIF
IF(CDCONF(6:6) == 'V') THEN
  LLAUXMLT=LMLTSK
  LMLTSK=.FALSE.
ENDIF
IF(LMLTSK) THEN
  DO JROC=1,NTASKS-1
    NTSKCA(3,JROC)=JROC
    NTSKCA(5,JROC)=NSTKSZ
    NTSKCA(7,JROC)=NSTKINC
#ifdef SX4
    CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),SCAN2MAD,CDCONF,IWORK,&
#else
    CALL TSKSTART(NTSKCA(1,JROC),SCAN2MAD,CDCONF,IWORK,&
#endif
     &ISLB1,ISLB2,ZSLBUF1,ZSLBUF2,IBLOCKS,IOBB1,ZOBBUF1 )
  ENDDO

  CALL SCAN2MAD(CDCONF,IWORK,ISLB1,ISLB2,ZSLBUF1,ZSLBUF2,IBLOCKS,IOBB1,ZOBBUF1)

  DO JROC=1,NTASKS-1
    CALL TSKWAIT(NTSKCA(1,JROC))
  ENDDO

  IF(NSLWIDE /= 0) THEN
    IGLN=1
    IGLX=NDGL
    DO JGL=IGLN,IGLX
      CALL EVCLEAR(NSC2EV(JGL))
      CALL EVCLEAR(NSC2EVO(JGL))
    ENDDO
    IF(CDCONF(6:6) == 'V' .OR. CDCONF(6:6) == 'F') THEN
      DO JGL=IGLN,IGLX
        CALL EVCLEAR(NSC2EVOU(JGL))
        CALL EVCLEAR(NSC2EVOV(JGL))
        CALL EVCLEAR(NSC2EVOT(JGL))
        CALL EVCLEAR(NSC2EVOQ(JGL))
        CALL EVCLEAR(NSC2EVOS(JGL))
      ENDDO
    ENDIF
  ENDIF
ELSE
  CALL SCAN2MAD(CDCONF,IWORK,ISLB1,ISLB2,ZSLBUF1,ZSLBUF2,IBLOCKS,IOBB1,ZOBBUF1)
ENDIF
IF(CDCONF(6:6) == 'V') THEN
  LMLTSK=LLAUXMLT
ENDIF

!*    1.4   RELEASE SPACE

IF(LALLOPR.AND.ALLOCATED(ZSLBUF1)) WRITE(NULOUT,9991) 'ZSLBUF1  '
IF(ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
IF(LALLOPR.AND.ALLOCATED(ZSLBUF2)) WRITE(NULOUT,9991) 'ZSLBUF2  '
IF(ALLOCATED(ZSLBUF2)) DEALLOCATE(ZSLBUF2)
IF(LALLOPR.AND.ALLOCATED(ZOBBUF1)) WRITE(NULOUT,9991) 'ZOBBUF1  '
IF(ALLOCATED(ZOBBUF1)) DEALLOCATE(ZOBBUF1)


9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SCAN2HAD
