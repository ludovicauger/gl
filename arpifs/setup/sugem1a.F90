SUBROUTINE SUGEM1A

!**** *SUGEM1A*  - Initialize geometry parameters - first part

!     Purpose.
!     --------
!           Initialize geometry: compute NMENG and NDGLU.

!**   Interface.
!     ----------
!        *CALL* *SUGEM1A

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        See #include below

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 05-02-25 Bugfix after the dimension of NUMEN
!      F. Bouyssel 05-03-01 REFLRHC
!      K. Yessad (Sept 2008): Gaussian lat and weights => dummy arg
!      K. Yessad (Sept 2008): Prune conf 951.
!      K. Yessad (Nov 2008): rename arp/SUGAW into arp/SUGAWA.
!      K. Yessad (Aug 2009): prune conf 912, externalise conf 911.
!      K. Yessad (May 2012): simplifications; namelist variables in SUGEM_NAML.
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMARG   , ONLY : NUMEN, NSUPERSEDE
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : LALLOPR, LECMWF, LRETCFOU, LWRTCFOU
USE YOMMP0   , ONLY : NPRINTLEV, LOUTPUT
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : YRGEM

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IDGLU(0:YRDIM%NSMAX,YRDIM%NDGSAG:YRDIM%NDGNH)
INTEGER(KIND=JPIM) :: IDIF(1:(YRDIM%NDGLG+1)/2)
INTEGER(KIND=JPIM) :: IISMAX,JGL,JM
LOGICAL :: LL_FROM_CL, LL_RECOMPUTE_NMENG, LLP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGEM1A',0,ZHOOK_HANDLE)
ASSOCIATE(NDGENG=>YRDIM%NDGENG, NDGLG=>YRDIM%NDGLG, NDGNH=>YRDIM%NDGNH, &
 & NDGSAG=>YRDIM%NDGSAG, NDGSUR=>YRDIM%NDGSUR, NRESOL=>YRDIM%NRESOL, &
 & NSMAX=>YRDIM%NSMAX, &
 & RNLGINC=>YRGEM%RNLGINC)
!     ------------------------------------------------------------------

!*       0.    Allocations (moved from SUALLO)
!              -------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR

!! LELAM code for SUEGEM1A: IISMAX = NMSMAX
IISMAX = NSMAX

ALLOCATE(YRGEM%NMEN   (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,9) 'NMEN     ',SIZE(YRGEM%NMEN     ),SHAPE(YRGEM%NMEN     )
IF (LRETCFOU.OR.LWRTCFOU) THEN
  ALLOCATE(YRGEM%NMENTC (NDGSAG:NDGENG))
  IF(LLP)WRITE(NULOUT,9) 'NMENTC   ',SIZE(YRGEM%NMENTC   ),SHAPE(YRGEM%NMENTC   )
ENDIF
ALLOCATE(YRGEM%NMENG  (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,9) 'NMENG    ',SIZE(YRGEM%NMENG    ),SHAPE(YRGEM%NMENG    )
ALLOCATE(YRGEM%NDGLU  (0:IISMAX))
IF(LLP)WRITE(NULOUT,9) 'NDGLU    ',SIZE(YRGEM%NDGLU    ),SHAPE(YRGEM%NDGLU    )

!     ------------------------------------------------------------------

!*       1.    Get NMENG and NDGLU from transform setup.
!              -----------------------------------------

CALL TRANS_INQ(KRESOL=NRESOL,KNMENG=YRGEM%NMENG(1:NDGLG),KDGLU=YRGEM%NDGLU(0:NSMAX))
IF (NDGSUR > 0) THEN
!DIR$ IVDEP
  DO JGL=1,NDGSUR
    YRGEM%NMENG(1-JGL)=YRGEM%NMENG(JGL)
    YRGEM%NMENG(NDGLG+JGL)=YRGEM%NMENG(NDGLG+1-JGL)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    Correct NMENG and NDGLU from file frame if required.
!              ------------------------------------------------------

LL_FROM_CL=(.NOT.LECMWF .AND. (NSUPERSEDE == 1))

IF (LL_FROM_CL) THEN

  ! NMENG taken from file frame:

  ! First we control that the value of RNLGINC correspond to what is in file
  ! if not we overwrite NMENG with the input file values
  ! but we signal this mismatch by setting RNLGINC=999.

  DO JGL = 1, (NDGLG+1)/2
    IDIF(JGL)=YRGEM%NMENG(JGL)-NUMEN(JGL)
  ENDDO
  LL_RECOMPUTE_NMENG=.FALSE.
  IF (ANY(IDIF(1:(NDGLG+1)/2) /= 0)) THEN
    WRITE(NULOUT,'('' SUGEM1A: NMENG IN FILE AND RNLGINC IN NAMELIST OR FILE FRAME MISMATCH'')')  
    RNLGINC=999._JPRB
    WRITE(NULOUT,FMT='('' RNLGINC RESET TO '',E13.7, '' IN SUGEM1A '')') RNLGINC
    LL_RECOMPUTE_NMENG=.TRUE.
  ENDIF

  IF (LL_RECOMPUTE_NMENG) THEN
    ! NMENG got from TRANS_INQ has not the right value; copy NUMEN on NMENG.
    YRGEM%NMENG(1:NDGLG)=NUMEN(1:NDGLG)
    IF (NDGSUR > 0) THEN
!DIR$ IVDEP
      DO JGL=1,NDGSUR
        YRGEM%NMENG(1-JGL)=YRGEM%NMENG(JGL)
        YRGEM%NMENG(NDGLG+JGL)=YRGEM%NMENG(NDGLG+1-JGL)
      ENDDO
    ENDIF
  ENDIF

  ! Compute NDGLU from NMENG:
  DO JGL=NDGSAG,NDGNH
    DO JM=0,YRGEM%NMENG(JGL)
      IDGLU(JM,JGL)=1
    ENDDO
    DO JM=YRGEM%NMENG(JGL)+1,NSMAX
      IDGLU(JM,JGL)=0
    ENDDO
  ENDDO
  DO JM=0,NSMAX
    YRGEM%NDGLU(JM)=0
    DO JGL=1,NDGNH
      YRGEM%NDGLU(JM)=YRGEM%NDGLU(JM)+IDGLU(JM,JGL)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       3.    Printings.
!              ----------

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,*) ' '
  WRITE(NULOUT,*) ' --- Printings in SUGEM1A:'
  WRITE(NULOUT,FMT='('' (JGL,NMENG) '')')
  WRITE(NULOUT,FMT='(8(1X,''('',I4,I5,'')''))') (JGL,YRGEM%NMENG(JGL),JGL=NDGSAG,NDGENG)  
  WRITE(NULOUT,FMT='('' (JM,NDGLU) '')')
  WRITE(NULOUT,FMT='(10(1X,''('',I4,I4,'')''))') (JM,YRGEM%NDGLU(JM),JM=0,NSMAX)  
ENDIF

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGEM1A',1,ZHOOK_HANDLE)
END SUBROUTINE SUGEM1A
