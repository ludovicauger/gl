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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMARG   , ONLY : NUMEN    ,NARGS
USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NDGSUR   ,NDGSAG   ,NDGENG   ,NSMAX
USE YOMCT0   , ONLY : LFPART2  ,NPRINTLEV,LOUTPUT ,LECMWF
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NMENG    ,NDGLU    ,RNLGINC  

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IDGLU(0:NSMAX,NDGSAG:NDGNH)
INTEGER(KIND=JPIM) :: IDIF(1:(NDGLG+1)/2)
INTEGER(KIND=JPIM) :: JGL,JM
LOGICAL :: LL_FROM_CL, LL_RECOMPUTE_NMENG

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "trans_inq.h"
END INTERFACE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGEM1A',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Get NMENG and NDGLU from transform setup.
!              -----------------------------------------

CALL TRANS_INQ(KNMENG=NMENG(1:NDGLG),KDGLU=NDGLU(0:NSMAX))
IF (NDGSUR > 0) THEN
!DIR$ IVDEP
  DO JGL=1,NDGSUR
    NMENG(1-JGL)=NMENG(JGL)
    NMENG(NDGLG+JGL)=NMENG(NDGLG+1-JGL)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    Correct NMENG and NDGLU from command line if required.
!              ------------------------------------------------------

LL_FROM_CL=(.NOT.LECMWF .AND. (NARGS /= 0) .AND. .NOT.LFPART2)

IF (LL_FROM_CL) THEN

  ! NMENG taken from command line (file frame):

  ! First we control that the value of RNLGINC correspond to what is in file
  ! if not we overwrite NMENG with the input file values
  ! but we signal this mismatch by setting RNLGINC=999.

  DO JGL = 1, (NDGLG+1)/2
    IDIF(JGL)=NMENG(JGL)-NUMEN(JGL)
  ENDDO
  LL_RECOMPUTE_NMENG=.FALSE.
  IF (ANY(IDIF(1:(NDGLG+1)/2) /= 0)) THEN
    WRITE(NULOUT,'('' SUGEM1A: NMENG IN FILE AND RNLGINC IN NAMELIST OR COMMAND LINE MISMATCH'')')  
    RNLGINC=999._JPRB
    WRITE(NULOUT,FMT='('' RNLGINC RESET TO '',E13.7, '' IN SUGEM1A '')') RNLGINC
    LL_RECOMPUTE_NMENG=.TRUE.
  ENDIF

  IF (LL_RECOMPUTE_NMENG) THEN
    ! NMENG got from TRANS_INQ has not the right value; copy NUMEN on NMENG.
    NMENG(1:NDGLG)=NUMEN(1:NDGLG)
    IF (NDGSUR > 0) THEN
!DIR$ IVDEP
      DO JGL=1,NDGSUR
        NMENG(1-JGL)=NMENG(JGL)
        NMENG(NDGLG+JGL)=NMENG(NDGLG+1-JGL)
      ENDDO
    ENDIF
  ENDIF

  ! Compute NDGLU from NMENG:
  DO JGL=NDGSAG,NDGNH
    DO JM=0,NMENG(JGL)
      IDGLU(JM,JGL)=1
    ENDDO
    DO JM=NMENG(JGL)+1,NSMAX
      IDGLU(JM,JGL)=0
    ENDDO
  ENDDO
  DO JM=0,NSMAX
    NDGLU(JM)=0
    DO JGL=1,NDGNH
      NDGLU(JM)=NDGLU(JM)+IDGLU(JM,JGL)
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
  WRITE(NULOUT,FMT='(8(1X,''('',I4,I5,'')''))') (JGL,NMENG(JGL),JGL=NDGSAG,NDGENG)  
  WRITE(NULOUT,FMT='('' (JM,NDGLU) '')')
  WRITE(NULOUT,FMT='(10(1X,''('',I4,I4,'')''))') (JM,NDGLU(JM),JM=0,NSMAX)  
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGEM1A',1,ZHOOK_HANDLE)
END SUBROUTINE SUGEM1A
