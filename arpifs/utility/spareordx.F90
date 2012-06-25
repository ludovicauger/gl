SUBROUTINE SPAREORDX(PSPFILE,PSPBUF,LD_FILE_TO_MODEL,KNSMAX)

!**** *SPAREORDX*  - Reorder spectral data from old to new (grib-like) ordering
!                  or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering 
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.

!**   Interface.
!     ----------
!        *CALL* *SPAREORDX

!        Explicit arguments :
!        --------------------
!        PSPFILE          : Spectral array ready to be used for file
!        PSPBUF           : Spectral (buffer) array ready to be used in model
!        LD_FILE_TO_MODEL : .TRUE. to order from file to model data structure
!        KNSMAX           : Truncation

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        P. Marguinaud : Jan-2011 : Created from SPAREORD

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPFILE(:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPBUF(:) 
LOGICAL           ,INTENT(IN)    :: LD_FILE_TO_MODEL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNSMAX

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDIM0GG(0:KNSMAX)
INTEGER(KIND=JPIM) :: II, IM, ISP, JM, JN, IPOS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPAREORDX',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure 
!             ---------------------------------

IPOS=1
DO JN=0,KNSMAX
   IDIM0GG(JN)=IPOS
   IPOS=IPOS+(KNSMAX+1-JN)*2
ENDDO

IF (LD_FILE_TO_MODEL) THEN
  II=0
  DO JN=0,KNSMAX
    DO JM=-JN,-1
      ISP=IDIM0GG(-JM)+(JN+JM)*2 +1
      II = II + 1
      PSPBUF(ISP)=PSPFILE(II)
    ENDDO
    ISP=IDIM0GG(0)+JN*2
    II = II + 1
    PSPBUF(ISP)=PSPFILE(II)
    PSPBUF(ISP+1)=0.0_JPRB
    DO JM=1,JN
      ISP=IDIM0GG(JM)+(JN-JM)*2
      II = II + 1
      PSPBUF(ISP)=PSPFILE(II)
    ENDDO
  ENDDO
ELSE
  II=0
  DO JN=0,KNSMAX
    DO JM=-JN,JN
      IM=ABS(JM)
      IF (JM < 0) THEN
        ISP=IDIM0GG(IM)+(JN-IM)*2 +1
      ELSE
        ISP=IDIM0GG(IM)+(JN-IM)*2
      ENDIF
      II = II + 1
      PSPFILE(II)=PSPBUF(ISP)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPAREORDX',1,ZHOOK_HANDLE)
END SUBROUTINE SPAREORDX
