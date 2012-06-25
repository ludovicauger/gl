SUBROUTINE ESPAREORDX(PSPFILE,PSPBUF,LD_FILE_TO_MODEL,KNSMAX,KNMSMAX,KNCPL4M,KNISMAX)

!**** *ESPAREORDX*  - Reorder spectral data from old to new (grib-like) ordering
!                  or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.

!**   Interface.
!     ----------
!        *CALL* *ESPAREORDX

!        Explicit arguments :
!        --------------------
!        PSPFILE          : Spectral array ready to be used for file
!        PSPBUF           : Spectral (buffer) array ready to be used in model
!        LD_FILE_TO_MODEL : .TRUE. to order from file to model data structure
!        KNSMAX,KNMSMAX   : Truncations
!        KNCPL4M,KNISMAX  :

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
!        P. Marguinaud : 01-Jan-2011 : Created from ESPAREORD

!     Modifications.
!     --------------
!       -----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!       -----------------------------------------------------------------------

IMPLICIT NONE

REAL (KIND=JPRB),    INTENT (INOUT) :: PSPFILE(:) 
REAL (KIND=JPRB),    INTENT (INOUT) :: PSPBUF(:) 
LOGICAL,             INTENT (IN)    :: LD_FILE_TO_MODEL 
INTEGER (KIND=JPIM), INTENT (IN)    :: KNSMAX
INTEGER (KIND=JPIM), INTENT (IN)    :: KNMSMAX
INTEGER (KIND=JPIM), INTENT (IN)    :: KNCPL4M (0:)
INTEGER (KIND=JPIM), INTENT (IN)    :: KNISMAX (0:)

!       -----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDIM0GG(0:KNMSMAX)
INTEGER(KIND=JPIM) :: II, ISP, JM, JN, IPOS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!       -----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPAREORDX',0,ZHOOK_HANDLE)
!       -----------------------------------------------------------------------

!*       1.   Rearrange spectral data structure
!             ---------------------------------

IPOS=1
DO JM=0,KNMSMAX
  IDIM0GG(JM)=IPOS
  IPOS=IPOS+KNCPL4M(JM)
ENDDO

II=0
IF (LD_FILE_TO_MODEL) THEN
  DO JN=0,KNSMAX
    DO JM=0,KNISMAX(JN)
      ISP=IDIM0GG(JM)+4*JN
      II=II+4
      PSPBUF(ISP:ISP+3)=PSPFILE(II-3:II)
    ENDDO
  ENDDO
ELSE
  DO JN=0,KNSMAX  
    DO JM=0,KNISMAX(JN)
      ISP=IDIM0GG(JM)+4*JN
      II=II+4
      PSPFILE(II-3:II)=PSPBUF(ISP:ISP+3)
    ENDDO
  ENDDO
ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPAREORDX',1,ZHOOK_HANDLE)
END SUBROUTINE ESPAREORDX
