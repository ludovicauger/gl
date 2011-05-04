SUBROUTINE ESPAREORDX(PSPFILE,PSPBUF,LD_FILE_TO_MODEL,KNSMAX,KNMSMAX,KNCPL4M,KNISMAX)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-06-10
!        R. El Khatib : 98-02-13 : direct and reverse order ; DM aspect.
!        R. El Khatib : 01-03-15 : remove shared memory code
!        K. YESSAD: 2003-02-20 : optimisations.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!        R. El Ouaraini : 03-Oct-06 :use IDIM0GG instead of NDIM0G
!        R. El Khatib : 09-08-28 : optimisations
!        R. El Khatib : 30-Mar-2010 : Optimisation (reverse arrays ordering)
!        P. Marguinaud : 01-Jan-2011 : Created from ESPAREORD; we do not use any
!                                      module here
!       -----------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
REAL (KIND=JPRB),    INTENT (INOUT) :: PSPFILE(:) 
REAL (KIND=JPRB),    INTENT (INOUT) :: PSPBUF(:) 
LOGICAL,             INTENT (IN)    :: LD_FILE_TO_MODEL 
INTEGER (KIND=JPIM), INTENT (IN)    :: KNSMAX
INTEGER (KIND=JPIM), INTENT (IN)    :: KNMSMAX
INTEGER (KIND=JPIM), INTENT (IN)    :: KNCPL4M (0:)
INTEGER (KIND=JPIM), INTENT (IN)    :: KNISMAX (0:)

INTEGER(KIND=JPIM) :: IDIM0GG(0:KNMSMAX)
INTEGER(KIND=JPIM) :: II, ISP, JM, JN, IPOS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure
!             ---------------------------------

IF (LHOOK) CALL DR_HOOK('ESPAREORDX',0,ZHOOK_HANDLE)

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
