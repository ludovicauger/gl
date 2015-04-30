SUBROUTINE ESPAREORD(KFLEV,PSPFILE,PSPBUF,LD_FILE_TO_MODEL)

!**** *ESPAREORD*  - Reorder spectral data from old to new (grib-like) ordering
!                  or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.

!**   Interface.
!     ----------
!        *CALL* *ESPAREORD

!        Explicit arguments :
!        --------------------
!        PSPFILE          : Spectral array ready to be used for file
!        PSPBUF           : Spectral (buffer) array ready to be used in model
!        KFLEV            : Number of fields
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
!      Lars Isaksen *ECMWF*
!      Original : 95-06-10

!     Modifications.
!     --------------
!      R. El Khatib : 01-03-15 : remove shared memory code
!      K. YESSAD: 2003-02-20 : optimisations.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!      R. El Ouaraini : 03-Oct-06 :use IDIM0GG instead of NDIM0G
!      R. El Khatib : 09-08-28 : optimisations
!      R. El Khatib : 30-Mar-2010 : Optimisation (reverse arrays ordering)
!       -----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : YRDIM
USE YEMDIM   , ONLY : YREDIM
USE YEMLAP   , ONLY : YRLEP

!       -----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPFILE(YRDIM%NSEFRE,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPBUF(YRDIM%NSPEC2G,KFLEV) 
LOGICAL           ,INTENT(IN)    :: LD_FILE_TO_MODEL 

!       -----------------------------------------------------------------------

INTEGER(KIND=JPIM)               :: IDIM0GG(0:YRDIM%NMSMAX)
INTEGER(KIND=JPIM) :: II, ISP, JLEV, JM, JN, IPOS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!       -----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPAREORD',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NISMAX=>YREDIM%NISMAX, &
 & NSMAX=>YRDIM%NSMAX, NMSMAX=>YRDIM%NMSMAX, NSEFRE=>YRDIM%NSEFRE, &
 & NSPEC2G=>YRDIM%NSPEC2G)
!       -----------------------------------------------------------------------

!*       1.   Rearrange spectral data structure
!             ---------------------------------

IPOS=1
DO JM=0,NMSMAX
  IDIM0GG(JM)=IPOS
  IPOS=IPOS+YRLEP%NCPL4M(JM)
ENDDO

II=0
IF (LD_FILE_TO_MODEL) THEN
  DO JN=0,NSMAX
    DO JM=0,NISMAX(JN)
      ISP=IDIM0GG(JM)+4*JN
      II=II+4
      DO JLEV=1,KFLEV
        PSPBUF(ISP:ISP+3,JLEV)=PSPFILE(II-3:II,JLEV)
      ENDDO
    ENDDO
  ENDDO
ELSE
  DO JN=0,NSMAX  
    DO JM=0,NISMAX(JN)
      ISP=IDIM0GG(JM)+4*JN
      II=II+4
      DO JLEV=1,KFLEV
        PSPFILE(II-3:II,JLEV)=PSPBUF(ISP:ISP+3,JLEV)
      ENDDO  
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPAREORD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPAREORD
