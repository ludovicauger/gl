SUBROUTINE EFPFILTER(YDGEOMETRY,KFPDOM,LDFPFIL,KFMAX,PLTF,PFPFIL)

!**** *EFPFILTER*  - SET UP POST-PROCESSING SPECTRAL FILTER

!     PURPOSE.
!     --------
!        To initialize the profile of the spectral post-processing filter from a model LAM geometry

!**   INTERFACE.
!     ----------
!       *CALL* *EFPFILTER*

!        EXPLICIT ARGUMENTS
!        --------------------
!          YDGEOMETRY : model geometry
!          KFPDOM : number of subdomains
!          LDFPFIL : .TRUE. if filter active (for each domain)
!          KFMAX  : maximum truncation of the output subdomains.
!          PLTF : coefficient of the exponential function in the gaussian filter
!          PFPFIL : filters profile for each domain

!       IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 29-May-2013 from SUFPF

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El khatib 03-03-15 read/write filtering matrixes
!      K. Yessad (Nov 2010): minor cleanings
!    P.Marguinaud : 10-Oct-2013 : Fix INI3WRFP arguments
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE GEOMETRY_MOD , ONLY : GEOMETRY
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),     INTENT(IN) :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(IN) :: KFPDOM
LOGICAL,            INTENT(IN) :: LDFPFIL(KFPDOM)
INTEGER(KIND=JPIM), INTENT(IN) :: KFMAX(KFPDOM)
REAL(KIND=JPRB),    INTENT(IN) :: PLTF
REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT) :: PFPFIL(:,:)

INTEGER(KIND=JPIM) :: J, JN
REAL(KIND=JPRB) :: ZK

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EFPFILTER',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDLAP=>YDGEOMETRY%YRLAP,YDELAP=>YDGEOMETRY%YRELAP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2,NSMAX=>YDDIM%NSMAX,NMSMAX=>YDDIM%NMSMAX,NVALUE=>YDLAP%NVALUE,MVALUE=>YDELAP%MVALUE)

!*       4.    COMPUTE FILTER
!              --------------

ALLOCATE(PFPFIL(NSPEC2,KFPDOM))

! Gaussian filter
DO J=1,KFPDOM
  IF (LDFPFIL(J)) THEN
    IF (NSMAX == 0) THEN
      ZK=-0.5_JPRB*PLTF/REAL(MIN(NMSMAX,KFMAX(J))**2,JPRB)
    ELSEIF (NMSMAX== 0) THEN
      ZK=-0.5_JPRB*PLTF/REAL(MIN(NSMAX,KFMAX(J))**2,JPRB)
    ELSE
      ZK=-0.5_JPRB*PLTF/REAL(MIN(NSMAX,NMSMAX,KFMAX(J))**2,JPRB)
    ENDIF
    DO JN=1,NSPEC2
      PFPFIL(JN,J)=EXP(ZK*((REAL(NVALUE(JN),JPRB)**2)+(REAL(MVALUE(JN),JPRB)**2)))
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EFPFILTER',1,ZHOOK_HANDLE)
END SUBROUTINE EFPFILTER
