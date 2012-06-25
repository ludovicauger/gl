!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/masson/mesonh/masdev47/compil/src/zoom_pgd_cover.f90,v $ $Revision: 1.1 $ $Date: 2006/05/24 07:55:05 $
!-----------------------------------------------------------------
!      ###################
MODULE MODI_ZOOM_PGD_COVER
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!      ###################
!
INTERFACE
!
      SUBROUTINE ZOOM_PGD_COVER(HPROGRAM,HINIFILE,HINIFILETYPE,OECOCLIMAP)
CHARACTER(LEN=6),     INTENT(IN)  :: HPROGRAM    ! program calling
CHARACTER(LEN=28),    INTENT(IN)  :: HINIFILE    ! input atmospheric file name
CHARACTER(LEN=6),     INTENT(IN)  :: HINIFILETYPE! input atmospheric file type
LOGICAL,              INTENT(OUT) :: OECOCLIMAP  ! flag to use ecoclimap
END SUBROUTINE ZOOM_PGD_COVER
!
END INTERFACE
!
END MODULE MODI_ZOOM_PGD_COVER
!
!     ###########################################################
      SUBROUTINE ZOOM_PGD_COVER(HPROGRAM,HINIFILE,HINIFILETYPE,OECOCLIMAP)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###########################################################

!!
!!    PURPOSE
!!    -------
!!   This program prepares the physiographic data fields.
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson                   Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     13/10/03
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DATA_COVER_PAR,   ONLY : JPCOVER
USE MODD_SURF_ATM_GRID_n,  ONLY : XLAT, XLON, CGRID, XGRID_PAR
USE MODD_SURF_ATM_n,       ONLY : XCOVER, LCOVER, XSEA, XWATER, XNATURE, XTOWN, &
                                  NSIZE_NATURE, NSIZE_SEA, NR_NATURE, NR_SEA, &
                                  NSIZE_TOWN, NSIZE_WATER,NR_TOWN,NR_WATER,NSIZE_FULL,&
                                  NDIM_NATURE, NDIM_SEA,                  &
                                  NDIM_TOWN,NDIM_WATER,NDIM_FULL
USE MODD_PREP,             ONLY : CINGRID_TYPE, CINTERP_TYPE
!
USE MODI_OPEN_AUX_IO_SURF
USE MODI_READ_SURF
USE MODI_CLOSE_AUX_IO_SURF
USE MODI_PREP_GRID_EXTERN
USE MODI_HOR_INTERPOL
USE MODI_PREP_OUTPUT_GRID
USE MODI_CONVERT_COVER_FRAC
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
CHARACTER(LEN=6),     INTENT(IN)  :: HPROGRAM    ! program calling
CHARACTER(LEN=28),    INTENT(IN)  :: HINIFILE    ! input atmospheric file name
CHARACTER(LEN=6),     INTENT(IN)  :: HINIFILETYPE! input atmospheric file type
LOGICAL,              INTENT(OUT) :: OECOCLIMAP  ! flag to use ecoclimap
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER :: IRESP
INTEGER :: ILUOUT
INTEGER :: INI     ! total 1D dimension (input grid)
INTEGER :: IL      ! total 1D dimension (output grid)
INTEGER :: JCOVER  ! loop counter
REAL, DIMENSION(:,:), POINTER     :: ZCOVER
REAL, DIMENSION(:),   ALLOCATABLE :: ZSUM
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ZOOM_PGD_COVER',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!*      1.     Preparation of IO for reading in the file
!              -----------------------------------------
!
!* Note that all points are read, even those without physical meaning.
!  These points will not be used during the horizontal interpolation step.
!  Their value must be defined as XUNDEF.
!
CALL OPEN_AUX_IO_SURF(HINIFILE,HINIFILETYPE,'FULL  ')
!
CALL READ_SURF(HPROGRAM,'ECOCLIMAP',OECOCLIMAP,IRESP)
IF (.NOT. OECOCLIMAP) THEN
  WRITE(ILUOUT,*) 'ERROR :'
  WRITE(ILUOUT,*) 'The zoom of PGD files without Ecoclimap is not implemented yet'
  WRITE(ILUOUT,*) 'Routine zoom_pgd_cover.f90 must be updated'
  WRITE(ILUOUT,*) 'to interpolate all COVER physiographic fields'
  CALL ABOR1_SFX('ZOOM_PGD_COVER: ZOOM OF PGD FILES WITHOUT ECOCLIMAP NOT IMPLEMENTED YET')
END IF
!------------------------------------------------------------------------------
!
!*      2.     Reading of grid
!              ---------------
!
CALL PREP_GRID_EXTERN(HINIFILETYPE,ILUOUT,CINGRID_TYPE,CINTERP_TYPE,INI)
!
CALL PREP_OUTPUT_GRID(ILUOUT,CGRID,XGRID_PAR,XLAT,XLON)
!
!------------------------------------------------------------------------------
!
!*      3.     Reading of cover
!              ----------------
!
!
ALLOCATE(LCOVER(JPCOVER))
CALL READ_SURF(HPROGRAM,'COVER',LCOVER(:),IRESP,HDIR='-')
!
ALLOCATE(ZCOVER(INI,JPCOVER))
ZCOVER=0.
!
DO JCOVER=1,JPCOVER
  WRITE(YRECFM,'(A5,I3.3)') 'COVER',JCOVER
!
  IF (LCOVER(JCOVER)) THEN
      CALL READ_SURF(HPROGRAM,YRECFM,ZCOVER(:,JCOVER),IRESP,HDIR='A')
   ENDIF
END DO
!
CALL CLOSE_AUX_IO_SURF(HINIFILE,HINIFILETYPE)
!------------------------------------------------------------------------------
!
!*      4.     Interpolations
!              --------------
!
IL = SIZE(XLAT)
ALLOCATE(XCOVER(IL,JPCOVER))
!
CALL HOR_INTERPOL(ILUOUT,ZCOVER,XCOVER)
!
DEALLOCATE(ZCOVER)
!
CALL CLEAN_PREP_OUTPUT_GRID
!------------------------------------------------------------------------------
!
!*      5.     Coherence check
!              ---------------
! 
ALLOCATE(ZSUM(IL))
ZSUM = 0.
DO JCOVER=1,JPCOVER
  ZSUM(:) = ZSUM(:) + XCOVER(:,JCOVER)
END DO
!
DO JCOVER=1,JPCOVER
  XCOVER(:,JCOVER) = XCOVER(:,JCOVER)/ZSUM(:)
END DO
!
DO JCOVER=1,JPCOVER
  IF (ALL(XCOVER(:,JCOVER)==0.)) LCOVER(JCOVER) = .FALSE.
END DO
!------------------------------------------------------------------------------
!
!*      6.     Fractions
!              ---------
!
ALLOCATE(XSEA   (IL))
ALLOCATE(XWATER (IL))
ALLOCATE(XNATURE(IL))
ALLOCATE(XTOWN  (IL))
CALL CONVERT_COVER_FRAC(XCOVER,XSEA,XNATURE,XTOWN,XWATER)
!
! When the model runs in multiproc, NSIZE* represents the number of points
! on a proc, and NDIM* the total number of points on all procs.
! The following definition of NDIM* won't be correct any more when the PGD
! runs in multiproc.
!
NSIZE_NATURE    = COUNT(XNATURE(:) > 0.0)
NSIZE_WATER     = COUNT(XWATER (:) > 0.0)
NSIZE_SEA       = COUNT(XSEA   (:) > 0.0)
NSIZE_TOWN      = COUNT(XTOWN  (:) > 0.0)
NSIZE_FULL      = IL
!
NDIM_NATURE    = COUNT(XNATURE(:) > 0.0)
NDIM_WATER     = COUNT(XWATER (:) > 0.0)
NDIM_SEA       = COUNT(XSEA   (:) > 0.0)
NDIM_TOWN      = COUNT(XTOWN  (:) > 0.0)
NDIM_FULL      = IL


ALLOCATE(NR_NATURE (NSIZE_NATURE))
ALLOCATE(NR_TOWN   (NSIZE_TOWN  ))
ALLOCATE(NR_WATER  (NSIZE_WATER ))
ALLOCATE(NR_SEA    (NSIZE_SEA   ))
!
IF (NSIZE_SEA   >0)CALL GET_1D_MASK( NSIZE_SEA,    NSIZE_FULL, XSEA   , NR_SEA   )
IF (NSIZE_WATER >0)CALL GET_1D_MASK( NSIZE_WATER,  NSIZE_FULL, XWATER , NR_WATER )
IF (NSIZE_TOWN  >0)CALL GET_1D_MASK( NSIZE_TOWN,   NSIZE_FULL, XTOWN  , NR_TOWN  )
IF (NSIZE_NATURE>0)CALL GET_1D_MASK( NSIZE_NATURE, NSIZE_FULL, XNATURE, NR_NATURE)

!_______________________________________________________________________________
!
IF (LHOOK) CALL DR_HOOK('ZOOM_PGD_COVER',1,ZHOOK_HANDLE)
END SUBROUTINE ZOOM_PGD_COVER
