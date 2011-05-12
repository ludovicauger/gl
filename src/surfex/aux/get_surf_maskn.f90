!     #####################################################
      SUBROUTINE GET_SURF_MASK_n(HTYPE,KDIM,KMASK,KLU,KLUOUT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################################
!
!!****  *GET_SURF_MASK_n* - routine to define the masks between all surface 
!!    points and each of the four surface types
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    -------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson    *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_n, ONLY : XCOVER, XNATURE, XSEA, XTOWN, XWATER
USE MODD_SURf_PAR,   ONLY : NUNDEF
!
USE MODI_CONVERT_COVER_FRAC
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=*),  INTENT(IN)    :: HTYPE    ! Type of surface
INTEGER, INTENT(IN)              :: KDIM     ! dimension of mask
INTEGER, DIMENSION(KDIM)         :: KMASK    ! mask for reading of the files
INTEGER, INTENT(INOUT)           :: KLU      ! expected physical size of full surface array
INTEGER, INTENT(IN)              :: KLUOUT   ! output listing logical unit 
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZSEA   ! sea cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZNATURE! nature cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZTOWN  ! town cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZWATER ! water cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZFULL  ! total cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZLAND  ! land cover
!
INTEGER           :: ILU    ! total horizontal size
!-------------------------------------------------------------------------------
!
!*       1.     Dimension initializations:
!               -------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_SURF_MASK_N',0,ZHOOK_HANDLE)
IF (.NOT. ASSOCIATED(XCOVER)) THEN
  ALLOCATE(ZFULL(KLU))
  ZFULL=1.
  CALL GET_1D_MASK(KLU,KLU,ZFULL,KMASK)
  DEALLOCATE(ZFULL)
  IF (LHOOK) CALL DR_HOOK('GET_SURF_MASK_N',1,ZHOOK_HANDLE)
  RETURN
END IF
!
!-------------------------------------------------------------------------------
!
!
!*        2.    Fractions
!              ---------
!
ILU = SIZE(XCOVER,1)
!
IF (KLU==NUNDEF .OR. KLU==0) KLU = ILU
!
IF (ILU/=KLU) THEN
  WRITE(KLUOUT,*) 'Error in initialization of masks for reading or writing'
  WRITE(KLUOUT,*) 'size expected for reading/writing from atmosphere files : ',KLU
  WRITE(KLUOUT,*) 'size of surface array in module MODD_SURF_ATM           : ',ILU
  CALL ABOR1_SFX('GET_SURF_MASK: ERROR IN INITIALIZATION OF MASK FOR READING OR WRITING')
END IF
!
ALLOCATE(ZSEA   (ILU))
ALLOCATE(ZNATURE(ILU))
ALLOCATE(ZTOWN  (ILU))
ALLOCATE(ZWATER (ILU))
ALLOCATE(ZLAND  (ILU))
IF (.NOT. ASSOCIATED(XSEA)) THEN
  CALL CONVERT_COVER_FRAC(XCOVER,ZSEA,ZNATURE,ZTOWN,ZWATER)
ELSE
  ZSEA    = XSEA
  ZNATURE = XNATURE
  ZWATER  = XWATER
  ZTOWN   = XTOWN
END IF
ZLAND =  ZNATURE + ZTOWN
!
ALLOCATE(ZFULL(ILU))
ZFULL=1.
!
SELECT CASE (HTYPE)
  CASE ('FULL')
   CALL GET_1D_MASK(ILU,ILU,ZFULL,KMASK)
   !
  CASE ('EXTZON')
   CALL GET_1D_MASK(ILU,ILU,ZFULL,KMASK)
   !
  CASE ('NATURE')
   ILU = COUNT(ZNATURE(:) > 0.)
   CALL GET_1D_MASK(ILU,SIZE(ZNATURE),ZNATURE,KMASK)
   !
  CASE ('SEA')
   ILU = COUNT(ZSEA(:) > 0.)
   CALL GET_1D_MASK(ILU,SIZE(ZSEA),ZSEA,KMASK)
   !
  CASE ('TOWN')
   ILU = COUNT(ZTOWN(:) > 0.)
   CALL GET_1D_MASK(ILU,SIZE(ZTOWN),ZTOWN,KMASK)
   !
  CASE ('WATER')
   ILU = COUNT(ZWATER(:) > 0.)
   CALL GET_1D_MASK(ILU,SIZE(ZWATER),ZWATER,KMASK)
   !
  CASE ('LAND')
   ILU = COUNT(ZLAND(:) > 0.)
   CALL GET_1D_MASK(ILU,SIZE(ZLAND),ZLAND,KMASK)
END SELECT
!-------------------------------------------------------------------------------
DEALLOCATE(ZSEA   )
DEALLOCATE(ZNATURE)
DEALLOCATE(ZTOWN  )
DEALLOCATE(ZWATER )
DEALLOCATE(ZFULL  )
DEALLOCATE(ZLAND  )
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('GET_SURF_MASK_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_SURF_MASK_n
