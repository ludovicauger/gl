!     ######spl
      SUBROUTINE AROINIT_IO_SURF_n(HPROGRAM,HMASK,HACTION)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROINIT_IO_SURF_n* - routine to open surface IO files (AROME universe, but read of a Meso-NH file with monoproc fmread/write)
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2004
!!
!!      11-2008  A.Alias Call to init_io_surf_fa_n added  for FA files
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODI_GET_SURF_MASK_n
USE MODI_GET_TYPE_DIM_n
USE MODI_INIT_IO_SURF_FA_n
!
USE MODD_IO_SURF_ARO, ONLY : COUT, NLUOUT,                  &
         NMASK, CMASK, CSTORAGE_TYPE, CMODE,                &
         NIU, NJU, NIB, NJB, NIE, NJE, CACTION, NMASDEV,    &
         NEXTI, NEXTJ, NGPTOT, MYPROC, NPROC,               &
         NGPTOTLS, NGPTOTMX, NPRCIDS, NTAG, NOFFSET,        &
         CFILETYPE, NI, NJ, NBLOCK, NKPROMA
!
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION  ! action performed ('READ ','WRITE')
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
INTEGER           :: ILU            ! 1D physical dimension of entire surface
INTEGER           :: ILM            ! 1D physical dimension of any surface type
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROINIT_IO_SURF_N',0,ZHOOK_HANDLE)
CACTION = HACTION
!
!
!*           initialisation of array dimensions
! 
!CALL WHICHPROC(MYPROC)
!
!*           initialisation 1D physical dimension and mask
! 
! ILU est la taille du tableau de COVER (FULL)
ILU = NKPROMA
!
CMASK=HMASK
ILM = ILU
CALL GET_TYPE_DIM_n(HMASK,ILM)
ALLOCATE(NMASK(ILM))
CALL GET_SURF_MASK_n(HMASK,ILM,NMASK,ILU,NLUOUT)
!
!Fichier de type pronostique de surface
 CSTORAGE_TYPE = 'SU'

IF (CFILETYPE == 'FA' ) THEN
   CALL INIT_IO_SURF_FA_N(HPROGRAM,HMASK,HACTION)
ENDIF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROINIT_IO_SURF_N',1,ZHOOK_HANDLE)
END SUBROUTINE AROINIT_IO_SURF_n
