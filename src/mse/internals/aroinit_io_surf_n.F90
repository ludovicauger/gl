!     ################################
MODULE MODI_AROINIT_IO_SURF_N
!     ################################
INTERFACE
SUBROUTINE AROINIT_IO_SURF_N(HPROGRAM,HMASK,HACTION)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION  ! action performed ('READ ','WRITE')

END SUBROUTINE AROINIT_IO_SURF_N
END INTERFACE
END MODULE MODI_AROINIT_IO_SURF_N

!     #############################################################
SUBROUTINE AROINIT_IO_SURF_N(HPROGRAM,HMASK,HACTION)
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
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2004
!!
!!      11-2008  A.Alias Call to init_io_surf_fa_n added  for FA files
!!      09-2012  P.Marguinaud : Cleaning
!-------------------------------------------------------------------------------
!
USE MODI_GET_SURF_MASK_N
USE MODI_GET_TYPE_DIM_N

USE MODD_IO_SURF_ARO, ONLY : NLUOUT, NMASK, CMASK, NKPROMA, YSURFEX_CACHE_IN, YSURFEX_CACHE_IN_IO_SURF
USE MODD_SURFEX_ARO, ONLY : YSURFEX_ARO_CUR

IMPLICIT NONE

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION  ! action performed ('READ ','WRITE')

INTEGER           :: ILU            ! 1D physical dimension of entire surface
INTEGER           :: ILM            ! 1D physical dimension of any surface type

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROINIT_IO_SURF_N',0,ZHOOK_HANDLE)

YSURFEX_CACHE_IN => YSURFEX_CACHE_IN_IO_SURF

ILU = NKPROMA

CMASK=HMASK
ILM = ILU
CALL GET_TYPE_DIM_N(YSURFEX_ARO_CUR%DTCO, YSURFEX_ARO_CUR%U, HMASK,ILM)
ALLOCATE(NMASK(ILM))
CALL GET_SURF_MASK_N(YSURFEX_ARO_CUR%DTCO, YSURFEX_ARO_CUR%U, HMASK,ILM,NMASK,ILU,NLUOUT)

IF (LHOOK) CALL DR_HOOK('AROINIT_IO_SURF_N',1,ZHOOK_HANDLE)

END SUBROUTINE AROINIT_IO_SURF_N

