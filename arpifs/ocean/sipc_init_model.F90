SUBROUTINE SIPC_INIT_MODEL(KMODEL,KINFO)

!**** *SIPC_Init_Model* 

!     Purpose:
!     -------
!     - Attaches model to shared memory segment pool used to exchange 
!       initial infos.

!**   Interface:
!     ---------
!       *CALL*  *SIPC_Init_Model(...)*

!     Input:
!     -----
!                1        : kmodel=1 remote model (integer)

!     Output:
!     ------
!                kinfo    : error status

!     Workspace:
!     ---------
!     None

!     Externals:
!     ---------    
!     sleep, svipc_open,  
!     Reference:
!     ---------

!     Author:
!     -------
!      S. Valcke      97/08/12

!     Modifications:
!     --------------
! --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PAR_COU     ! Module with number of field exchanged
USE PAR_SIPC    ! Module with number of byte per real, integer, ...
USE YOM_INPC    ! Module with handles of shared memory pools
USE YOM_OAS     ! Module with communication technique, 
                ! experiment and model names
USE YOMLUN   , ONLY : NULOUT

! --------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KMODEL
INTEGER(KIND=JPIM),INTENT(OUT)   :: KINFO 

! --------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IC, ICUMUL, IMRC
CHARACTER(LEN=7) :: CLMODNAMR, CLMODNAMW
LOGICAL :: LLDUMMY
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!* ---------------------------- Poema verses ----------------------------

! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!*    1. Initializations
!        ---------------

IF (LHOOK) CALL DR_HOOK('SIPC_INIT_MODEL',0,ZHOOK_HANDLE)
WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) ' Entering  ROUTINE SIPC_Init_Model'
WRITE (NULOUT,*) ' from modele ', cpmodnam
WRITE (NULOUT,*) ' '

!* Zeroes error codes

ICUMUL = 0

!*   2. IF dummy FILE 'DUMMY_file' exists, attach to the shared-memory pool 
!       used to communicate initial infos between coupler and remote model
!       ------------------------------------------------------------------

KINFO = 0
LLDUMMY = .FALSE.
IC = 0
DO WHILE ( .NOT. LLDUMMY )
  INQUIRE(FILE='DUMMY_SIPC', EXIST=lldummy)
  CALL SLEEP(2)
  IC=IC+1
  IF(IC == JPTEST) THEN
    LLDUMMY = .TRUE.
    KINFO = -1
  ENDIF
ENDDO

IF (KINFO == 0) THEN

! Attach to pool for infos written by the model, READ by oasis. 

  IMRC = 0
  CLMODNAMR = CPMODNAM//'R'
  CALL SVIPC_OPEN(MPOOLINITR, CLMODNAMR, 0, IMRC)

!* Find error if any

  IF (IMRC < 0) THEN
    WRITE (NULOUT,*) 'Problem in attaching to the pool',&
     & clmodnamr   
    ICUMUL = ICUMUL + 1
  ELSE
    WRITE (NULOUT,*) 'Pool for initial infos read by oasis'
    WRITE (NULOUT,*) 'is attached to ', cpmodnam
  ENDIF

! Attach to pool of one segment for infos READ by model, written by oasis

  IMRC = 0
  CLMODNAMW = CPMODNAM//'W'
  CALL SVIPC_OPEN(MPOOLINITW, CLMODNAMW, 0, IMRC)

!* Find error if any

  IF (IMRC < 0) THEN
    WRITE (NULOUT,*) 'Problem in attaching to the pool ',&
     & clmodnamw   
    ICUMUL = ICUMUL + 1
  ELSE
    WRITE (NULOUT,*) 'Pool for initial infos written by oasis'
    WRITE (NULOUT,*) 'is attached to ',  cpmodnam
  ENDIF

ENDIF

!* Change error status if any error occurs

IF (ICUMUL /= 0) KINFO = ICUMUL
IF (KINFO < 0) KINFO = 2

!*    4. End of routine
!        --------------

WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) &
 & '          --------- End of routine SIPC_Init_Model ---------'  
CALL FLUSH(NULOUT)
IF (LHOOK) CALL DR_HOOK('SIPC_INIT_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE SIPC_INIT_MODEL
