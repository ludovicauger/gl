!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/get_bufn0.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:47:00 $
!-----------------------------------------------------------------
      SUBROUTINE GET_BUFN0(HNAME,KFIELD,KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *GET_BUFN0* - get the integer HNAME in a buffer contained in MODD_BUFN0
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
!!      Original    03/2005
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_BUFN0,   ONLY :  NBUFN0, CN0NAME, NWN0
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),             INTENT(IN)   :: HNAME     ! name of field
INTEGER(KIND=JPIM),           INTENT(OUT)  :: KFIELD    ! data
INTEGER(KIND=JPIM),           INTENT(OUT)  :: KRET      !  error code
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER ::                                    JI    !loop index
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_BUFN0',0,ZHOOK_HANDLE)
KRET=0
!
IF (ALLOCATED(NBUFN0)) THEN
!
   DO JI=1,NWN0
      IF (HNAME == CN0NAME(JI)) THEN
         KFIELD = NBUFN0(JI)
         IF (LHOOK) CALL DR_HOOK('GET_BUFN0',1,ZHOOK_HANDLE)
         RETURN
      END IF
   END DO
   KRET=-3
!
ELSE
KRET=-1
ENDIF
!
!
IF (LHOOK) CALL DR_HOOK('GET_BUFN0',1,ZHOOK_HANDLE)
END SUBROUTINE GET_BUFN0
