!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/get_bufc0.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:50:16 $
!-----------------------------------------------------------------
      SUBROUTINE GET_BUFC0(HNAME,HFIELD,KLEN,KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *GET_BUFC0* - get the character HNAME of lenght KLEN in a buffer contained in MODD_BUFC0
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
USE MODD_BUFC0,   ONLY :  CBUFC0, CC0NAME, NWC0
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER(KIND=JPIM),           INTENT(IN)   :: KLEN      ! length of HFIELD
CHARACTER(LEN=6),             INTENT(IN)   :: HNAME     ! name of field
CHARACTER(LEN=KLEN),          INTENT(OUT)  :: HFIELD    ! data
INTEGER(KIND=JPIM),           INTENT(OUT)  :: KRET      ! error code
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER ::                                    JI    !loop index
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_BUFC0',0,ZHOOK_HANDLE)
KRET=0
!
IF (ALLOCATED(CBUFC0)) THEN
!
   DO JI=1,NWC0
      IF (HNAME == CC0NAME(JI)) THEN
         HFIELD = CBUFC0(JI)
         IF (LHOOK) CALL DR_HOOK('GET_BUFC0',1,ZHOOK_HANDLE)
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
IF (LHOOK) CALL DR_HOOK('GET_BUFC0',1,ZHOOK_HANDLE)
END SUBROUTINE GET_BUFC0
