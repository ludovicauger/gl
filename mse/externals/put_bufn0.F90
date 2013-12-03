!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/put_bufn0.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:53:46 $
!-----------------------------------------------------------------
      SUBROUTINE PUT_BUFN0(HNAME,KFIELD,KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *PUT_BUFN0* - put the integer HNAME in a buffer contained in MODD_BUFN0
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
USE MODD_BUFN0,   ONLY :  JPDIMBUFN0,NBUFN0, CN0NAME, NWN0
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),             INTENT(IN)   :: HNAME        ! name of field
INTEGER(KIND=JPIM),           INTENT(IN)   :: KFIELD       ! data
INTEGER(KIND=JPIM),           INTENT(OUT)  :: KRET         ! error code
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER ::                                    JI    !loop index
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PUT_BUFN0',0,ZHOOK_HANDLE)
KRET=0
!
!
! test if buffer exist (if not, allocate buffer)
!
IF (.NOT. ALLOCATED(NBUFN0)) THEN
   ALLOCATE(NBUFN0(JPDIMBUFN0))
   ALLOCATE(CN0NAME(JPDIMBUFN0))
   NWN0=1
ELSE
!
NWN0 = NWN0+1
!
! test dimension compatibility
!
   IF (NWN0 > SIZE(NBUFN0)) THEN
      KRET=-1
      IF (LHOOK) CALL DR_HOOK('PUT_BUFN0',1,ZHOOK_HANDLE)
      RETURN
   END IF
!
ENDIF
!
! test if field already in buffer
!
DO JI=1,NWN0-1
   IF (HNAME == CN0NAME(JI))  THEN
     IF (LHOOK) CALL DR_HOOK('PUT_BUFN0',1,ZHOOK_HANDLE)
     RETURN
   ENDIF
END DO
!
! if every thing OK, put the new field into buffer
!
CN0NAME(NWN0) = HNAME
NBUFN0(NWN0) = KFIELD
!
!
IF (LHOOK) CALL DR_HOOK('PUT_BUFN0',1,ZHOOK_HANDLE)
END SUBROUTINE PUT_BUFN0
