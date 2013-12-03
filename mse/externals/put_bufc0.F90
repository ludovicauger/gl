!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/put_bufc0.f90,v $ $Revision: 1.2 $ $Date: 2005/03/31 14:59:48 $
!-----------------------------------------------------------------
      SUBROUTINE PUT_BUFC0(HNAME,CFIELD,KLEN,KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *PUT_BUFC0* - put the character (SIZE KLEN) HNAME in a buffer contained in MODD_BUFCO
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
USE MODD_BUFC0,   ONLY :  JPDIMBUFC0,CBUFC0, CC0NAME, NWC0
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER(KIND=JPIM),           INTENT(IN)   :: KLEN      ! number of points
CHARACTER(LEN=6),             INTENT(IN)   :: HNAME     ! name of field
CHARACTER(LEN=KLEN),          INTENT(IN)   :: CFIELD    ! data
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
IF (LHOOK) CALL DR_HOOK('PUT_BUFC0',0,ZHOOK_HANDLE)
KRET=0
!
!
! test if buffer exist (if not, allocate buffer)
!
IF (.NOT. ALLOCATED(CBUFC0)) THEN
   ALLOCATE(CBUFC0(JPDIMBUFC0))
   ALLOCATE(CC0NAME(JPDIMBUFC0))
   NWC0=1
ELSE
!
   NWC0 = NWC0+1
!
! test dimension compatibility
!
   IF (NWC0 > SIZE(CBUFC0)) THEN
      KRET=-1
      IF (LHOOK) CALL DR_HOOK('PUT_BUFC0',1,ZHOOK_HANDLE)
      RETURN
   END IF
!
   IF (KLEN /= LEN(CBUFC0)) THEN
      KRET=-4
      IF (LHOOK) CALL DR_HOOK('PUT_BUFC0',1,ZHOOK_HANDLE)
      RETURN
   END IF
ENDIF
!
! test if field already in buffer
!
DO JI=1,NWC0-1
   IF (HNAME == CC0NAME(JI))  THEN
     IF (LHOOK) CALL DR_HOOK('PUT_BUFC0',1,ZHOOK_HANDLE)
     RETURN
   ENDIF
END DO
!
! if every thing OK, put the new field into buffer
!
CC0NAME(NWC0) = HNAME
CBUFC0(NWC0) = CFIELD
!
!
IF (LHOOK) CALL DR_HOOK('PUT_BUFC0',1,ZHOOK_HANDLE)
END SUBROUTINE PUT_BUFC0
