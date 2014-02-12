!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/malardel/BIB_AROME/LIB_47/SURFEX_MYMODIF/PREP_SURFEX/LIB_BUFFER/get_bufx1.f90,v $ $Revision: 1.1 $ $Date: 2005/03/31 13:53:43 $
!-----------------------------------------------------------------
      SUBROUTINE GET_BUFX1(HNAME,KDIM,PFIELD,KRET)
      USE PARKIND1, ONLY : JPRB, JPIM
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *GET_BUFX1* - get the real field HNAME in a buffer contained in MODD_BUFX1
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
USE MODD_BUFX1,   ONLY :  XBUFX1, CX1NAME, NWX1
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=*),             INTENT(IN)   :: HNAME        ! name of field
INTEGER(KIND=JPIM),                      INTENT(IN)   :: KDIM      !  number of points
REAL(KIND=JPRB), DIMENSION(KDIM),        INTENT(OUT)  :: PFIELD ! array containing the data field
INTEGER(KIND=JPIM),                      INTENT(OUT)  :: KRET      !  error code
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER ::                                    JI    !loop index
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_BUFX1',0,ZHOOK_HANDLE)
KRET=0
!
IF (ALLOCATED(XBUFX1)) THEN
!
   IF (KDIM/=SIZE(XBUFX1,1)) THEN
      KRET=-2
      IF (LHOOK) CALL DR_HOOK('GET_BUFX1',1,ZHOOK_HANDLE)
      RETURN
   ELSE
!
      DO JI=1,NWX1
         IF (TRIM(HNAME) == CX1NAME(JI)) THEN
            PFIELD(:) = XBUFX1(:,JI)
            IF (LHOOK) CALL DR_HOOK('GET_BUFX1',1,ZHOOK_HANDLE)
            RETURN
         END IF
      END DO
      KRET=-3
!
   ENDIF
!
ELSE
KRET=-1
ENDIF
!
!
IF (LHOOK) CALL DR_HOOK('GET_BUFX1',1,ZHOOK_HANDLE)
END SUBROUTINE GET_BUFX1
