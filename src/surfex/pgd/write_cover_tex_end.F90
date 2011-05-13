!     ###############################
      MODULE MODI_WRITE_COVER_TEX_END
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################
INTERFACE
!
      SUBROUTINE WRITE_COVER_TEX_END(HPROGRAM)
!
CHARACTER(LEN=6),                INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
!
END SUBROUTINE WRITE_COVER_TEX_END
!
END INTERFACE
!
END MODULE MODI_WRITE_COVER_TEX_END


!     ##########################
      SUBROUTINE WRITE_COVER_TEX_END(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
!
!!**** *WRITE_COVER_TEX* closes the tex file
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    08/01/98
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
!
USE MODD_WRITE_COVER_TEX,ONLY : NTEX
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=6),                INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_COVER_TEX_END',0,ZHOOK_HANDLE)
IF (NTEX==0)  THEN 
  IF (LHOOK) CALL DR_HOOK('WRITE_COVER_TEX_END',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!* writing in the file
!
WRITE(NTEX,*) '}}'
WRITE(NTEX,*) '\end{document}'
!
!* close the file
!
IF (HPROGRAM=='MESONH') THEN
  CALL MNHCLOSE_WRITE_COVER_TEX
ELSEIF (HPROGRAM=='LFI   ') THEN
  CALL CLOSE_WRITE_COVER_TEX_LFI(NTEX)
ELSEIF (HPROGRAM=='AROME') THEN
  CALL AROCLOSE_WRITE_COVER_TEX(NTEX)
ELSE
  CLOSE(NTEX)
END IF      
!
NTEX=0
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITE_COVER_TEX_END',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_COVER_TEX_END
