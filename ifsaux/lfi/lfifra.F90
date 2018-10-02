! Oct-2012 P. Marguinaud 64b LFI
SUBROUTINE LFIFRA64           &
&           (LDFRAN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
LOGICAL                LDFRAN                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIFRA_MT64            &
&           (LFI, LDFRAN)

END SUBROUTINE LFIFRA64

SUBROUTINE LFIFRA             &
&           (LDFRAN)
USE LFIMOD, ONLY : LFI => LFICOM_DEFAULT, &
&                   LFICOM_DEFAULT_INIT,   &
&                   NEW_LFI_DEFAULT
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
LOGICAL                LDFRAN                                 ! IN   

IF (.NOT. LFICOM_DEFAULT_INIT) CALL NEW_LFI_DEFAULT ()

CALL LFIFRA_MT             &
&           (LFI, LDFRAN)

END SUBROUTINE LFIFRA

SUBROUTINE LFIFRA_MT             &
&           (LFI, LDFRAN)
USE LFIMOD, ONLY : LFICOM
USE LFI_PRECISION
IMPLICIT NONE
! Arguments
TYPE (LFICOM)          LFI                                    ! INOUT
LOGICAL                LDFRAN                                 ! IN   
! Local integers
! Convert arguments


CALL LFIFRA_MT64            &
&           (LFI, LDFRAN)


END SUBROUTINE LFIFRA_MT

!INTF LDFRAN        IN    
