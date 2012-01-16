MODULE lfi_header
 
 !
 ! Module for lfi header information
 ! 
 ! Ulf Andrae, SMHI, 2011
 !

 USE glkind
 USE typez

 IMPLICIT NONE

 SAVE

 INTEGER,           PARAMETER :: maxconf = 1000
 CHARACTER(LEN=10), PARAMETER :: lfilog = 'lfilog'

 TYPE (lfi_header_type) :: lfih

 CONTAINS

 !-------------------------------------------------------
 !-------------------------------------------------------
 !-------------------------------------------------------

 SUBROUTINE setup_lfi_header

   IMPLICIT NONE

   INTEGER :: i

   ALLOCATE(lfih%conf(maxconf))

   lfih%conf(:)%txt = '#'
   lfih%conf(:)%com = '-'
   lfih%nc = 0

 END SUBROUTINE setup_lfi_header

 !-------------------------------------------------------
 !-------------------------------------------------------
 !-------------------------------------------------------

 SUBROUTINE clear_lfi_header

   IMPLICIT NONE

   INTEGER :: i
 
   DO i=1,lfih%nc
     DEALLOCATE(lfih%conf(i)%val)
   ENDDO
    
   DEALLOCATE(lfih%conf)
   lfih%nc = 0

 END SUBROUTINE clear_lfi_header

 !-------------------------------------------------------
 !-------------------------------------------------------
 !-------------------------------------------------------

END MODULE lfi_header
