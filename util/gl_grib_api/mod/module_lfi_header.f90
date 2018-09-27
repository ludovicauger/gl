MODULE lfi_header
 
 !
 ! Module for lfi header information
 ! 
 ! Ulf Andrae, SMHI, 2011
 !

 USE typez, ONLY : lfi_header_type

 IMPLICIT NONE

 SAVE

 INTEGER,           PARAMETER :: maxconf = 1000
 INTEGER,           PARAMETER :: ntiles = 4
 CHARACTER(LEN=10), PARAMETER :: lfilog = 'lfilog'
 CHARACTER(LEN=10), PARAMETER :: tiles(ntiles) = (/'SEA   ','WATER ','TOWN  ','NATURE'/)
 

 INTEGER(KIND=8) :: ibuf_size = 0
 INTEGER(KIND=8), ALLOCATABLE :: ibuf_name(:),ibuf_type(:)
 INTEGER(KIND=8), ALLOCATABLE :: idim1(:),idim2(:)

 TYPE (lfi_header_type) :: lfih

 CONTAINS

 !-------------------------------------------------------
 !-------------------------------------------------------
 !-------------------------------------------------------

 SUBROUTINE setup_lfi_header(nconf)

   USE glkind, ONLY: jpim

   IMPLICIT NONE

   INTEGER(KIND=jpim), OPTIONAL :: nconf

   INTEGER(KIND=jpim) :: iconf

   IF (PRESENT(nconf)) THEN
    iconf = nconf
   ELSE
    iconf = maxconf
   ENDIF

   ALLOCATE(lfih%conf(iconf))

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

   IF (ALLOCATED(idim1)) &
   DEALLOCATE(idim1,idim2,ibuf_name,ibuf_type)

 END SUBROUTINE clear_lfi_header

 !-------------------------------------------------------
 !-------------------------------------------------------
 !-------------------------------------------------------

END MODULE lfi_header
