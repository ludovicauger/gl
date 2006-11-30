subroutine create_bitmap(sidx,no_elements,no_subsets,kelem, bitmap)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *create_bitmap*


!     Purpose.
!     --------




!**   Interface.
!     ----------


!     Method.
!     -------





!     Externals.
!     ----------



!     Reference.
!     ----------



!     Author.
!     -------

!          M. Dragosavac    *ECMWF*       


!     Modifications.
!     --------------

!          NONE.
!---------------------------------------------------------------------------

implicit none


INTEGER(KIND=JPIM), intent(inout)   :: sidx
INTEGER(KIND=JPIM), intent(inout)   :: no_elements
INTEGER(KIND=JPIM), intent(inout)   :: no_subsets
INTEGER(KIND=JPIM), intent(inout)   :: kelem
REAL(KIND=JPRB) , dimension(:) , intent(inout):: bitmap

INTEGER(KIND=JPIM)   :: i,j,ij,jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
 
IF (LHOOK) CALL DR_HOOK('CREATE_BITMAP',0,ZHOOK_HANDLE)
do j=1,no_subsets
  jj=(j-1)*kelem
  do i=sidx,sidx+no_elements-1
    ij=i+jj
    bitmap(ij)=0.0_JPRB
  ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('CREATE_BITMAP',1,ZHOOK_HANDLE)

end subroutine create_bitmap
