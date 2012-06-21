module yomonedvar
      
use parkind1  ,only : jpim     ,jprb

implicit none

save

real (kind=jprb), allocatable:: rcor_t (:,:)
real (kind=jprb), allocatable:: rcor_q (:,:)
real (kind=jprb), allocatable:: rcor_r (:,:)

end module yomonedvar
