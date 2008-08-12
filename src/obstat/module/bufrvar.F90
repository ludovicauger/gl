!-----------------------------------------------------------------------

module bufrvar                        !   bufr-specific stuff
!
! Magical variables used in Milan's BUFR-decoding software
!
integer isecsup(9),isec0(3),isec1(40), &
        isec2(4096),isec3(4),isec4(2)           ! bufr header arrays
parameter(jelem=160000,jwork=4096000,jvals=360000) ! bufr magic numbers
parameter(kelem=80000,kvals=360000) ! bufr magic numbers
character(len=64) :: cnames(kelem)            ! bufr strings
character(len=24) :: cunits(kelem)            ! bufr strings
real values(jvals)                            ! element values
real*8 values64(jvals)
character(len=80) :: cEntries(jvals)             ! element entries
integer ielem
integer ktdlen,ktdexl                         ! nbs of data descriptors
integer ktdlst(jelem),ktdexp(jelem)           ! lists of data descriptors
integer ikey(46)                              ! expanded RDB key
integer ibox,iapp,ilen,iboxr(jwork)           ! from bubox
real vals(jvals)  ! was jvals*4               ! from bubox
real*8 vals64(jvals)
character(len=64) :: cboxn(jelem)                ! from bubox
character(len=24) :: cboxu(jelem)                ! from bubox
!
! Global variables used in BUFR data scanning
integer :: ibufrProdsize
real, allocatable :: ibufrProduct(:)    ! will be ibufrProduct(ibufrProdsize)

end module bufrvar

!-----------------------------------------------------------------------

 
