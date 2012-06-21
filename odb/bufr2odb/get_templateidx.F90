   subroutine get_templateidx(ksubtype,ktdlen,ktdlst,kdlen,kdata,ktemplate,ktemplateidx)
#include "tsmbkind.h"
!
!
!**** *get_templateidx*
!
!
!     Purpose.
!     --------
!
!
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

      implicit none

! subroutine arguments

 INTEGER_M              ,intent(inout) :: ksubtype
 INTEGER_M              ,intent(inout) :: ktdlen
 INTEGER_M, dimension(:),intent(inout) :: ktdlst
 INTEGER_M              ,intent(inout) :: kdlen
 INTEGER_M, dimension(:),intent(inout) :: kdata
 INTEGER_M, dimension(:),intent(inout) :: ktemplate
 INTEGER_M, dimension(:),intent(inout) :: ktemplateidx


! Local variables

 INTEGER_M               :: i,j
 INTEGER_M               :: k
 INTEGER_M,parameter     :: kelem=40000
 INTEGER_M, dimension(kelem):: ktdexp
 INTEGER_M, dimension(40) ::ksec1
 character(len=64), dimension(kelem):: cnames
 character(len=24), dimension(kelem):: cunits
 INTEGER_M               :: kerr
 INTEGER_M               :: ktdexl

 kerr=0
 k=0
 ksec1=0
 ksec1(7)=ksubtype
 ksec1(8)=1
 ksec1(15)=11
 ksec1(3)=98
 ksec1(2)=3

 call buxdes(k,ksec1,ktdlen,ktdlst,kdlen,kdata,kelem, &
             ktdexl,ktdexp,cnames,cunits,kerr)
 if(kerr /= 0) then
   print*,'buxdes error ',kerr
   do i=1,kdlen
     write(*,*) i, kdata(i)
   end do

   do i=1,ktdlen
     write(*,*) i, ktdlst(i)
   end do
   call bexit(2)
 end if

!  do i=1,ktdexl
!    write(*,*) i, ktdexp(i)
!  end do


 ktemplateidx=0

 do i=1,size(ktemplate)
   do j=1,ktdexl

   if(ktemplate(i) == ktdexp(j)) then
      ktemplateidx(i)=j
      exit
   end if

   end do
 end do



end subroutine get_templateidx
