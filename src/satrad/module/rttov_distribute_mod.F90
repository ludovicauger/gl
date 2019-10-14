module rttov_distribute_mod
! Description:
!   Distribution of parameters for parallel run.
!
! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
! 2011/01 Initial version Tomas Wilhelmsson
! 2017/02 Updated for RTTOV-12.1 Tomas Wilhelmsson
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
use mpl_module, only : mpl_broadcast, mpl_abort, mpl_myrank
use parkind1, only : jpim, jprb

#include "throw.h"

implicit none

interface rttov_distribute
  module procedure rttov_distribute_logical,     &
                &  rttov_distribute_character,   &
                &  rttov_distribute_character1D, &
                &  rttov_distribute_character2D, &
                &  rttov_distribute_integer,     &
                &  rttov_distribute_integer1D,   &
                &  rttov_distribute_real,        &
                &  rttov_distribute_real1D
end interface

interface rttov_allocate_and_distribute
  module procedure rttov_distribute_character_pointer1D, &
                &  rttov_distribute_character_pointer2D, &
                &  rttov_distribute_integer_pointer1D,   &
                &  rttov_distribute_integer_pointer2D,   &
                &  rttov_distribute_integer_pointer3D,   &
                &  rttov_distribute_real_pointer1D,      &
                &  rttov_distribute_real_pointer2D,      &
                &  rttov_distribute_real_pointer3D,      &
                &  rttov_distribute_real_pointer4D,      &
                &  rttov_distribute_complex_pointer1D
end interface

public :: rttov_distribute, rttov_allocate_and_distribute

private

integer(kind=jpim) :: ntag = 0

contains

subroutine rttov_distribute_logical(kioproc, lval)
  integer(kind=jpim), intent(in)    :: kioproc
  logical,            intent(inout) :: lval
  
  integer(kind=jpim) :: ival

  character(len=24), parameter :: cmyname = 'rttov_distribute_logical'

  ival = 0
  if (lval) ival = 1

  ntag = ntag + 1
  call MPL_BROADCAST(ival,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  lval = (ival == 1)

end subroutine rttov_distribute_logical

subroutine rttov_distribute_character(kioproc, cdval)
  integer(kind=jpim), intent(in)    :: kioproc
  character(len=*),   intent(inout) :: cdval
  character(len=26) :: cmyname = 'rttov_distribute_character'

  ntag = ntag + 1
  call MPL_BROADCAST(cdval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
end subroutine rttov_distribute_character


subroutine rttov_distribute_character1D(kioproc, cdval)
  integer(kind=jpim), intent(in)    :: kioproc
  character(len=*),   intent(inout) :: cdval(:)

  character(len=28), parameter :: cmyname = 'rttov_distribute_character1D'
  integer(kind=jpim) :: i

  do i = 1, size(cdval)
    ntag = ntag + 1
    call MPL_BROADCAST(cdval(i),KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  end do
end subroutine rttov_distribute_character1D


subroutine rttov_distribute_character2D(kioproc, cdval)
  integer(kind=jpim), intent(in)    :: kioproc
  character(len=*),   intent(inout) :: cdval(:,:)

  character(len=28), parameter :: cmyname = 'rttov_distribute_character2D'
  integer(kind=jpim) :: i,j

  do i = 1, size(cdval,1)
    do j = 1, size(cdval,2)
      ntag = ntag + 1
      call MPL_BROADCAST(cdval(i,j),KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
    end do
  end do
end subroutine rttov_distribute_character2D


subroutine rttov_distribute_character_pointer1D(kioproc, cdval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! character(len=*), pointer, intent(inout) :: cdval(:)
  character(len=*), pointer :: cdval(:)

  integer(kind=jpim) :: i,idims(1),ierr,imyproc
  character(len=36) :: cmyname = 'rttov_distribute_character_pointer1D'

  if (associated(cdval)) then
    idims = ubound(cdval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(1) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(cdval(idims(1)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    do i = 1, idims(1)
      ntag = ntag + 1
      call MPL_BROADCAST(cdval(i),KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
    end do
  endif
end subroutine rttov_distribute_character_pointer1D


subroutine rttov_distribute_character_pointer2D(kioproc, cdval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! character(len=*), pointer, intent(inout) :: cdval(:,:)
  character(len=*), pointer :: cdval(:,:)

  integer(kind=jpim) :: i,j,idims(2),ierr,imyproc
  character(len=36) :: cmyname = 'rttov_distribute_character_pointer2D'

  if (associated(cdval)) then
    idims = ubound(cdval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(1) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(cdval(idims(1),idims(2)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    do i = 1, idims(1)
      do j = 1, idims(2)
        ntag = ntag + 1
        call MPL_BROADCAST(cdval(i,j),KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
      end do
    end do
  endif
end subroutine rttov_distribute_character_pointer2D


subroutine rttov_distribute_integer(kioproc, kval)
  integer(kind=jpim), intent(in)    :: kioproc
  integer(kind=jpim), intent(inout) :: kval

  character(len=24), parameter :: cmyname = 'rttov_distribute_integer'

  ntag = ntag + 1
  call MPL_BROADCAST(kval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
end subroutine rttov_distribute_integer


subroutine rttov_distribute_integer1D(kioproc, kval)
  integer(kind=jpim), intent(in)    :: kioproc
  integer(kind=jpim), intent(inout) :: kval(:)

  character(len=26), parameter :: cmyname = 'rttov_distribute_integer'

  ntag = ntag + 1
  call MPL_BROADCAST(kval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
end subroutine rttov_distribute_integer1D


subroutine rttov_distribute_integer_pointer1D(kioproc, kval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! integer(kind=jpim), pointer, intent(inout) :: kval(:)
  integer(kind=jpim), pointer :: kval(:)

  integer(kind=jpim) :: idims(2), ierr, imyproc
  character(len=34) :: cmyname = 'rttov_distribute_integer_pointer1D'

  if (associated(kval)) then
    idims(1:1) = lbound(kval)
    idims(2:2) = ubound(kval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(2) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(kval(idims(1):idims(2)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    ntag = ntag + 1
    call MPL_BROADCAST(kval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  endif
end subroutine rttov_distribute_integer_pointer1D


subroutine rttov_distribute_integer_pointer2D(kioproc, kval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! integer(kind=jpim), pointer, intent(inout) :: kval(:)
  integer(kind=jpim), pointer :: kval(:,:)  

  integer(kind=jpim) :: idims(4),ierr,imyproc
  character(len=31) :: cmyname = 'rttov_distribute_integer_pointer2D'

  if (associated(kval)) then
    idims(1:2) = lbound(kval)
    idims(3:4) = ubound(kval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(3) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(kval(idims(1):idims(3),idims(2):idims(4)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    ntag = ntag + 1
    call MPL_BROADCAST(kval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  endif
end subroutine rttov_distribute_integer_pointer2D


subroutine rttov_distribute_integer_pointer3D(kioproc, kval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! integer(kind=jpim), pointer, intent(inout) :: kval(:)
  integer(kind=jpim), pointer :: kval(:,:,:)

  integer(kind=jpim) :: idims(6),ierr,imyproc
  character(len=31) :: cmyname = 'rttov_distribute_integer_pointer3D'

  if (associated(kval)) then
    idims(1:3) = lbound(kval)
    idims(4:6) = ubound(kval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(4) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(kval(idims(1):idims(4),idims(2):idims(5),idims(3):idims(6)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    ntag = ntag + 1
    call MPL_BROADCAST(kval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  endif
end subroutine rttov_distribute_integer_pointer3D


subroutine rttov_distribute_real(kioproc, pval)
  integer(kind=jpim), intent(in)    :: kioproc
  real(kind=jprb),    intent(inout) :: pval

  character(len=21) :: cmyname = 'rttov_distribute_real'

  ntag = ntag + 1
  call MPL_BROADCAST(pval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
end subroutine rttov_distribute_real


subroutine rttov_distribute_real1D(kioproc, pval)
  integer(kind=jpim), intent(in)    :: kioproc
  real(kind=jprb),    intent(inout) :: pval(:)

  character(len=23) :: cmyname = 'rttov_distribute_real1D'

  ntag = ntag + 1
  call MPL_BROADCAST(pval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
end subroutine rttov_distribute_real1D


subroutine rttov_distribute_real_pointer1D(kioproc, pval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
!
! real(kind=jprb), pointer, intent(inout) :: pval(:)
  real(kind=jprb), pointer :: pval(:)  

  integer(kind=jpim) :: idims(2),ierr,imyproc
  character(len=31) :: cmyname = 'rttov_distribute_real_pointer1D'

  if (associated(pval)) then
    idims(1:1) = lbound(pval)
    idims(2:2) = ubound(pval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(2) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(pval(idims(1):idims(2)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    ntag = ntag + 1
    call MPL_BROADCAST(pval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  endif
end subroutine rttov_distribute_real_pointer1D


subroutine rttov_distribute_real_pointer2D(kioproc, pval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! real(kind=jprb), pointer, intent(inout) :: pval(:)
  real(kind=jprb), pointer :: pval(:,:)  

  integer(kind=jpim) :: idims(4),ierr,imyproc
  character(len=31) :: cmyname = 'rttov_distribute_real_pointer2D'

  if (associated(pval)) then
    idims(1:2) = lbound(pval)
    idims(3:4) = ubound(pval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(3) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(pval(idims(1):idims(3),idims(2):idims(4)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    ntag = ntag + 1
    call MPL_BROADCAST(pval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  endif
end subroutine rttov_distribute_real_pointer2D


subroutine rttov_distribute_real_pointer3D(kioproc, pval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! real(kind=jprb), pointer, intent(inout) :: pval(:)
  real(kind=jprb), pointer :: pval(:,:,:)

  integer(kind=jpim) :: idims(6),ierr,imyproc
  character(len=31) :: cmyname = 'rttov_distribute_real_pointer3D'

  if (associated(pval)) then
    idims(1:3) = lbound(pval)
    idims(4:6) = ubound(pval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(4) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(pval(idims(1):idims(4),idims(2):idims(5),idims(3):idims(6)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    ntag = ntag + 1
    call MPL_BROADCAST(pval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  endif
end subroutine rttov_distribute_real_pointer3D


subroutine rttov_distribute_real_pointer4D(kioproc, pval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! real(kind=jprb), pointer, intent(inout) :: pval(:)
  real(kind=jprb), pointer :: pval(:,:,:,:)

  integer(kind=jpim) :: idims(8),ierr,imyproc
  character(len=31) :: cmyname = 'rttov_distribute_real_pointer4D'

  if (associated(pval)) then
    idims(1:4) = lbound(pval)
    idims(5:8) = ubound(pval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(1) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(pval(idims(1):idims(5),idims(2):idims(6),idims(3):idims(7),idims(4):idims(8)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    ntag = ntag + 1
    call MPL_BROADCAST(pval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
  endif
end subroutine rttov_distribute_real_pointer4D


subroutine rttov_distribute_complex_pointer1D(kioproc, pval)
  integer(kind=jpim), intent(in) :: kioproc
! Can't have INTENT on NEC for POINTER
! complex(kind=jprb), pointer, intent(inout) :: pval(:)
  complex(kind=jprb), pointer :: pval(:)

  integer(kind=jpim) :: idims(2),ierr,imyproc
  real(kind=jpim), allocatable :: zval(:,:)
  character(len=31) :: cmyname = 'rttov_distribute_real_pointer1D'

  if (associated(pval)) then
    idims(1:1) = lbound(pval)
    idims(2:2) = ubound(pval)
  else
    idims = -1
  endif

  ntag = ntag + 1
  call MPL_BROADCAST(idims,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)

  if (idims(2) >= 0) then
    imyproc = MPL_MYRANK()
    if (imyproc /= kioproc) then
      allocate(pval(idims(1):idims(2)), stat=ierr)
      if  (ierr /= 0) call MPL_ABORT(cmyname)
    endif

    allocate(zval(idims(1):idims(2),2), stat=ierr)
    if  (ierr /= 0) call MPL_ABORT(cmyname)
    if (imyproc == kioproc) then
      zval(:,1) =  real(pval, kind=jprb)
      zval(:,2) = aimag(pval)
    endif
    ntag = ntag + 1
    call MPL_BROADCAST(zval,KROOT=kioproc,KTAG=ntag,CDSTRING=cmyname)
    if (imyproc /= kioproc) then
      pval = cmplx(zval(:,1),zval(:,2),kind=jprb)
    endif
    deallocate(zval)
  endif
end subroutine rttov_distribute_complex_pointer1D

end module rttov_distribute_mod

