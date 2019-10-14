module obsop_sets
!-----------------------------------------------------------------------
!   Looks after observation "sets" which  are groups of similar observations; 
!   there is one call to the top level observation operator "hop" per set.
!   The set is the basic unit of observations for parallelism and
!   load-balancing.

!   The basic properties of a set (e.g. obstype, timeslot) are intended to be
!   consistent across all members of the set. For satellites, although
!   not conventional data, there is also a single satgrp table "group", 
!   codetype and sensor. But conventional can have multiple codetypes
!   in one set (hence "codetype_sat") and does not have a "group" or "sensor"

!   Author.
!   -------
!   Alan Geer 09-Oct-2015 - Call the old ECSET functions from this object;
!                           private ownership of set-related former global data 
!                           variables and encapsulate a lot of copy-and-paste code

!   Modifications.
!   --------------

!   Niels Bormann    01-Feb-2016 Include zenith angle when available
!   A. Geer          04-Apr-2016 Use type-bound procedures for a tidier object
!   F. Suzat         08-Apr-2018 Report 43t2bf to make canari running
!   P. Lean          23-Mar-2017 Added set boundaries for OOPS Jo-table
!------------------------------------------------------------------------

use parkind1, only : jpim, jprb
use yomhook , only : lhook, dr_hook
use yomancs , only : rmdi
use yomct0   , only : lcanari
use yomcoctp , only : nsatob, nsatem, nlimb, nlidar,ndwlpcd, nallsky, &
  ngthrb,nssmi,ntcwc
use yomsats  , only : satgrp_table, satobgrp_table, chmethod, mxmethod
use yomlimb,   only : y_limbgrp_table
use rttov_const  , only : ninst, inst_name
use yomdimo  , only : nmxset
use dbase_mod, only : dbase

implicit none
private
save

integer(kind=jpim), parameter, public :: len_set_name=45 

type, public :: type_set_info
  integer(kind=jpim) :: id            ! ID number of the set
  integer(kind=jpim) :: lnset         ! number of observations (header entries)
  integer(kind=jpim) :: mxbdy         ! maximum body length (body entries per header)
  integer(kind=jpim) :: sumbdy        ! total number of active body entries in set
  integer(kind=jpim) :: tslot         ! timeslot
  integer(kind=jpim) :: obstype       ! a grouping used for jo table and gom settings
  integer(kind=jpim) :: group         ! index into "satgrp" and "satobgrp" tables
  integer(kind=jpim) :: codetype_sat  ! limited to satellites, used for odb access
  integer(kind=jpim) :: sensor        ! true sensor ID, satellites only (else -1)
  integer(kind=jpim) :: sensor_safe   ! sensor ID range limited to 0:NINST-1 for use with e.g. VarQC arrays
  integer(kind=jpim) :: start_global_row ! index of first row in set in the global observation vector
  integer(kind=jpim) :: end_global_row   ! index of last row in set in the global observation vector
  integer(kind=jpim), pointer :: mapomm(:) ! points to the GOM indices needed to create a GOM_PLUS
  real(kind=jprb), pointer :: zenith(:) ! zenith angle in degrees for SATEMS
end type

type, public :: class_obsop_sets
  private

  integer(kind=jpim) :: ntotal_sets

  type(type_set_info), pointer :: yset_info(:)=>null()
  integer(kind=jpim), pointer :: mmapomm(:,:)=>null()  ! Indexes into the GOM
  real(kind=jprb), pointer :: zenith(:,:) ! zenith angle in degrees for SATEMS

  contains

  procedure :: make_sets
  procedure :: inform
  procedure :: number_of_sets
  procedure :: name

  ! Choice of callable destructor, or rely on "final" to call it for you
  procedure :: destroy 
#if !defined (__GFORTRAN__)
  final :: obsop_sets_final
#endif

end type

<<<<<<< HEAD
!#include "castor.intfb.h"
=======
>>>>>>> mf-CY46T1_bf.02
#include "ecset.intfb.h"

contains

!------------------------------------------------------------------------
<<<<<<< HEAD
subroutine generate_sets(this,ktslotno,kobtot,kofftot)

type(class_obsop_sets), intent(inout) :: this
integer(kind=jpim),intent(in)    :: ktslotno
integer(kind=jpim),intent(in)    :: kobtot 
integer(kind=jpim),intent(in)    :: kofftot 

integer(kind=jpim) :: kset

!    -------------------------------------------------------------------
!*          3. ARRAYS FOR OBSERVATION SETS (YOMOBSET) [NON (TOVS/SCATT)]
!              --------------------------------------

allocate(this%mtypob(nmxset))
allocate(this%mmxbdy(nmxset))
allocate(this%mlnset(nmxset))
allocate(this%mtslset(nmxset))

!if(lcanari)then
!  call castor(this%mtypob,this%mlnset,this%ntotal_sets,this%mmxbdy)
!else
  call ecset(ktslotno,kobtot,kofftot,this%ntotal_sets,& 
    this%mtypob,this%mlnset,this%mmxbdy,this%mtslset,this%mmapomm)
!endif

allocate(this%yset_info(this%ntotal_sets))

do kset=1,this%ntotal_sets 
  associate(info=>this%yset_info(kset))

  info%id    = kset
  info%lnset = this%mlnset(kset)
  info%mxbdy = this%mmxbdy(kset)
  info%tslot = this%mtslset(kset)
  info%obstype = mod(this%mtypob(kset),100)
  info%group = mod(this%mtypob(kset)/100,100)

  if(.not. lcanari .and. &
   & (info%obstype == nsatem .or. info%obstype == nallsky)) then
    info%codetype_sat = satgrp_table(info%group)%codetype
  elseif(info%obstype == nsatob)then
    info%codetype_sat = satobgrp_table(info%group)%codetype
  elseif(info%obstype == nlidar .and. (info%group == 1 ))then ! aeolus dwl
    info%codetype_sat = ndwlpcd  
  elseif(info%obstype == nlimb)then
    info%codetype_sat = y_limbgrp_table(info%group)%codetype  
  else
    info%codetype_sat=-1
  endif

  info%sensor = -1
  if ( any(info%codetype_sat == (/ngthrb,nssmi,ntcwc/)) ) info%sensor=satgrp_table(info%group)%sensor

  info%sensor_safe=1
  if((info%obstype == nsatem .or. info%obstype == nallsky)) &
   & info%sensor_safe=satgrp_table(info%group)%sensor_safe

  info%mapomm=>this%mmapomm(1:info%lnset,kset)

  end associate
enddo

end subroutine generate_sets
=======
subroutine make_sets(this,ydodb,ktslotno,kobtot,kofftot,ldthsafe_replication)
  class(class_obsop_sets), intent(inout) :: this
  class(dbase), intent(inout)      :: ydodb
  integer(kind=jpim),intent(in)    :: ktslotno
  integer(kind=jpim),intent(in)    :: kobtot
  integer(kind=jpim),intent(in)    :: kofftot
  logical,optional,intent(in)      :: ldthsafe_replication ! replicates behaviour of old ecset_thsafe, used in screen.F90

  integer(kind=jpim) :: kset
  integer(kind=jpim), allocatable :: itypob(:),ilnset(:),imxbdy(:),isumbdy(:),itslset(:)
  integer(kind=jpim) :: iglobal

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('make_sets%class_obsop_sets',0,zhook_handle)

  ! Allow the set object to be recycled
  if(associated(this%yset_info)) call this%destroy

  allocate(itypob(nmxset))
  allocate(imxbdy(nmxset))
  allocate(isumbdy(nmxset))
  allocate(ilnset(nmxset))
  allocate(itslset(nmxset))


  call ecset(ydodb,ktslotno,kobtot,kofftot,this%ntotal_sets,& 
      itypob,ilnset,imxbdy,isumbdy,itslset,this%mmapomm,this%zenith,&
      ldthsafe_replication=ldthsafe_replication)


  allocate(this%yset_info(this%ntotal_sets))

  iglobal = 1

  do kset=1,this%ntotal_sets 
    associate(this_info=>this%yset_info(kset))

    this_info%id    = kset
    this_info%lnset = ilnset(kset)
    this_info%mxbdy = imxbdy(kset)
    this_info%sumbdy= isumbdy(kset)
    this_info%tslot = itslset(kset)
    this_info%obstype = mod(itypob(kset),100)
    this_info%group = mod(itypob(kset)/100,100)

    if(.not. lcanari .and. &
    & (this_info%obstype == nsatem .or. this_info%obstype == nallsky)) then
      this_info%codetype_sat = satgrp_table(this_info%group)%codetype
    elseif(this_info%obstype == nsatob)then
      this_info%codetype_sat = satobgrp_table(this_info%group)%codetype
    elseif(this_info%obstype == nlidar .and. (this_info%group == 1 ))then ! aeolus dwl
      this_info%codetype_sat = ndwlpcd  
    elseif(this_info%obstype == nlimb)then
      this_info%codetype_sat = y_limbgrp_table(this_info%group)%codetype  
    else
      this_info%codetype_sat=-1
    endif

    this_info%sensor = -1
    if ( any(this_info%codetype_sat == (/ngthrb,nssmi,ntcwc/)) ) this_info%sensor=satgrp_table(this_info%group)%sensor

    this_info%sensor_safe=1
    if((this_info%obstype == nsatem .or. this_info%obstype == nallsky)) &
    & this_info%sensor_safe=satgrp_table(this_info%group)%sensor_safe

    this_info%start_global_row = iglobal
    this_info%end_global_row   = iglobal + this_info%sumbdy - 1
    iglobal = iglobal + this_info%sumbdy

    this_info%start_global_row = iglobal
    this_info%end_global_row   = iglobal + this_info%sumbdy - 1
    iglobal = iglobal + this_info%sumbdy

    this_info%mapomm=>this%mmapomm(1:this_info%lnset,kset)
    this_info%zenith=>this%zenith(1:this_info%lnset,kset)

    end associate
  enddo

  deallocate(itypob)
  deallocate(imxbdy)
  deallocate(isumbdy)
  deallocate(ilnset)
  deallocate(itslset)

  if (lhook) call dr_hook('make_sets%class_obsop_sets',1,zhook_handle)
end subroutine make_sets
>>>>>>> mf-CY46T1_bf.02

!------------------------------------------------------------------------
function inform(this,kset)
  class(class_obsop_sets), intent(in) :: this
  integer(kind=jpim), intent(in)   :: kset
  type(type_set_info) :: inform

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('info%class_obsop_sets',0,zhook_handle)

  inform = this%yset_info(kset)

  if (lhook) call dr_hook('info%class_obsop_sets',1,zhook_handle)
end function inform

!------------------------------------------------------------------------
pure function number_of_sets(this) 
  class(class_obsop_sets), intent(in) :: this
  integer(kind=jpim) :: number_of_sets

  real(kind=jprb) :: zhook_handle
! if (lhook) call dr_hook('number_of_sets%class_obsop_sets',0,zhook_handle)

  number_of_sets = this%ntotal_sets

! if (lhook) call dr_hook('number_of_sets%class_obsop_sets',1,zhook_handle)
end function number_of_sets

!------------------------------------------------------------------------
! AJGDB much of this is quite radiance or satob specific and probably
! belongs in the satobgrp or satgrp tables. But at least this is progress:
! the same code was previously found in ~7 different places across IFS.  
function name(this,kset,cdbasename) 
  class(class_obsop_sets), intent(in) :: this
  integer(kind=jpim), intent(in) :: kset
  character(len=*), intent(in) :: cdbasename ! Base string for the set name

  character(len=len_set_name) :: name

  character(len=*), parameter :: clformat='(A,A,A,":",I5.5,".",I2.2,".",I3.3,".",I2.2)'
  integer(kind=jpim) :: isensor, icodetype, isatid, imethod
  real(kind=jprb) :: zhook_handle

  associate(this_info=>this%yset_info(kset))

  if (lhook) call dr_hook('name%class_obsop_sets',0,zhook_handle)

  if ((this_info%obstype == nsatem) .or. (this_info%obstype == nallsky)) then

    ! ATOVS
    isensor = satgrp_table(this_info%group)%sensor
    icodetype = satgrp_table(this_info%group)%codetype
    isatid = satgrp_table(this_info%group)%bufrid
    if (isensor >= 0 .and. isensor <= ninst-1) then
      write(name,clformat)&
          & trim(cdbasename),'>OBSGRP=',trim(inst_name(isensor)),isatid,isensor,icodetype,this_info%obstype
    else
      write(name,clformat)&
          & trim(cdbasename),'>OBSGRP=','<UNDEF>',isatid,isensor,icodetype,this_info%obstype
    endif

  elseif (this_info%obstype == nsatob) then 

    ! satob
    imethod = satobgrp_table(this_info%group)%method
    icodetype = satobgrp_table(this_info%group)%codetype
    isatid = satobgrp_table(this_info%group)%bufrid
    if (imethod >= 0 .and. imethod <= mxmethod) then
      write(name,clformat)&
          & trim(cdbasename),'>OBSGRP=',trim(chmethod(imethod)),isatid,imethod,icodetype,this_info%obstype
    else
      write(name,clformat)&
          & trim(cdbasename),'>OBSGRP=','<UNDEF>',isatid,imethod,icodetype,this_info%obstype
    endif

  else 
    ! any other obs.type
    write(name,'(a,a,i2.2)') trim(cdbasename),'>OBSGRP=',this_info%obstype
  endif

  if (lhook) call dr_hook('name%class_obsop_sets',1,zhook_handle)
  end associate
end function name

subroutine destroy(this)
  class(class_obsop_sets), intent(inout) :: this

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('destroy%class_obsop_sets',0,zhook_handle)

  if(associated(this%yset_info)) then
    deallocate(this%yset_info)
    deallocate(this%mmapomm)
  endif
  this%ntotal_sets=0

  if (lhook) call dr_hook('destroy%class_obsop_sets',1,zhook_handle)
end subroutine destroy

!------------------------------------------------------------------------
! Automatically called when an obsop_set object goes out of scope
subroutine obsop_sets_final(this)
  type(class_obsop_sets), intent(inout) :: this

  real(kind=jprb) :: zhook_handle
  if (lhook) call dr_hook('obsop_sets_final%class_obsop_sets',0,zhook_handle)

  call this%destroy

  if (lhook) call dr_hook('obsop_sets_final%class_obsop_sets',1,zhook_handle)
end subroutine obsop_sets_final

end module obsop_sets
