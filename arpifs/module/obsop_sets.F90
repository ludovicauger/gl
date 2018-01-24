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

!   AJGDB it should be clear that this module was intended to provide a true
!   fortran object (a derived type with type-bound procedures). However,
!   SEGVs and memory errors on the Cray forced an old-style module
!   implementation. The best guess is there is currently a problem
!   with the cray compiler. The use of an object would be more than just
!   a syntactic convenience: it would mean that the data parts of the type
!   could be private.

!   Author.
!   -------
!   Alan Geer 09-Oct-2015 - Call the old ECSET functions from this object;
!                           private ownership of set-related former global data 
!                           variables and encapsulate a lot of copy-and-paste code                        

!   Modifications.
!   --------------

!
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

implicit none
public
save

integer(kind=jpim), parameter, public :: len_set_name=45 

type, public :: type_set_info
  integer(kind=jpim) :: id            ! ID number of the set
  integer(kind=jpim) :: lnset         ! number of observations (header entries)
  integer(kind=jpim) :: mxbdy         ! maximum body length (body entries per header)
  integer(kind=jpim) :: tslot         ! timeslot
  integer(kind=jpim) :: obstype       ! a grouping used for jo table and gom settings
  integer(kind=jpim) :: group         ! index into "satgrp" and "satobgrp" tables
  integer(kind=jpim) :: codetype_sat  ! limited to satellites, used for odb access
  integer(kind=jpim) :: sensor        ! true sensor ID, satellites only (else -1)
  integer(kind=jpim) :: sensor_safe   ! sensor ID range limited to 0:NINST-1 for use with e.g. VarQC arrays
  integer(kind=jpim), pointer :: mapomm(:) ! points to the GOM indices needed to create a GOM_PLUS
end type

type, public :: class_obsop_sets

  integer(kind=jpim) :: ntotal_sets

  ! old-style set-info, now only used inside the ecset/castor processing:
  ! (AJGDB could be retired in the fullness of time)
  integer(kind=jpim),pointer :: mtypob(:)=>null()
  integer(kind=jpim),pointer :: mlnset(:)=>null()
  integer(kind=jpim),pointer :: mmxbdy(:)=>null()
  integer(kind=jpim),pointer :: mtslset(:)=>null()

  type(type_set_info), pointer :: yset_info(:)=>null()
  integer(kind=jpim), pointer :: mmapomm(:,:)=>null()  ! Indexes into the GOM

end type

!#include "castor.intfb.h"
#include "ecset.intfb.h"

contains

!------------------------------------------------------------------------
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

!------------------------------------------------------------------------
subroutine get_set_info(this,kset,yd_one_set)

type(class_obsop_sets), intent(in) :: this
integer(kind=jpim), intent(in)   :: kset
type(type_set_info), pointer, intent(out) :: yd_one_set

yd_one_set => this%yset_info(kset)

end subroutine get_set_info

!------------------------------------------------------------------------
function number_of_sets(this) 

type(class_obsop_sets), intent(in) :: this
integer(kind=jpim) :: number_of_sets

number_of_sets = this%ntotal_sets

end function number_of_sets

!------------------------------------------------------------------------
! AJGDB much of this is quite radiance or satob specific and probably
! belongs in the satobgrp or satgrp tables. But at least this is progress:
! the same code was previously found in ~7 different places across IFS.  
function set_name(this,kset,cdbasename) 

type(class_obsop_sets), intent(in) :: this
integer(kind=jpim), intent(in) :: kset
character(len=*), intent(in) :: cdbasename ! Base string for the set name

character(len=len_set_name) :: set_name

character(len=*), parameter :: clformat='(A,A,A,":",I5.5,".",I2.2,".",I3.3,".",I2.2)'
integer(kind=jpim) :: isensor, icodetype, isatid, imethod

associate(info=>this%yset_info(kset))

IF ((info%obstype == nsatem) .OR. (info%obstype == nallsky)) THEN 

  ! ATOVS
  isensor = satgrp_table(info%group)%sensor
  icodetype = satgrp_table(info%group)%codetype
  isatid = satgrp_table(info%group)%bufrid
  if (isensor >= 0 .and. isensor <= ninst-1) then
    write(set_name,clformat)&
        & trim(cdbasename),'>OBSGRP=',trim(inst_name(isensor)),isatid,isensor,icodetype,info%obstype
  else
    write(set_name,clformat)&
        & trim(cdbasename),'>OBSGRP=','<UNDEF>',isatid,isensor,icodetype,info%obstype
  endif

elseif (info%obstype == nsatob) then 

  ! satob
  imethod = satobgrp_table(info%group)%method
  icodetype = satobgrp_table(info%group)%codetype
  isatid = satobgrp_table(info%group)%bufrid
  if (imethod >= 0 .and. imethod <= mxmethod) then
    write(set_name,clformat)&
        & trim(cdbasename),'>OBSGRP=',trim(chmethod(imethod)),isatid,imethod,icodetype,info%obstype
  else
    write(set_name,clformat)&
        & trim(cdbasename),'>OBSGRP=','<UNDEF>',isatid,imethod,icodetype,info%obstype
  endif

else 
  ! any other obs.type
  write(set_name,'(a,a,i2.2)') trim(cdbasename),'>OBSGRP=',info%obstype
endif

end associate
end function set_name

!------------------------------------------------------------------------
! Automatically called when an obsop_set object goes out of scope
subroutine obsop_sets_final(this)

type(class_obsop_sets), intent(inout) :: this

if(associated(this%yset_info)) then
  deallocate(this%yset_info)
  deallocate(this%mmapomm)
  deallocate(this%mtypob)
  deallocate(this%mmxbdy)
  deallocate(this%mlnset)
  deallocate(this%mtslset)
endif
this%ntotal_sets=0

end subroutine obsop_sets_final

end module obsop_sets
