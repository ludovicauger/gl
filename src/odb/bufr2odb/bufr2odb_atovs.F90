subroutine bufr2odb_atovs(h,message_number,thinning,kerr,lallsky)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_atovs*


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

!  21-Sep-2010  Alan Geer     Allow creation of ECMA.amsua_allsky
!  12-Jan-2012  Alan Geer     New obstype for all-sky
!---------------------------------------------------------------------------

USE odb_module
USE bufr_module
USE init_module
USE varindex_module
USE getval_module

use yomcoctp, only : nssmi, nallsky

implicit none


!-- ODB variable

character(len=10) :: dbase = 'ECMA'
INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: sat(:,:)
REAL(KIND=JPRB), allocatable :: rad(:,:)
REAL(KIND=JPRB), allocatable :: rad_body(:,:)


INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_rad, ncols_rad
INTEGER(KIND=JPIM) :: nrows_radbody, ncols_radbody
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat


!   Local variable


REAL(KIND=JPRB), parameter         :: eps=1.0E-6_JPRB
INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy,iz
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst
INTEGER(KIND=JPIM)                 :: ik
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw
INTEGER(KIND=JPIM)                 :: iret
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime
INTEGER(KIND=JPIM)                 :: iqcv, iqc
INTEGER(KIND=JPIM)                 :: izz, last, f_start, f_inc
CHARACTER(LEN=4)                   :: c_up_no

INTEGER(KIND=JPIM)                 :: ikk
INTEGER(KIND=JPIM)                 :: ikel
INTEGER(KIND=JPIM)                 :: iikel
INTEGER(KIND=JPIM)                 :: ijj
INTEGER(KIND=JPIM)                 :: ij
INTEGER(KIND=JPIM)                 :: ksec33
INTEGER(KIND=JPIM)                 :: kdlen, kk
INTEGER(KIND=JPIM)                 :: kout, igroupid, isatid, &
                                    & ibufrtype,isubtype,iobstype,icodetype,&
                                    & isensor,ireportype,isatinst

REAL(KIND=JPRB), dimension(:), allocatable  :: values1


INTEGER(KIND=JPIM)                                :: i_001007, i_001033, i_001034
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_007001, i_005040, i_005041, i_005043, i_005021
INTEGER(KIND=JPIM)                                :: i_007025, i_005022, i_002048
INTEGER(KIND=JPIM)                                :: i_002150, i_025076, i_025077, i_025078
INTEGER(KIND=JPIM)                                :: i_033032, i_012063, i_014045
INTEGER(KIND=JPIM)                                :: i_007024

!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: i_operator
INTEGER(KIND=JPIM)                 :: f_001032, f_012062

! used for departures

INTEGER(KIND=JPIM)                 :: i_033211h, i_033210h, i_008024h, i_008023h
INTEGER(KIND=JPIM)                 :: f_obs_fg
INTEGER(KIND=JPIM)                 :: f_obs_an

! Used in errstat table

INTEGER(KIND=JPIM)                 :: f_final_obs_error, f_obs_error
INTEGER(KIND=JPIM)                 :: f_repres_error, f_pers_error, f_fg_error

! Used in summary quality control

INTEGER(KIND=JPIM)                 :: f_033220 ! report event1
INTEGER(KIND=JPIM)                 :: f_033232 ! report blacklist event
INTEGER(KIND=JPIM)                 :: f_033227 ! analysis satem/atovs event2
INTEGER(KIND=JPIM)                 :: f_033233 ! analysis report status

! Used in quality control

INTEGER(KIND=JPIM)                 :: f_033209 ! variational analysis final flag
INTEGER(KIND=JPIM)                 :: f_033208 ! variational analysis first guess check flag
INTEGER(KIND=JPIM)                 :: f_033207 ! variational analysis departure flag
INTEGER(KIND=JPIM)                 :: f_033206 ! variational analysis qc flag
INTEGER(KIND=JPIM)                 :: f_033205 ! variational analysis blacklist flag
INTEGER(KIND=JPIM)                 :: f_033236 ! variational analysis datum event1
INTEGER(KIND=JPIM)                 :: f_033249 ! datum blacklist events
INTEGER(KIND=JPIM)                 :: f_033245 ! variational analysis satem/atovs datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h

!----------------------------------------------------------------------------------------------


INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 7)                 :: B_index
INTEGER(KIND=JPIM), dimension( 7)                 :: B_list=(/002150, 025076, 025077, 025078, 033032, &
 & 012063, 014045 /) 



INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, rad_offset, radbody_offset, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: number_of_body_entries
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: thinning
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
LOGICAL                         , intent(in)       :: lallsky

REAL(KIND=JPRB)                                    :: ZHOOK_HANDLE

LOGICAL                                            :: Lwrong_report, Lunknown_reportype

! External function

REAL(KIND=JPRB) :: DATASTREAM

!--------------------------------------------------------------------------------------



IF (LHOOK) CALL DR_HOOK('BUFR2ODB_ATOVS',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

iobs=0
jobs=0
ibufr=0

Lwrong_report = .false.   ! We assume all reports are correct
Lunknown_reportype=.false.


ibufrtype = nvind
isubtype = nvind
iobstype = nvind
icodetype = nvind
isensor = nvind
isatinst = nvind
isatid = nvind


ierr=0
ksec1(7)=0
iword=kbufl/nbytpw+1
call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,ierr)
if(ierr /= 0) then
  print*,'bus012 : ierr=',ierr
  call bexit(2)
ENDIF

! Set partial expansion


kreq(1)=2
kreq(2)=0

krql=0
call busrq(kreq,krql,krq,rqv,ierr)
if(ierr /= 0) then
  print*,'busrq : ierr=',ierr
  call bexit(2)
ENDIF


kel=kelem
if(ksup(6) > 1) then
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
ENDIF

ierr=0
call bufrex(iword,kbuff,ksup,ksec0 ,ksec1,ksec2 ,ksec3 , &
 & ksec4,kel,cnames,cunits,kvals,values,cvals,ierr) 

if(ierr /= 0)  then
  print*,'bufrex : error=',ierr
  call bexit(2)
ENDIF

if(ksec3(3) == 0) then
  print*,'zero subsets'
  call bexit(2)
ENDIF

call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

!   If thinning required repack bufr data

if( thinning > 1 ) then

  ierr=0
  call buukey(ksec1,ksec2,key,ksup,ierr)
  if(ierr /= 0) then
    call bexit(2)
  ENDIF

  if(.not.allocated(values1)) allocate(values1(kvals))

  ii=0
  do i=1,ksup(6),thinning
    ii=ii+1
    ikel=(i-1)*kel
    iikel=(ii-1)*kel
    do j=1,ksup(5)
      ij=j+ikel
      ijj=j+iikel
      values1(ijj)=values(ij)      
    ENDDO
  ENDDO

  kk=0
  do  k=1,ksup(5)
    if(ktdexp(k) == 31001 .or. ktdexp(k) == 31002 .or. ktdexp(k) == 31000) then
      kk=kk+1
      kdata(kk)=my_nint(values1(k))
    ENDIF
  ENDDO

  kdlen=2
  if(kk /= 0) kdlen=kk

  ksec33=ksec3(3)
  ksec3(3)=ii
  ksup(6)=ii
       
  ierr=0
  call bucrekey(ktdexp,ksup,ksec1,key,values1,cvals,ierr)
  if(ierr /= 0) then
    print*,'bucrekey error ' ,ierr
    call bexit(2)
  ENDIF

  call bupkey(key,ksec1,ksec2,ierr)
  if(ierr /= 0) call bexit(2)

  ierr=0
  kbufl=iword*nbytpw
  call bufren(ksec0,ksec1,ksec2,ksec3,ksec4, &
   & ktdlen,ktdlst,kdlen,kdata,kel,kvals, &
   & values1,cvals,kbufl,kbuff,ierr) 
  if(ierr > 0 ) then
    print*,'bufren error ', ierr
    call bexit(2)
  ENDIF

  iword=kbufl
  ksec3(3)=ksec33 
  ksup (6)=ksec33

ENDIF

!   Set number of variables
!   -----------------------
  
number_of_variables=1

!   Print section zero of bufr message.
!    -----------------------------------

!   call buprs0(ksec0)

!   Print section one of bufr message.
!   -----------------------------------

!   call buprs1(ksec1)


!   Print section two of bufr message.
!   -----------------------------------

!   ecmwf section 2 contains rdb key.
!              so unpack key

!   call buukey(ksec1,ksec2,key,ksup,ierr)

!   print key

!   call buprs2(ksup ,key)

!   call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,kel,cnames)


!   ist=1
!   iend=1


!   do  ik=ist,iend

!   call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
!              kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)

!   call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)

!   end do


!-- Get no. of columns in hdr and body table
!   Note: @LINK contains actually two columns: offset & length

rc = ODB_getsize(h, '@hdr', nrows_hdr, ncols_hdr,poolno=pool_number)
!   write(0,*) 'No. of columns in "hdr"-table : ',ncols_hdr
!   write(0,*) 'No. of rows    in "hdr"-table : ',nrows_hdr

rc = ODB_getsize(h, '@errstat', nrows_errstat, ncols_errstat,poolno=pool_number)
!   write(0,*) 'No. of columns in "errstat"-table: ',ncols_errstat
!   write(0,*) 'No. of rows    in "errstat"-table: ',nrows_errstat

rc = ODB_getsize(h, '@body', nrows_body, ncols_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "body"-table: ',ncols_body
!   write(0,*) 'No. of rows    in "body"-table: ',nrows_body

rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat

rc = ODB_getsize(h, '@radiance', nrows_rad, ncols_rad,poolno=pool_number)
!   write(0,*) 'No. of columns in "radiance"-table: ',ncols_rad
!   write(0,*) 'No. of rows    in "radiance"-table: ',nrows_rad

rc = ODB_getsize(h, '@radiance_body', nrows_radbody, ncols_radbody,poolno=pool_number)
!   write(0,*) 'No. of columns in "radiance_body"-table: ',ncols_radbody
!   write(0,*) 'No. of rows    in "radiance_body"-table: ',nrows_radbody

body_offset=nrows_body
radbody_offset=nrows_radbody
sequence_number=nrows_hdr
sat_offset=nrows_sat
rad_offset=nrows_rad
errstat_offset=nrows_errstat

      
select case ( my_nint(values(8)))
case( 0 )
  number_of_levels=20
case( 1 )
  number_of_levels=4
case( 2 )
  number_of_levels=3
case( 3 )
  number_of_levels=15
case( 4, 11 )
  number_of_levels=5
case( 5 )
  number_of_levels=5
case( 6 )
  number_of_levels=7
case( 7, 8)   ! vtpr1 and vtpr2
  number_of_levels=8
case default
  print*,'Unexpected satellite sensor', my_nint(values(8))
  call bexit(2)

end select

if (lallsky) then
  ! All-sky performance saving - ignore all but 6 AMSU-A channels
  number_of_body_entries = 8
else
  number_of_body_entries = number_of_levels
endif

!-- Create poolno=pool_number

!-- hdr

if(ksec3(3) < thinning ) then
  number_of_subsets=1
else
  number_of_subsets=ksec3(3)/thinning
  if(ksec3(3)-number_of_subsets*thinning > 0) number_of_subsets=number_of_subsets+1
ENDIF


nrows_hdr =number_of_subsets   ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr)) allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=number_of_variables*number_of_body_entries*number_of_subsets ! redefine nrows_body to numbers
!                                                                       of variables * number of levels

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0


nrows_errstat=number_of_variables*number_of_body_entries*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=-nvind

nrows_sat=number_of_subsets 
if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

nrows_rad=number_of_subsets 
if(.not. allocated(rad))  allocate(rad(nrows_rad, 0:ncols_rad))
rad=0

nrows_radbody=number_of_variables*number_of_levels*number_of_subsets ! redefine nrows_body to numbers
!                                                                       of variables * number of levels
if(.not. allocated(rad_body))  allocate(rad_body(nrows_radbody, 0:ncols_radbody))
rad_body=-nvind

!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------


ierr=0
do i=1,ksec3(3),thinning   !  1 to number of subsets, step

  call bubox(i,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
   & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
  if(ierr /= 0) then
    print*,'bubox error'
    call bexit(2)
  ENDIF

  iobs=iobs+1
  sequence_number=sequence_number+1


!     Fill in hdr

    !--  Fill in body

  if( i == 1 ) then

    i_001007=0
    i_001033=0
    i_001034=0
    i_002048=0
    i_005040=0
    i_005041=0
    i_005043=0
    i_004001=0
    i_004002=0
    i_004003=0
    i_004004=0
    i_004005=0
    i_004006=0
    i_005001=0
    i_006001=0
    i_005002=0
    i_006002=0
    i_007001=0
    i_007024=0
    i_005021=0
    i_007025=0
    i_005022=0
    i_002150=0
    i_025076=0
    i_025077=0
    i_025078=0
    i_033032=0
    i_012063=0
    i_014045=0

    f_001032=0
    f_012062=0
    i_008024h=0
    i_008023h=0
    i_033210h=0
    i_033211h=0

    f_obs_fg=0
    f_obs_an=0

    f_final_obs_error=0
    f_obs_error=0
    f_repres_error=0
    f_pers_error=0
    f_fg_error=0

    f_033220=0
    f_033232=0
    f_033227=0
    f_033233=0

    f_033209=0
    f_033208=0
    f_033207=0
    f_033206=0
    f_033205=0
    f_033236=0
    f_033249=0
    f_033245=0
    f_033234=0
    f_033250=0
    f_033251=0
    f_001032h=0

    do ix=1,kbox
      if(kboxr(ix) ==001032) then
         ik=ix
         exit
      end if
    ENDDO

    last=kbox

    do ix=1,last !kbox 
      if(kboxr(ix) == 001007) i_001007=ix
      if(kboxr(ix) == 001033) i_001033=ix
      if(kboxr(ix) == 001034) i_001034=ix
      if(kboxr(ix) == 002048) i_002048=ix
      if(kboxr(ix) == 005040) i_005040=ix
      if(kboxr(ix) == 005041) i_005041=ix
      if(kboxr(ix) == 005043) i_005043=ix
      if(kboxr(ix) == 004001) i_004001=ix
      if(kboxr(ix) == 004002) i_004002=ix
      if(kboxr(ix) == 004003) i_004003=ix
      if(kboxr(ix) == 004004) i_004004=ix
      if(kboxr(ix) == 004005) i_004005=ix
      if(kboxr(ix) == 004006) i_004006=ix
      if(kboxr(ix) == 005001) i_005001=ix
      if(kboxr(ix) == 006001) i_006001=ix
      if(kboxr(ix) == 005002) i_005002=ix
      if(kboxr(ix) == 006002) i_006002=ix
      if(kboxr(ix) == 007024) i_007024=ix
      if(kboxr(ix) == 005021) i_005021=ix
      if(kboxr(ix) == 007025) i_007025=ix
      if(kboxr(ix) == 005022) i_005022=ix

!          verical coordinates

      if(kboxr(ix) == 007001) i_007001=ix         ! Station height
    ENDDO

  ENDIF

  if(i_001007 /= 0) then
    ibst=my_nint(vals(i_001007))
    write(csgn(i),'(i8)') ibst
  ENDIF

  if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
    idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
  else
    print*,'Date not complete subtype=', ksec1(7)
    Lwrong_report=.true.
  ENDIF

  if(i_004004 /= 0 .and. i_004005 /= 0 .and. i_004006 /= 0) then
    if(vals(i_004006) > 59.0) then
       itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100+59
    else
       itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100+my_nint(vals(i_004006))
    end if
  else
    print*,'Time not complete subtype=', ksec1(7)
    Lwrong_report=.true.

  ENDIF


!     qc latitude

  if(i_005001 /= 0 ) then
    br=i_005001
  elseif(i_005002 /= 0 ) then
    br=i_005002
  else
    print*,'Latitude/Longitude is missing subtype=', ksec1(7)
    Lwrong_report=.true.

  ENDIF
  ival=0
  irval=0
  skip=27
  width=2
  call sbyte(irval,ival,skip,width)

!     qc longitude

  if(i_006001 /= 0 ) then
    br=i_006001
  elseif(i_006002 /= 0 ) then
    br=i_006002
  else
    print*,'Latitude/Longitude is missing subtype=', ksec1(7)
    Lwrong_report=.true.

  ENDIF

  ival=0
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)



  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  if( lallsky ) then ! AMSU-A all-sky
    hdr(iobs,i_distribtype) = 2           ! distribtype@hdr set to 2 to call grid_nearest but not redistribte on model grid
  else
    hdr(iobs,i_distribtype) = 0   
  endif
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
  if(i_005001 /= 0 .and. i_006001 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005001)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006001)        ! longitude
  elseif(i_005002 /= 0 .and. i_006002 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005002)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006002)        ! longitude
  else
    print*,'Latitude/Longitude not found subtype=', ksec1(7)
    Lwrong_report=.true.
  ENDIF
  hdr(iobs,i_stalt) = vals(i_007001)    ! station height
  hdr(iobs,i_numlev)  = number_of_body_entries ! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  if(abs(vals(i_002048)-rvind) < eps ) then
    hdr(iobs,i_sensor)=nvind
  else
    if(my_nint(vals(i_002048)) == 11) then
      hdr(iobs,i_sensor)= 15                ! MHS RTTOV ID
    else
      hdr(iobs,i_sensor)= my_nint(vals(i_002048))
    ENDIF
  ENDIF
  if(abs(vals(i_002048)-rvind) < eps ) then
    isatinst = nvind
  else
    if(my_nint(vals(i_002048)) == 0) then
       isatinst=606
    endif
    if(my_nint(vals(i_002048)) == 1) then
       isatinst=623
    endif
    if(my_nint(vals(i_002048)) == 2) then
       isatinst=627
    endif
    if(my_nint(vals(i_002048)) == 3) then
       isatinst=570
    endif
    if(my_nint(vals(i_002048)) == 4) then
       isatinst=574
    endif
    if(my_nint(vals(i_002048)) == 5) then
       isatinst=593
    endif
    if(my_nint(vals(i_002048)) == 6) then
       isatinst=905
    endif
    if(my_nint(vals(i_002048)) == 7) then
       isatinst=990
    endif
    if(my_nint(vals(i_002048)) == 8) then
       isatinst=991
    endif
    if(my_nint(vals(i_002048)) == 11) then
       isatinst=203
    endif
    
  ENDIF

  select case( my_nint(vals(i_002048)))
  case ( 0 )
!           hirs channels 20 channels
    start=38
  case ( 1 )
!           MSU channel 4 channels
    start=38
  case ( 2 )
!           SSU channel 3 channels
    start=38
  case ( 3 )
!           AMSU-A 15 channels
    start=38
  case ( 4, 11 )
!           AMSU-B/MHS  5 channels
    start=38
  case ( 5 )
!           AVHRR   5 channels
    start=38
  case ( 6 )
!           SSMI/BT 7 channels
    start=38
  case ( 7, 8 )
!           vtpr channel 8 channels
    start=38
  case default
    print*,'Unexpected sensor type subtype=', ksec1(7)
    Lwrong_report=.true.
  end select

!     Loop through all levels
!     ------------------------

  entry_number=0

  do k=1,number_of_levels

    select case( my_nint(vals(i_002048)))
    case ( 0:8, 11 )    ! changed 0:6 to 0:8 to process vtpr data
      inc=5
      start=start+6

    case default

    end select


    B_index = 0

    do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 002150 ) i_002150=B_index(ix)
          if(B_list(ix) == 025076 ) i_025076=B_index(ix)
          if(B_list(ix) == 025077 ) i_025077=B_index(ix)
          if(B_list(ix) == 025078 ) i_025078=B_index(ix)
          if(B_list(ix) == 033032 ) i_033032=B_index(ix)
          if(B_list(ix) == 012063 ) i_012063=B_index(ix)
          if(B_list(ix) == 014045 ) i_014045=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 012063)

!          Brightness temperature
!          ----------------------

        entry_number=entry_number+1

        br=i_012063
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)

        ! All-sky performance saving - ignore all but 8 AMSU-A channels
        if(lallsky .and. (k>7) .and. (k/=15)) cycle 

        jobs=jobs+1

        val= g_rawbt
        body(jobs,j_varno)  = val
        if(i_002150  /= 0) then
          body(jobs,j_vertco_type) = g_tovs_cha
        else
          print*,'There is no pressure vertical coordinate subtype=', ksec1(7)
          Lwrong_report=.true.
        ENDIF

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if( my_nint(vals(i_002048)) == 3) then ! AMSU-A 
          body(jobs,j_press)=k
        else
         if(i_002150 /= 0) then
           if(abs(vals(i_002150)-rvind)/rvind < eps) then
              body(jobs,j_press)=k
           else
              body(jobs,j_press)=vals(i_002150)
           end if
         endif
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_012063)
           

      case( 014045 )

!          Channel radiance
!          ----------------

        jobs=jobs+1
        entry_number=entry_number+1

!          val= g_rawra
        val= g_rawbt
        body(jobs,j_varno)  = val
        if(i_002150  /= 0) then
          body(jobs,j_vertco_type) = g_tovs_cha
        else
          print*,'There is no pressure vertical coordinate subtype=', ksec1(7)
          Lwrong_report=.true.
        ENDIF

        br=i_014045
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_002150 /= 0) then
          if(abs(vals(i_002150)-rvind)/rvind < eps) then
             body(jobs,j_press)=k
          else
           body(jobs,j_press)=vals(i_002150)
          end if
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_014045)

      case default


      end select

    ENDDO   ! 1 to number of variables

  ENDDO   ! 1 to number of levels

!     Update body length

  if(i == 1) then
    body_offset=body_offset
    sat_offset=sat_offset
    errstat_offset=errstat_offset

    length=number_of_variables*number_of_body_entries

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  else
    length=number_of_variables*number_of_body_entries
    body_offset=body_offset+length
    sat_offset=sat_offset+1
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  ENDIF


  sat(iobs,k_satinst         ) = isatinst
  sat(iobs,k_satid           ) = ibst
  sat(iobs,k_gen_centre      ) = vals(i_001033)
  sat(iobs,k_gen_subcentre   ) = vals(i_001034)
  sat(iobs,k_datastream      ) = datastream(hdr(iobs,i_bufrtype),&
   &   hdr(iobs,i_subtype),sat(iobs,k_gen_centre),sat(iobs,k_gen_subcentre),&
   &   sat(iobs,k_satid))

  if(i == 1 ) then
    length=number_of_variables*number_of_body_entries
    rad_offset=rad_offset 
    radbody_offset=radbody_offset
    sat(iobs,k_rad             ) = rad_offset
    sat(iobs,k_rad+1           ) = 1
    rad(iobs, idx_rad%r_rad_body)   = radbody_offset
    rad(iobs, idx_rad%r_rad_body+1) = length
  else
    length=number_of_variables*number_of_body_entries
    rad_offset=rad_offset+1
    radbody_offset=radbody_offset+length
    sat(iobs,k_rad           ) = rad_offset
    sat(iobs,k_rad+1         ) = 1
    rad(iobs, idx_rad%r_rad_body)  = radbody_offset
    rad(iobs, idx_rad%r_rad_body+1)= length
  ENDIF
  if(abs(vals(i_007024)-rvind) < eps ) then
    sat(iobs,k_zenith)           =-nvind
  else
    sat(iobs,k_zenith)           =vals(i_007024)
  endif
  if(abs(vals(i_005021)-rvind) < eps ) then
    sat(iobs,k_azimuth)  =-nvind
  else
    sat(iobs,k_azimuth)  =vals(i_005021)
  endif
  if(abs(vals(i_007025)-rvind) < eps ) then
    CALL cODB_solar_zenith(hdr(iobs,i_date), hdr(iobs,i_time), &
      & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_zenith))
  else
    sat(iobs,k_solar_zenith)     =vals(i_007025)
  endif
  if(abs(vals(i_005022)-rvind) < eps ) then
    CALL cODB_solar_azimuth(hdr(iobs,i_date), hdr(iobs,i_time), &
     & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_azimuth))
  else
    sat(iobs,k_solar_azimuth)    =vals(i_005022)
  endif

!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     call buf2cmat_new(kout,ibufrtype, isubtype, iobstype, icodetype) 
     if (lallsky) then
       icodetype = nssmi ! AMSU-A all-sky AJGDB
       iobstype  = nallsky ! AJGDB this hack needs to be removed when 
                           ! Anne makes a better buf2cmat_new 
     endif
     isensor = hdr(iobs, i_sensor)
     isatid = sat(iobs, k_satid)
!*AF set other MARS keys
     ireportype = -nvind
     igroupid = -nvind
     call map_reportype(igroupid, isatid, &
                      & ibufrtype,isubtype,iobstype,icodetype,isensor,ireportype,isatinst)
     hdr(iobs,i_obstype) = iobstype
     hdr(iobs,i_codetype) = icodetype
     hdr(iobs,i_reportype) = ireportype
     hdr(iobs,i_groupid) = igroupid
     sat(iobs,k_satinst) = isatinst
     if (ireportype == -nvind) then

     if (.not. Lunknown_reportype) then
       open(unit=88, form='formatted', file='unknown_reportype',status='unknown', position='append')
     endif
     write(88,*) '***********************************************************'
     write(88,*) '*                                                         *'
     write(88,*) '*         ERROR! Your reportype is unknown!               *'
     write(88,*) '*         Bufrtype  = ', ibufrtype
     write(88,*) '*         Subtype   = ', isubtype
     write(88,*) '*         Obstype   = ', iobstype
     write(88,*) '*         Codetype  = ', icodetype
     write(88,*) '*         Sensor    = ', isensor
     write(88,*) '*         Satellite instrument = ', isatinst
     write(88,*) '*         Satellite identifier = ', isatid
     write(88,*) '*         YOUR DATA CANNOT BE USED IN IFS                 *'
     write(88,*) '*         To fix your problem:                            *'
     write(88,*) '*          - Remove this data from your bufr file         *'
     write(88,*) '*          - Add a new reportype in the ODB governance    *'
     write(88,*) '*            database                                     *'
     write(88,*) '*                                                         *'
     write(88,*) '*         PLEASE CONTACT THE ODB GOVERNANCE GROUP         *'
     write(88,*) '*                                                         *'
     write(88,*) '***********************************************************'
     Lunknown_reportype=.TRUE.
   endif

!*AF Set isatinst from the list of reportype as this is correct
     if(my_nint(vals(i_002048)) == 0) then
       sat(iobs,k_satinst         ) = isatinst
     endif
!*AF END 

  rad(iobs, idx_rad%r_scanline)          =vals(i_005041)
  rad(iobs, idx_rad%r_scanpos)           =vals(i_005043)
  rad(iobs, idx_rad%r_orbit)             =vals(i_005040)
  rad(iobs, idx_rad%r_typesurf)          =nvind

ENDDO   ! 1 to number of subsets


!   Write data into ODB
!   -------------------

if( iobs /=0 ) then

  where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
    hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
  ENDWHERE

  do i=1, nrows_hdr
    if (hdr(i, i_lat) < -90.0 .or. hdr(i, i_lat) > 90.0) then
      Lwrong_report=.true.
      write(0,*) 'WARNING ***: some latitudes are incorrect - iobs = ', i
    endif
    if (hdr(i, i_lon) < -180.0 .or. hdr(i, i_lon) > 180.0) then
      Lwrong_report=.true.
      write(0,*) 'WARNING ***: some longitudes are incorrect - iobs = ', i
    endif
  enddo

  if (Lwrong_report) then
    write(0,*) ' WARNING ********** Wrong report found in BUFR file: data will not be written to ODB!!! '
    deallocate(hdr)
    deallocate(body)
    deallocate(errstat)
    deallocate(sat)
    deallocate(rad)
    deallocate(rad_body)
  else

    rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
    deallocate(hdr)

    where (body(1:nrows_body,1:ncols_body) == rvind)
      body(1:nrows_body,1:ncols_body)=-nvind
    ENDWHERE

    rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
    deallocate(body)

    where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
      errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
    ENDWHERE

    rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
    deallocate(errstat)

    where( sat(1:nrows_sat,1:ncols_sat) == rvind)
      sat(1:nrows_sat,1:ncols_sat)=-nvind
    ENDWHERE

    rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
    deallocate(sat)

    where( rad(1:nrows_rad,1:ncols_rad) == rvind)
      rad(1:nrows_rad,1:ncols_rad)=-nvind
    ENDWHERE

    rc = ODB_put(h, '@radiance', rad, nrows_rad, poolno=pool_number)
    deallocate(rad)

    where( rad_body(1:nrows_radbody,1:ncols_radbody) == rvind)
      rad_body(1:nrows_radbody,1:ncols_radbody)=-nvind
    ENDWHERE

    rc = ODB_put(h, '@radiance_body', rad_body, nrows_radbody, poolno=pool_number)
    deallocate(rad_body)

  endif
else
  deallocate(hdr)
  deallocate(body)
  deallocate(errstat)
  deallocate(sat)
  deallocate(rad)
  deallocate(rad_body)
ENDIF

if(allocated(csgn)) deallocate(csgn)
if(allocated(values1)) deallocate(values1)

if (Lunknown_reportype) close(88)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_ATOVS',1,ZHOOK_HANDLE)

end subroutine bufr2odb_atovs
