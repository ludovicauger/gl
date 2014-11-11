subroutine bufr2odb_ascat(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_ascat*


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

!          M. Dragosavac    *ECMWF*      15/10/2006


!     Modifications.
!     --------------
!         10-09-2007 - K. Scipal   - read in ASCAT soil moisture & flags
!         24-02-2009 - H. Hersbach - add sat@gen_centre, sat@gen_subcentre
!---------------------------------------------------------------------------

USE odb_module
USE bufr_module
USE init_module
USE varindex_module
USE getval_module

implicit none


!-- ODB variable

character(len=10) :: dbase = 'ECMA'
INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: sat(:,:)
REAL(KIND=JPRB), allocatable :: scatt(:,:)
REAL(KIND=JPRB), allocatable :: scatt_body(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_scatt, ncols_scatt
INTEGER(KIND=JPIM) :: nrows_scatt_body, ncols_scatt_body
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat


!   Local variable


REAL(KIND=JPRB), parameter         :: eps=1.0E-6_JPRB
INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy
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
INTEGER(KIND=JPIM)                 :: izz, iz, last, f_start, f_inc
CHARACTER(LEN=4)                   :: c_up_no
INTEGER(KIND=JPIM)                 :: ikk
INTEGER(KIND=JPIM)                 :: ikel
INTEGER(KIND=JPIM)                 :: iikel
INTEGER(KIND=JPIM)                 :: ijj
INTEGER(KIND=JPIM)                 :: ij
INTEGER(KIND=JPIM)                 :: ksec33
INTEGER(KIND=JPIM)                 :: kdlen, kk
integer(kind=JPIM)                 :: kout, igroupid, isatid, &
                                    & ibufrtype,isubtype,iobstype,icodetype,&
                                    & isensor,ireportype,isatinst

REAL(KIND=JPRB), dimension(:), allocatable  :: values1

INTEGER(KIND=JPIM)                 :: jobsdd,jobsff,jobsu,jobsv


INTEGER(KIND=JPIM)                                :: i_001007, i_002019, i_001033, i_001034
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_006034
!  3 Beams 
INTEGER(KIND=JPIM)                                :: i_008085, i_002111, i_002134
INTEGER(KIND=JPIM)                                :: i_021062, i_021063, i_021158, i_021159, i_021166
! Soil moisture
INTEGER(KIND=JPIM)                                :: i_040001, i_040002, i_040005, i_040006    
INTEGER(KIND=JPIM)                                :: i_040009, i_040010
!
! Model wind                                     
INTEGER(KIND=JPIM)                                :: i_011081, i_011082
!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: i_operator
INTEGER(KIND=JPIM)                 :: f_001032
INTEGER(KIND=JPIM)                 :: f_011192, f_011193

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
INTEGER(KIND=JPIM)                 :: f_033229 ! analysis scat event2
INTEGER(KIND=JPIM)                 :: f_033233 ! analysis report status

! Used in quality control

INTEGER(KIND=JPIM)                 :: f_033209 ! variational analysis final flag
INTEGER(KIND=JPIM)                 :: f_033208 ! variational analysis first guess check flag
INTEGER(KIND=JPIM)                 :: f_033207 ! variational analysis departure flag
INTEGER(KIND=JPIM)                 :: f_033206 ! variational analysis qc flag
INTEGER(KIND=JPIM)                 :: f_033205 ! variational analysis blacklist flag
INTEGER(KIND=JPIM)                 :: f_033236 ! variational analysis datum event1
INTEGER(KIND=JPIM)                 :: f_033249 ! datum blacklist events
INTEGER(KIND=JPIM)                 :: f_033247 ! variational analysis scat datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h


!----------------------------------------------------------------------------------------------


INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables
INTEGER(KIND=JPIM)                                :: number_of_windvectors

INTEGER(KIND=JPIM), dimension(16)                 :: B_index
INTEGER(KIND=JPIM), dimension(16)                 :: B_list=(/008085,002111,002134,021062,021063,021158,021159,021166, &
                                                              040001,040002,040005,040006,011081, 011082, &
                                                              040009,040010/)


INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, length, errstat_offset
INTEGER(KIND=JPIM)                                :: sat_offset, scatt_offset, scatt_body_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc
INTEGER(KIND=JPIM)                                :: number_of_levels_1

character(len=256), dimension(:), allocatable     :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr

REAL(KIND=JPRB)                                   :: ZHOOK_HANDLE

LOGICAL                                           :: Lwrong_report, Lunknown_reportype

! External function

REAL(KIND=JPRB) :: DATASTREAM

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_ASCAT',0,ZHOOK_HANDLE)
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

!   Set number of variables for temp and pilot
!   ------------------------------------------
   
if(ksec1(7) == 139 ) then
  number_of_variables=1
  number_of_windvectors=2
ENDIF


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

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

call buukey(ksec1,ksec2,key,ksup,ierr)

!   print key

!   call buprs2(ksup ,key)

!   call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,kel,cnames)


ist=1
iend=1


!   do  ik=ist,iend

!   call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
!              kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)

!   call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)

!   enddo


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

rc = ODB_getsize(h, '@scatt', nrows_scatt, ncols_scatt,poolno=pool_number)
!   write(0,*) 'No. of columns in "scatt"-table: ',ncols_scatt
!   write(0,*) 'No. of rows    in "scatt"-table: ',nrows_scatt

rc = ODB_getsize(h, '@scatt_body', nrows_scatt_body, ncols_scatt_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "scatt_body"-table: ',ncols_scatt_body
!   write(0,*) 'No. of rows    in "scatt_body"-table: ',nrows_scatt_body


body_offset=nrows_body
sequence_number=nrows_hdr
sat_offset=nrows_sat
scatt_offset=nrows_scatt
scatt_body_offset=nrows_scatt_body
errstat_offset=nrows_errstat
    
if(ksec1(7) == 139 ) then
! three sigma_0  plus two soil moisture (normalized + recalibrated)
  number_of_levels=3+2
ENDIF

!-- Create poolno=pool_number


!-- hdr

if(ksec3(3) < thinning ) then
  number_of_subsets=1
else
  number_of_subsets=ksec3(3)/thinning
  if(ksec3(3)-number_of_subsets*thinning > 0) number_of_subsets=number_of_subsets+1
ENDIF

nrows_hdr =number_of_subsets   ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=(number_of_variables*number_of_levels+2*number_of_windvectors)*number_of_subsets  
! redefine nrows_body to numbers of variables * number of levels +  number_of_amb_winds* 2_components

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=(number_of_variables*number_of_levels+2*number_of_windvectors)*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=-nvind

nrows_sat=number_of_subsets
if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

nrows_scatt=number_of_subsets
if(.not. allocated(scatt))  allocate(scatt(nrows_scatt, 0:ncols_scatt))
scatt=0

!   scatt_body table alligned with body table

nrows_scatt_body=(number_of_variables*number_of_levels+2*number_of_windvectors)*number_of_subsets
if(.not. allocated(scatt_body))  allocate(scatt_body(nrows_scatt_body, 0:ncols_scatt_body))
scatt_body=0

!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------



jobsdd=0
jobsff=0
jobsu=0
jobsv=0

do i=1,ksec3(3),thinning   !  1 to number of subsets


  ierr=0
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

    i_001007=0  ! satellite id
    i_001033=0  ! generating centre
    i_001034=0  ! generating subcentre
    i_002019=0  ! instrument type
    i_004001=0  ! year
    i_004002=0  ! month
    i_004003=0  ! day
    i_004004=0  ! hour
    i_004005=0  ! minute
    i_004006=0  ! second
    i_005001=0  ! latitude
    i_006001=0  ! longitude
    i_005002=0  ! latitude
    i_006002=0  ! longitude
    i_006034=0  ! Cross track cell number
    i_008085=0  ! Beam identifier
    i_002111=0  ! Radar incidence angle
    i_002134=0  ! Antenna mean azimuth
    i_021062=0  ! backscatter
    i_021063=0  ! Radiometric resolution
    i_021158=0  ! ascat kp quality
    i_021159=0  ! ascat sigma 0 flag
    i_021166=0  ! ascat land fraction
    i_040001=0  ! surface soil moisture
    i_040002=0  ! estimated error in surface soil moisture
    i_040005=0  ! soil moisture correction flag
    i_040006=0  ! soil moisture processing flag
    i_040009=0  ! wetland fraction flag
    i_040010=0  ! topographic complexity flag
    i_011082=0  ! model wind speed at 10 m
    i_011081=0  ! model wind direction at 10 m

    f_001032=0
    f_011192=0
    f_011193=0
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
    f_033229=0
    f_033233=0

    f_033209=0
    f_033208=0
    f_033207=0
    f_033206=0
    f_033205=0
    f_033236=0
    f_033249=0
    f_033247=0
    f_033234=0
    f_033250=0
    f_033251=0
    f_001032h=0

    do ix=7,kbox
      if(kboxr(ix) ==001032 .and. vals(ix-1).eq.98.) then
         ik=ix
         exit
      endif
    ENDDO

    last=kbox

    do ix=1,last !kbox
      if(kboxr(ix) == 001007) i_001007=ix
      if(kboxr(ix) == 001033) i_001033=ix
      if(kboxr(ix) == 001034) i_001034=ix
      if(kboxr(ix) == 002019) i_002019=ix
      if(kboxr(ix) == 004001) i_004001=ix
      if(kboxr(ix) == 004002) i_004002=ix
      if(kboxr(ix) == 004003) i_004003=ix
      if(kboxr(ix) == 004004) i_004004=ix
      if(kboxr(ix) == 004005) i_004005=ix
      if(kboxr(ix) == 004006) i_004006=ix
      if(kboxr(ix) == 005001) i_005001=ix
      if(kboxr(ix) == 006001) i_006001=ix
      if(kboxr(ix) == 005002) then
        if(i_005002==0) i_005002=ix
      ENDIF
      if(kboxr(ix) == 006002) then
        if(i_006002==0) i_006002=ix
      ENDIF
      if(kboxr(ix) == 006034) i_006034=ix

!       verical coordinates



    ENDDO

    B_index = 0

    do iy=1,kbox
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          if(B_index(ix) == 0) then
            B_index(ix)=iy
          else
            exit
          ENDIF
        ENDIF
      ENDDO
    ENDDO

  ENDIF

  if(i_001007 /= 0) then
    ibst=my_nint(vals(i_001007))
    write(csgn(i),'(i5.5)') ibst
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
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)      ! statid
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
  hdr(iobs,i_stalt) = -nvind            ! station height
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  hdr(iobs,i_sensor)= 190
      
!     Loop through 3 beams + one soilmoisture
!     ---------------------------------------


  start=13
! three sigma_0 plus one normalized soil moisture
  number_of_levels_1=3+1
  inc=13

  entry_number=0

  do k=1,number_of_levels_1

    i_008085=0
    i_002111=0
    i_002134=0
    i_021062=0
    i_021063=0
    i_021158=0
    i_021159=0
    i_021166=0
    i_040001=0
    i_040002=0
    i_040005=0
    i_040006=0
    i_040009=0
    i_040010=0
    i_011081=0
    i_011082=0


    start=start+14

    B_index = 0

    if( k == 4) inc=24
    do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 008085 ) i_008085=B_index(ix)
          if(B_list(ix) == 002111 ) i_002111=B_index(ix)
          if(B_list(ix) == 002134 ) i_002134=B_index(ix)
          if(B_list(ix) == 021062 ) i_021062=B_index(ix)
          if(B_list(ix) == 021063 ) i_021063=B_index(ix)
          if(B_list(ix) == 021158 ) i_021158=B_index(ix)
          if(B_list(ix) == 021159 ) i_021159=B_index(ix)
          if(B_list(ix) == 021166 ) i_021166=B_index(ix)
          if(B_list(ix) == 040001 ) i_040001=B_index(ix)
          if(B_list(ix) == 040002 ) i_040002=B_index(ix)
          if(B_list(ix) == 040005 ) i_040005=B_index(ix)
          if(B_list(ix) == 040006 ) i_040006=B_index(ix)
          if(B_list(ix) == 040009 ) i_040009=B_index(ix)
          if(B_list(ix) == 040010 ) i_040010=B_index(ix)
          if(B_list(ix) == 011081 ) i_011081=B_index(ix)
          if(B_list(ix) == 011082 ) i_011082=B_index(ix)
        ENDIF
      ENDDO
    ENDDO


    do j=1,size(B_list)

      if(B_index(j) == 0) then
        cycle
      ENDIF


      select case( B_list(j))

      case( 021062)

!          backscatter
!          -----------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_scatss
        if(k ==4 ) val=g_nsoilm
        body(jobs,j_varno)  = val
        body(jobs,j_vertco_type) = g_scat_cha

        br=i_021062
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        body(jobs,j_press)=k
        body(jobs,j_press_rl)=-nvind

        if(k < 4) then
           body(jobs,j_obsvalue)=vals(i_021062)
        else
           body(jobs,j_obsvalue)=vals(i_040001)
        endif

!       if(i_008085 /= 0) then
!          scatt_body(jobs,idx_scatt_body%m_beam_id)     =vals(i_008085)
!       else
!          scatt_body(jobs,idx_scatt_body%m_beam_id)     =-nvind
!       endif
        if(i_002134 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_azimuth)     =vals(i_002134)
        else
           scatt_body(jobs,idx_scatt_body%m_azimuth)     =-nvind
        endif
        if(i_002111 /=0 ) then
           scatt_body(jobs,idx_scatt_body%m_incidence)   =vals(i_002111) 
        else
           scatt_body(jobs,idx_scatt_body%m_incidence)   =-nvind
        endif
        if(i_021063 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_kp)          =vals(i_021063)
        else
           scatt_body(jobs,idx_scatt_body%m_kp)          =-nvind
        endif
        if(i_021158 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_kp_qf)      =vals(i_021158)
        else
           scatt_body(jobs,idx_scatt_body%m_kp_qf)      =-nvind
        endif
        if(i_021159 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_sigma0_qf)   =vals(i_021159)
        else
           scatt_body(jobs,idx_scatt_body%m_sigma0_qf)   =-nvind
        endif
        if(i_021166 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_land_fraction)= vals(i_021166)
        else
           scatt_body(jobs,idx_scatt_body%m_land_fraction)= -nvind
        endif
        if((i_021062 /= 0) .AND. (k == 4)) then
           scatt_body(jobs,idx_scatt_body%m_sigma0_sm)   =vals(i_021062)
        else
           scatt_body(jobs,idx_scatt_body%m_sigma0_sm)   =-nvind
        endif
        if(i_040002 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_soilmoist_sd)=vals(i_040002)
        else
           scatt_body(jobs,idx_scatt_body%m_soilmoist_sd)=-nvind
        endif
        if(i_040005 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_soilmoist_cf)=vals(i_040005)
        else
           scatt_body(jobs,idx_scatt_body%m_soilmoist_cf)=-nvind
        endif
        if(i_040006 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_soilmoist_pf)=vals(i_040006)
        else
           scatt_body(jobs,idx_scatt_body%m_soilmoist_pf)=-nvind
        endif

        if(i_040009 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_wetland_fraction)=vals(i_040009)
        else
           scatt_body(jobs,idx_scatt_body%m_wetland_fraction)=-nvind
        endif
        if(i_040010 /= 0) then
           scatt_body(jobs,idx_scatt_body%m_topo_complex)=vals(i_040010)
        else
           scatt_body(jobs,idx_scatt_body%m_topo_complex)=-nvind
        endif

      case default


      end select

    ENDDO   ! 1 to size of Blist

  ENDDO  ! 1 to number_of_levels_1


!         Add space for calibrated soil moisture
!         assuming that normalized soil moisture was read in last!

  jobs=jobs+1
  entry_number=entry_number+1

  body      (jobs,1:ncols_body      )= body      (jobs-1,1:ncols_body      )
  body      (jobs,j_varno           )= g_soilm
  body      (jobs,j_obsvalue        )= -nvind
  body      (jobs,j_entryno         )= entry_number
  scatt_body(jobs,1:ncols_scatt_body)= scatt_body(jobs-1,1:ncols_scatt_body)
  scatt_body(jobs,idx_scatt_body%m_azimuth)     =-nvind
  scatt_body(jobs,idx_scatt_body%m_incidence)   = -nvind 


  do iz=1,number_of_windvectors

    f_start=f_start+2

!          Add reserved u and v wind components
    
      

!          u component
!          ambiguous u component
!          ----------

  jobs=jobs+1
  entry_number=entry_number+1
  
  val= g_scatff
  body(jobs,j_varno)  = val
  body(jobs,j_vertco_type) = g_scat_cha
  
  br=0
  ival=0
  irval=0
  
  skip=27
  width=2
  call sbyte(irval,ival,skip,width)
  body(jobs,j_rdbflag)=irval
  body(jobs,j_entryno)=entry_number
  body(jobs,j_press)=-nvind        
  body(jobs,j_press_rl)=-nvind
  body(jobs,j_obsvalue)=-nvind
 
  scatt_body(jobs,idx_scatt_body%m_azimuth)     = -nvind 
  scatt_body(jobs,idx_scatt_body%m_incidence)   = -nvind 
  scatt_body(jobs,idx_scatt_body%m_kp)          = -nvind 
  scatt_body(jobs,idx_scatt_body%m_kp_qf)       = -nvind
  scatt_body(jobs,idx_scatt_body%m_land_fraction)= -nvind
  scatt_body(jobs,idx_scatt_body%m_sigma0_qf)   = -nvind
  scatt_body(jobs,idx_scatt_body%m_sigma0_sm)   = -nvind
  scatt_body(jobs,idx_scatt_body%m_soilmoist_sd)= -nvind
  scatt_body(jobs,idx_scatt_body%m_soilmoist_pf)= -nvind
  scatt_body(jobs,idx_scatt_body%m_soilmoist_cf)= -nvind
  scatt_body(jobs,idx_scatt_body%m_wetland_fraction) = -nvind
  scatt_body(jobs,idx_scatt_body%m_topo_complex)     = -nvind

!          v component
!          ambiguous v component
!          ----------

  jobs=jobs+1
  entry_number=entry_number+1

! val= g_v10m  ! orig
  val= g_scatdd
  body(jobs,j_varno)  = val
  body(jobs,j_vertco_type) = g_scat_cha

  br=0
  ival=0
  irval=0

  skip=27
  width=2
  call sbyte(irval,ival,skip,width)
  body(jobs,j_rdbflag)=irval
  body(jobs,j_entryno)=entry_number
  body(jobs,j_press)=-nvind
  body(jobs,j_press_rl)=-nvind
  body(jobs,j_obsvalue)=-nvind

  scatt_body(jobs,idx_scatt_body%m_azimuth)     = -nvind
  scatt_body(jobs,idx_scatt_body%m_incidence)   = -nvind
  scatt_body(jobs,idx_scatt_body%m_kp)          = -nvind
  scatt_body(jobs,idx_scatt_body%m_kp_qf)       = -nvind
  scatt_body(jobs,idx_scatt_body%m_land_fraction)= -nvind
  scatt_body(jobs,idx_scatt_body%m_sigma0_qf)   = -nvind
  scatt_body(jobs,idx_scatt_body%m_sigma0_sm)   = -nvind
  scatt_body(jobs,idx_scatt_body%m_soilmoist_sd)= -nvind
  scatt_body(jobs,idx_scatt_body%m_soilmoist_pf)= -nvind
  scatt_body(jobs,idx_scatt_body%m_soilmoist_cf)= -nvind
  scatt_body(jobs,idx_scatt_body%m_wetland_fraction) = -nvind
  scatt_body(jobs,idx_scatt_body%m_topo_complex)  = -nvind

  enddo


!     Update body length

  if(i == 1) then
    body_offset=body_offset
    sat_offset=sat_offset
    errstat_offset=errstat_offset

    length=number_of_variables*number_of_levels+2*number_of_windvectors

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  else
    length=number_of_variables*number_of_levels+2*number_of_windvectors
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


  sat(iobs,k_satid           ) = ibst
  sat(iobs,k_satinst         ) = vals(i_002019)
  sat(iobs,k_gen_centre      ) = vals(i_001033)
  sat(iobs,k_gen_subcentre   ) = vals(i_001034)
  sat(iobs,k_datastream      ) = datastream(hdr(iobs,i_bufrtype),&
   &   hdr(iobs,i_subtype),sat(iobs,k_gen_centre),sat(iobs,k_gen_subcentre),&
   &   sat(iobs,k_satid))
  sat(iobs, k_zenith         ) = -nvind
  sat(iobs, k_azimuth        ) = -nvind
  sat(iobs, k_solar_zenith   ) = -nvind
  sat(iobs, k_solar_azimuth  ) = -nvind


  if(i == 1 ) then
    scatt_offset=scatt_offset 
    sat(iobs,k_scatt           ) = scatt_offset
    sat(iobs,k_scatt+1         ) = 1
  else
    scatt_offset=scatt_offset+1
    sat(iobs,k_scatt           ) = scatt_offset
    sat(iobs,k_scatt+1         ) = 1
  ENDIF

!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     call buf2cmat_new(kout,ibufrtype, isubtype, iobstype, icodetype) 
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

!*AF END 

!     SCATT table


  scatt(iobs,idx_scatt%l_cellno)       =vals(i_006034)
  scatt(iobs,idx_scatt%l_prodflag)     =0.0_JPRB
  scatt(iobs,idx_scatt%l_scatt_body)   = scatt_body_offset
  scatt(iobs,idx_scatt%l_scatt_body+1) = 1


  if(i == 1 ) then
    scatt_body_offset=scatt_body_offset
    length=number_of_variables*number_of_levels+2*number_of_windvectors
    scatt(iobs,idx_scatt%l_scatt_body    ) = scatt_body_offset
    scatt(iobs,idx_scatt%l_scatt_body+1  ) = length
  else
    length=number_of_variables*number_of_levels+2*number_of_windvectors
    scatt_body_offset=scatt_body_offset+length
    scatt_body_offset=scatt_body_offset
    scatt(iobs,idx_scatt%l_scatt_body    ) = scatt_body_offset
    scatt(iobs,idx_scatt%l_scatt_body+1    ) = length
  ENDIF



ENDDO   ! 1 to number of subsets


!   Write data into ODB
!   -------------------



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
  deallocate(errstat)
  deallocate(body)
  deallocate(sat)
  deallocate(scatt)
  deallocate(scatt_body)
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

  where( scatt(1:nrows_scatt,1:ncols_scatt) == rvind)
    scatt(1:nrows_scatt,1:ncols_scatt)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@scatt', scatt, nrows_scatt, poolno=pool_number)
  deallocate(scatt)

  where (scatt_body(1:nrows_scatt_body,1:ncols_scatt_body) == rvind)
    scatt_body(1:nrows_scatt_body,1:ncols_scatt_body)=-nvind
  ENDWHERE


  rc = ODB_put(h, '@scatt_body', scatt_body, nrows_scatt_body, poolno=pool_number)
  deallocate(scatt_body)

endif

if(allocated(csgn)) deallocate(csgn)
if(allocated(values1)) deallocate(values1)


if (Lunknown_reportype) close(88)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_ASCAT',1,ZHOOK_HANDLE)

end subroutine bufr2odb_ascat
