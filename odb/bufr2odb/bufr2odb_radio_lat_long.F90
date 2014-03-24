subroutine bufr2odb_radio_lat_long(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_radio_lat_long*


!     Purpose.
!     --------

!           Load radio occultation bufr data into ODB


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

!          M. Dragosavac    *ECMWF*       February 2006


!     Modifications.
!     --------------

!          NONE.
!---------------------------------------------------------------------------

USE odb_module
USE bufr_module
USE init_module
USE varindex_module
USE getval_module

! sbh - try batching the observations

!!!USE yomlimb, ONLY : ngps_group

implicit none


!-- ODB variable

character(len=10) :: dbase = 'ECMA'
INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: sat(:,:)
REAL(KIND=JPRB), allocatable :: gnssro(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_gnssro, ncols_gnssro
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat

! sbh - try batching the data in groups of 11.

INTEGER(KIND=JPIM), PARAMETER :: ngps_group = 11
INTEGER(KIND=JPIM) :: nbatch,nhead,nmid
INTEGER(KIND=JPIM) :: nhead_counter,nmid_counter,nremainder,length_tot

!   Local variable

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
integer(kind=jpim)                 :: kout, igroupid, isatid, &
                                    & ibufrtype,isubtype,iobstype,icodetype,&
                                    & isensor,ireportype,isatinst

REAL(KIND=JPRB), dimension(kvals)  :: values1


INTEGER(KIND=JPIM)                                :: i_001007, i_002019
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_007001, i_002121, i_005021, i_007040
INTEGER(KIND=JPIM)                                :: i_010035, i_010036, i_015037
INTEGER(KIND=JPIM)                                :: i_033039
    
!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: i_operator
INTEGER(KIND=JPIM)                 :: f_001032, f_015037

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
INTEGER(KIND=JPIM)                 :: f_033227 ! analysis satem/tovs event2
INTEGER(KIND=JPIM)                 :: f_033233 ! analysis report status

! Used in quality control

INTEGER(KIND=JPIM)                 :: f_033209 ! variational analysis final flag
INTEGER(KIND=JPIM)                 :: f_033208 ! variational analysis first guess check flag
INTEGER(KIND=JPIM)                 :: f_033207 ! variational analysis departure flag
INTEGER(KIND=JPIM)                 :: f_033206 ! variational analysis qc flag
INTEGER(KIND=JPIM)                 :: f_033205 ! variational analysis blacklist flag
INTEGER(KIND=JPIM)                 :: f_033236 ! variational analysis datum event1
INTEGER(KIND=JPIM)                 :: f_033249 ! datum blacklist events
INTEGER(KIND=JPIM)                 :: f_033237 ! variational analysis satem/atovs datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h


!----------------------------------------------------------------------------------------------


INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 3)                 :: B_index
INTEGER(KIND=JPIM), dimension( 3)                 :: B_list=(/002121, 007040, 015037 /)


INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, length,length_old
INTEGER(KIND=JPIM)                                :: sat_offset, gnssro_offset, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels, number_of_levels_1
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc

character(len=256), dimension(:), allocatable     :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr

REAL(KIND=JPRB)                                   :: ZHOOK_HANDLE

LOGICAL                                           :: Lwrong_report, Lunknown_reportype

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_radio_lat_long',0,ZHOOK_HANDLE)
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
!   Set number of variables for radio occultation data
!   --------------------------------------------------
   
if( ksec1(7) == 250 ) then
  number_of_variables=1
ENDIF


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

if( thinning > 1 ) then

  ierr=0
  call buukey(ksec1,ksec2,key,ksup,ierr)
  if(ierr /= 0) then
    call bexit(2)
  ENDIF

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

rc = ODB_getsize(h, '@gnssro', nrows_gnssro, ncols_gnssro,poolno=pool_number)
!   write(0,*) 'No. of columns in "gnssro"-table: ',ncols_gnssro
!   write(0,*) 'No. of rows    in "gnssro"-table: ',nrows_gnssro


body_offset=nrows_body
sequence_number=nrows_hdr
sat_offset=nrows_sat
gnssro_offset=nrows_gnssro
errstat_offset=nrows_errstat
    
if(ksec1(7) == 250) then
      
  select case ( my_nint(values(2)))
     case( 102, 103, 202, 287 )
!            radio occultation

         number_of_levels=1
         number_of_levels_1=my_nint(values(38))
	 
! sbh, the number of batches

         number_of_levels = ngps_group
	 
         nbatch = my_nint(values(38))/ngps_group
	 	 
	 nremainder = number_of_levels_1 - nbatch*ngps_group
	 	 
	 IF (MODULO(my_nint(values(38)),ngps_group) /= 0) nbatch = nbatch+1	 
	 

     case default
        print*,'Unexpected satellite instrument'
        call bexit(2)
  end select

ENDIF

!-- Create poolno=pool_number


!-- hdr

if(ksec3(3) < thinning ) then
  number_of_subsets=1
else
  number_of_subsets=ksec3(3)/thinning
  if(ksec3(3)-number_of_subsets*thinning > 0) number_of_subsets=number_of_subsets+1
ENDIF


nrows_hdr =number_of_subsets*nbatch   ! number of possitions or times = number of sub-sets*number of levels

if(.not. allocated(hdr)) allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0

nrows_body=number_of_variables*number_of_levels_1*number_of_subsets ! redefine nrows_body 

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_levels_1*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=-nvind

nrows_sat=number_of_subsets*nbatch 

if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

nrows_gnssro=number_of_subsets*nbatch
 
if(.not. allocated(gnssro))  allocate(gnssro(nrows_gnssro, 0:ncols_gnssro))
gnssro=0


!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------



do i=1,ksec3(3),thinning   !  1 to number of subsets, step

  ierr=0
  call bubox(i,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
   & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
  if(ierr /= 0) then
    print*,'bubox error'
    call bexit(2)
  ENDIF

! iobs=iobs+1
  sequence_number=sequence_number+1


!     Fill in hdr

    !--  Fill in body

  if( i == 1 ) then

    i_001007=0
    i_002019=0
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
    i_005021=0
    i_007040=0
    i_010035=0
    i_010036=0
    i_015037=0
    i_033039=0
    i_002121=0
      
    i_008024h=0
    i_008023h=0
    i_033210h=0
    i_033211h=0

    f_001032=0
    f_015037=0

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
    f_033237=0
    f_033249=0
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

    do ix=1,last
      if(kboxr(ix) == 001007) i_001007=ix
      if(kboxr(ix) == 002019) i_002019=ix
      if(kboxr(ix) == 004001) i_004001=ix
      if(kboxr(ix) == 004002) i_004002=ix
      if(kboxr(ix) == 004003) i_004003=ix
      if(kboxr(ix) == 004004) i_004004=ix
      if(kboxr(ix) == 004005) i_004005=ix
      if(kboxr(ix) == 004006) i_004006=ix
      if(kboxr(ix) == 005001.AND. i_005001 == 0) i_005001=ix
      if(kboxr(ix) == 006001.AND. i_006001 == 0) i_006001=ix
      if(kboxr(ix) == 005002.AND. i_005002 == 0) i_005002=ix
      if(kboxr(ix) == 006002.AND. i_006002 == 0) i_006002=ix
      if(kboxr(ix) == 005021.AND. i_005021 == 0) i_005021=ix
      if(kboxr(ix) == 033039) i_033039=ix
      if(kboxr(ix) == 010035) i_010035=ix
      if(kboxr(ix) == 010036) i_010036=ix


!       verical coordinates

      if(kboxr(ix) == 007001) i_007001=ix         ! Station height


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
  call b2o_sbyte(irval,ival,skip,width)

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
  call b2o_sbyte(irval,ival,skip,width)


 if( ksec1(7) == 250 )then
    select case( my_nint(vals(i_002019)))
    case ( 102, 103, 202 )
!           radio occultation
      start=39+6

    case default
      print*,'Unexpected satellite instrument type subtype=', ksec1(7), '  satellite instrument = ', my_nint(vals(i_002019))
      Lwrong_report=.TRUE.
    end select
  ENDIF

!     Loop through all levels
!     ------------------------

  entry_number=0
  
! sbh
  
  nhead = 1
  nmid  = 1 + ngps_group/2
  nmid_counter = 0
  nhead_counter = 0
  
  length_tot = 0
  
  do k=1,number_of_levels_1


  IF (k == nhead) THEN

  iobs=iobs+1

  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
  if(i_005001 /= 0 .and. i_006001 /= 0) then
    hdr(iobs,i_lat)     = bufr_round(vals(i_005001))        ! latitude
    hdr(iobs,i_lon)     = bufr_round(vals(i_006001))        ! longitude
  elseif(i_005002 /= 0 .and. i_006002 /= 0) then
    hdr(iobs,i_lat)     = bufr_round(vals(i_005002))        ! latitude
    hdr(iobs,i_lon)     = bufr_round(vals(i_006002))        ! longitude
  else
    print*,'Latitude/Longitude not found subtype=', ksec1(7)
    Lwrong_report=.TRUE.
  ENDIF
  hdr(iobs,i_stalt) = -nvind   !vals(i_007001)    ! station height
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= (nhead_counter+1)   !!!!?????
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  hdr(iobs,i_sensor )= nvind
  hdr(iobs,i_retrtype)= my_nint(vals(i_033039))
  
      
  ENDIF


!     Loop through all levels
!     ------------------------

! entry_number=0
! do k=1,number_of_levels


    i_002121=0
    i_007040=0
    i_015037=0

    B_index = 0

    do iy=start,kbox
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 002121.AND.i_002121 ==0 ) i_002121=B_index(ix)
          if(B_list(ix) == 007040.AND.i_007040 ==0 ) i_007040=B_index(ix)
          if(B_list(ix) == 015037.AND.i_015037 ==0 ) i_015037=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

    start=i_015037+1
      
    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 002121)

!       Use only bending angles which mean frequency is == 0

        if(my_nint(vals(i_002121)) /= 0 ) exit


        IF (k == nmid) THEN

! overwrite the lat/lon with value in middle of batch 


          if(abs(vals(i_002121-4)-rvind)/rvind > eps.and. &
           & abs(vals(i_002121-3)-rvind)/rvind > eps) then
             hdr(iobs,i_lat)     = vals(i_002121-4)        ! latitude
             hdr(iobs,i_lon)     = vals(i_002121-3)        ! longitude
          end if

! sbh
	
	  nmid_counter = nmid_counter + 1
	  nmid = nmid + ngps_group	  
	  nmid = MIN(nmid,number_of_levels_1) 
	  
		
	ENDIF 
	
      case( 015037)

!          Bending angle
!          -------------

           
        jobs=jobs+1
        entry_number=entry_number+1

       
        val= g_bend_angle
        body(jobs,j_varno)  = val
        if(i_007040  /= 0) then
          body(jobs,j_vertco_type) = g_imp_param
        else
          print*,'There is no impact parameter as vertical coordinate subtype=', ksec1(7)
          Lwrong_report=.TRUE.
        ENDIF

        br=i_015037
        ival=0
        irval=0

        skip=27
        width=2
        call b2o_sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007040 /= 0) then
          body(jobs,j_press)=vals(i_007040)
        else
          print*,'Impact parameter not found subtype=', ksec1(7)
          Lwrong_report=.TRUE.
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_015037)    
	
	
!!	IF (nhead_counter >= nbatch-1) then
!!	
!!	   write (0,*) 'GPSRO BUFR2ODB',jobs,entry_number,i_015037,i_007040,vals(i_007040),vals(i_015037)
!!           write (0,*) 'GPSRO BUFR2ODB*',nhead_counter,nbatch,nmid,length,length_tot
!!        
!!	ENDIF 

      case default


      end select

    ENDDO   ! 1 to number of variables

! ENDDO   ! 1 to number of levels


!     Update body length


  IF (k == nhead) THEN
  
  nhead = nhead + ngps_group
  nhead_counter = nhead_counter + 1
   

  if(k == 1) then
    body_offset=body_offset
    sat_offset=sat_offset
    gnssro_offset=gnssro_offset
    errstat_offset=errstat_offset

    length=number_of_variables*number_of_levels

    length_tot = length_tot + length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    sat(iobs,k_gnssro  )=gnssro_offset
    sat(iobs,k_gnssro+1)=1
    
    length_old = length
    
  else
    
    length=number_of_variables*number_of_levels
    
! sbh

    IF (nhead_counter == nbatch) length=number_of_variables*nremainder

    length_tot = length_tot + length

    body_offset=body_offset+length_old ! sbh

    sat_offset=sat_offset+1
    gnssro_offset=gnssro_offset+1
 
    errstat_offset=errstat_offset+length_old

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    sat(iobs,k_gnssro  )=gnssro_offset
    sat(iobs,k_gnssro+1)=1
    
    length_old = length    ! sbh
 
    
  ENDIF


  sat(iobs,k_satid           ) = ibst
  sat(iobs,k_satinst         ) = my_nint(vals(i_002019))
  sat(iobs,k_azimuth         ) = my_nint(vals(i_005021))

  gnssro(iobs,idx_gnssro%g_radcurv)= my_nint(vals(i_010035))
  gnssro(iobs,idx_gnssro%g_undulation)= my_nint(vals(i_010036))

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

  ENDIF  ! SBH

!*AF END 
  ENDDO   ! 1 to number of levels
  
  write (*,*) &
& 'bufr2odbbatch-length',nbatch,nhead_counter,nmid_counter,length_tot,number_of_variables,number_of_levels_1
  
 ENDDO   ! 1 to number of subsets

  call b2o_missing_value( hdr(1:nrows_hdr,1:ncols_hdr) )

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
    deallocate(gnssro)
  else
    rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
    deallocate(hdr)

    call b2o_missing_value( body(1:nrows_body,1:ncols_body) )

    rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
    deallocate(body)

    call b2o_missing_value( errstat(1:nrows_errstat,1:ncols_errstat) )

    rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
    deallocate(errstat)

    call b2o_missing_value( sat(1:nrows_sat,1:ncols_sat) )

    rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
    deallocate(sat)

    call b2o_missing_value( gnssro(1:nrows_gnssro,1:ncols_gnssro) )

    rc = ODB_put(h, '@gnssro', gnssro, nrows_gnssro, poolno=pool_number)
    deallocate(gnssro)

! ENDDO   ! 1 to number of levels

!ENDDO   ! 1 to number of subsets

!   Write data into ODB
!   -------------------

endif

if (Lunknown_reportype) close(88)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_radio_lat_long',1,ZHOOK_HANDLE)

end subroutine bufr2odb_radio_lat_long
