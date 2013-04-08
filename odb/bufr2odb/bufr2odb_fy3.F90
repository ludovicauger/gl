subroutine bufr2odb_fy3(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_fy3*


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

!          M. Dragosavac         *ECMWF*       
!          Q. Lu                 FY3 (IRAS, MWTS, MWHS and MWRI)
!          W.Bell   18-Oct-2010  Add non-linearity correction.
!          W.Bell   12-Jan-2011  Initialise non-linearity correction to 0
!          Q.Lu     24-Nov-2011  Update MWTS Instrument code 
!          S.English15-Jan-2013  Set i_nonlin_corr_version=1 for FY-3B

!     Modifications.
!     --------------

!          NONE.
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
REAL(KIND=JPRB), allocatable :: rad(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_rad, ncols_rad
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

REAL(KIND=JPRB), dimension(:), allocatable      :: values1


INTEGER(KIND=JPIM)                                :: i_001007
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_007002, i_005041, i_005042, i_005043
INTEGER(KIND=JPIM)                                :: i_007025, i_005021, i_005022, i_002019
INTEGER(KIND=JPIM)                                :: i_002153, i_002154, i_012063
INTEGER(KIND=JPIM)                                :: i_007024


! used for FY-3 non-linearity correction

INTEGER(KIND=JPIM)                                :: i_nonlin_corr_version 
INTEGER(KIND=JPIM)                                :: instr_index 
INTEGER(KIND=JPIM)                                :: i_ch
REAL(KIND=JPRB)                                   :: z_non_dt
!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: i_operator
INTEGER(KIND=JPIM)                 :: f_001032, f_012063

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
INTEGER(KIND=JPIM)                 :: f_033245 ! variational analysis satem/tovs datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h


!----------------------------------------------------------------------------------------------


INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 4)                 :: B_index
INTEGER(KIND=JPIM), dimension( 4)                 :: B_list=(/005042, 002153,002154, 012063 /)


INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, rad_offset, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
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
                                                                                       

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_FY3',0,ZHOOK_HANDLE)
i_nonlin_corr_version=0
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
  kel=kvals/ksup(6)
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
!   Set number of variables for temp and pilot
!   ------------------------------------------
   
if( ksec1(7) == 154.or.ksec1(7) ==153 ) then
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

body_offset=nrows_body
sequence_number=nrows_hdr
sat_offset=nrows_sat
rad_offset=nrows_rad
errstat_offset=nrows_errstat
    
if(ksec1(7) == 154) then

  select case ( my_nint(values(4)))
      

! case( 963 )                
  case( 933 )                

!            FY3 radiances  IRAS

    number_of_levels=20

! case( 964 )
  case( 934 )

!            FY3 radiances  MWTS OR MWAS

    number_of_levels=4
! case( 965 )
  case( 936 )

!            FY3 radiances  MWHS

    number_of_levels=5
! case( 966 )
  case( 938 )

!            FY3 radiances  MWRI

    number_of_levels=10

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


nrows_hdr =number_of_subsets   ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr)) allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=number_of_variables*number_of_levels*number_of_subsets ! redefine nrows_body to numbers
!                                                                       of variables * number of levels

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_levels*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=-nvind

nrows_sat=number_of_subsets 
if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

nrows_rad=number_of_subsets 
if(.not. allocated(rad))  allocate(rad(nrows_rad, 0:ncols_rad))
rad=0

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

  iobs=iobs+1
  sequence_number=sequence_number+1


!     Fill in hdr

    !--  Fill in body

  if( i == 1 ) then

    i_001007=0
    i_002019=0
    i_005041=0
    i_005042=0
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
    i_007002=0
    i_007024=0
    i_005021=0
    i_007025=0
    i_005022=0
    i_002153=0
    i_002154=0
    i_012063=0

      
    f_001032=0
    f_012063=0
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
      if(kboxr(ix) == 002019) i_002019=ix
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


!       verical coordinates

      if(kboxr(ix) == 007002) i_007002=ix         ! Station height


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
    itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100+my_nint(vals(i_004006))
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
  hdr(iobs,i_stalt) = vals(i_007002)    ! station height
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  hdr(iobs,i_sensor )= nvind
      
  if( ksec1(7) == 154.or.ksec1(7) ==153 )then

    select case( my_nint(vals(i_002019)))

!   case ( 963 )
    case ( 933 )
!           FY3  4 channels (IRAS)
      start=25
      f_start=f_001032+1
      hdr(iobs,i_sensor )=42
!   case ( 964 )
    case ( 934 )
!           FY3  4 channels (MWTS)
      start=25
      f_start=f_001032+1
      hdr(iobs,i_sensor )=40

!   case ( 965 )
    case ( 936 )
!           FY3  4 channels (MWHS)
      start=25
      f_start=f_001032+1
      hdr(iobs,i_sensor )=41

!   case ( 966 )
    case ( 938 )
!           FY3  4 channels (MWRI)
      start=25
      f_start=f_001032+1
      hdr(iobs,i_sensor )=43

    case default
      print*,'Unexpected satellite instrument type.'
      Lwrong_report=.true.
    end select
  else
     print*,'Unexpected subtype ', ksec1(7)
     Lwrong_report=.true.
  ENDIF



!     Loop through all levels
!     ------------------------

  entry_number=0

  do k=1,number_of_levels

    inc=3
    start=start+4

    B_index = 0

    do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 005042 ) i_005042=B_index(ix)
          if(B_list(ix) == 002153 ) i_002153=B_index(ix)
          if(B_list(ix) == 002154 ) i_002154=B_index(ix)
          if(B_list(ix) == 012063 ) i_012063=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 012063)

!          Brightness temperature
!          ----------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_rawbt
        body(jobs,j_varno)  = val
        if(i_005042  /= 0) then
          body(jobs,j_vertco_type) = g_tovs_cha
        else
          print*,'There is no channel number as vertical coordinate subtype=', ksec1(7)
          Lwrong_report=.true.
        ENDIF

        br=i_012063
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_005042 /= 0) then
          body(jobs,j_press)=vals(i_005042)
        else
          print*,'Channel number not found subtype=', ksec1(7)
          Lwrong_report=.true.
        ENDIF
        body(jobs,j_press_rl)=-nvind


! initialise non-linearity correction first (set to zero)

z_non_dt = 0.0_JPRB

!If ( my_nint(vals(i_002019)) == 964 ) Then  ! IF (instr = MWTS) compute non-lin correction 
If ( my_nint(vals(i_002019)) == 934 ) Then  ! IF (instr = MWTS) compute non-lin correction

        ! Set up inputs to FY3_Corrections, 
        ! channel no. and Tb already available in
        ! vals(i_005042) & vals(i_012063) respectively
        
        ! convert channels index to integer
        
        i_ch = my_nint(vals(i_005042))


        select case (ibst)
            case(520) ! FY-3A
             instr_index=1
            case(521) ! FY-3B
             instr_index=2
             i_nonlin_corr_version=1
	    case default ! FY-3A
             instr_index=1
        end select

        ! now call routine to compute correction.

        Call FY3_Corrections(               &
        &           instr_index ,           & ! IN:  FY3A=1, FY3B=2
        &           i_ch,                   & ! IN:  channel number
        &           i_nonlin_corr_version,  & ! IN:  0 = no corrections
        &           vals(i_012063),         & ! IN:  observed TB.
        &           z_non_dt)                 ! OUT: correction to Tb

End If


! now perform correction and store in ODB array:
        If(Abs(vals(i_012063)-rvind) > eps .And. Abs(z_non_dt) < 100._JPRB)Then
          body(jobs,j_obsvalue)=vals(i_012063)- z_non_dt
        Else
          body(jobs,j_obsvalue)=-nvind
        EndIf
        body(jobs,j_tbcorr)=z_non_dt          
      case default


      end select

    ENDDO   ! 1 to number of variables

  ENDDO   ! 1 to number of levels



!     Update body length

  if(i == 1) then
    body_offset=body_offset
    sat_offset=sat_offset
    errstat_offset=errstat_offset

    length=number_of_variables*number_of_levels

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  else
    length=number_of_variables*number_of_levels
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
  sat(iobs,k_satinst         ) = my_nint(vals(i_002019))

  if(i == 1 ) then
    rad_offset=rad_offset 
    sat(iobs,k_rad           ) = rad_offset
    sat(iobs,k_rad+1         ) = 1
  else
    rad_offset=rad_offset+1
    sat(iobs,k_rad           ) = rad_offset
    sat(iobs,k_rad+1         ) = 1
  ENDIF
  sat(iobs,k_zenith)         =vals(i_007024)
  sat(iobs,k_azimuth)=vals(i_005021)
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

  rad(iobs,idx_rad%r_scanline)       =vals(i_005041)
  rad(iobs,idx_rad%r_scanpos)        =vals(i_005043)
  rad(iobs,idx_rad%r_corr_version)   = i_nonlin_corr_version
  rad(iobs, idx_rad%r_orbit)         =nvind
  rad(iobs, idx_rad%r_typesurf)      =nvind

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
    deallocate(errstat)
    deallocate(body)
    deallocate(sat)
    deallocate(rad)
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


  endif
else
  deallocate(hdr)
  deallocate(errstat)
  deallocate(body)
  deallocate(sat)
  deallocate(rad)
ENDIF

if(allocated(csgn)) deallocate(csgn)
if(allocated(values1)) deallocate(values1)


if (Lunknown_reportype) close(88)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_FY3',1,ZHOOK_HANDLE)

end subroutine bufr2odb_FY3
