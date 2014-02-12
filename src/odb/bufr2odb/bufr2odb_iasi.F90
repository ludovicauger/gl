subroutine bufr2odb_iasi(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_iasi*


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
INTEGER(KIND=JPIM) :: rc, poolno
REAL(KIND=JPRB) :: str_real8


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: sat(:,:)
REAL(KIND=JPRB), allocatable :: rad(:,:)
REAL(KIND=JPRB), allocatable :: collocated_imager_info(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_collocated_imager_info, ncols_collocated_imager_info
INTEGER(KIND=JPIM) :: nrows_rad, ncols_rad
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat

INTEGER(KIND=JPIM), parameter:: Max_size_of_csf=10
INTEGER(KIND=JPIM)  :: size_of_csf 
INTEGER(KIND=JPIM)  :: start_channel(Max_size_of_csf)
INTEGER(KIND=JPIM)  :: end_channel(Max_size_of_csf)
INTEGER(KIND=JPIM)  :: channel_scale_factor(Max_size_of_csf)


!   Local variable

INTEGER(KIND=JPIM), PARAMETER      :: MaxChans = 8461
INTEGER(KIND=JPIM), PARAMETER      :: NumIMAGERChans = 6
INTEGER(KIND=JPIM), PARAMETER      :: NumIMAGERClusters = 7
INTEGER(KIND=JPIM), PARAMETER      :: NumPlatforms = 2

REAL(KIND=JPRB), parameter         :: eps=1.0E-6_JPRB

! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
REAL(KIND=JPRB), PARAMETER         :: plcon1 = 1.1910659E-10_JPRB
! second plank constant K/cm^-1
REAL(Kind=jprb), PARAMETER         :: plcon2 = 1.438833_JPRB         

REAL(KIND=JPRB)  :: IMAGER_Mean(NumIMAGERChans, NumIMAGERClusters)
REAL(KIND=JPRB)  :: IMAGER_Mean_BT(NumIMAGERChans, NumIMAGERClusters)
REAL(KIND=JPRB)  :: IMAGER_StdDev(NumIMAGERChans, NumIMAGERClusters)
REAL(KIND=JPRB)  :: IMAGER_StdDev_BT(NumIMAGERChans, NumIMAGERClusters)
REAL(KIND=JPRB)  :: Total_IMAGER_Mean(NumIMAGERChans)
REAL(KIND=JPRB)  :: Total_IMAGER_Mean_BT(NumIMAGERChans)
REAL(KIND=JPRB)  :: Total_IMAGER_StdDev(NumIMAGERChans)
REAL(KIND=JPRB)  :: Total_IMAGER_StdDev_BT(NumIMAGERChans)
REAL(KIND=JPRB)  :: Cluster_Fraction(NumIMAGERClusters)
REAL(KIND=JPRB)  :: IMAGER_Wavenumber(NumIMAGERChans,NumPlatforms)


INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,j,k,iy,iz,ichan,iplatform
INTEGER(KIND=JPIM)                 :: imax_cluster, num_clusters 
INTEGER(KIND=JPIM)                 :: i_cluster_size_order(NumIMAGERClusters)
INTEGER(KIND=JPIM)                 :: ierr, ios
INTEGER(KIND=JPIM)                 :: ibst
INTEGER(KIND=JPIM)                 :: ik
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime
INTEGER(KIND=JPIM)                 :: iqcv, iqc
INTEGER(KIND=JPIM)                 :: izz, last, f_start, f_inc
CHARACTER(LEN=4)                   :: c_up_no
INTEGER(KIND=JPIM)                 :: chan
INTEGER(KIND=JPIM)                 :: I__number_of_channels
INTEGER(KIND=JPIM)                 :: I__channels(MaxChans)
REAL(KIND=JPRB)                    :: Wavenumber
REAL(KIND=JPRB)                    :: Planck_Coeffs_1(MaxChans)
REAL(KIND=JPRB)                    :: Planck_Coeffs_2(MaxChans)
REAL(KIND=JPRB)                    :: Radiance
REAL(KIND=JPRB)                    :: sumsq
REAL(KIND=JPRB)                    :: max_cluster
REAL(KIND=JPRB)                    :: r_dummy

INTEGER(KIND=JPIM)                 :: ikel
INTEGER(KIND=JPIM)                 :: iikel
INTEGER(KIND=JPIM)                 :: ijj
INTEGER(KIND=JPIM)                 :: ij
INTEGER(KIND=JPIM)                 :: ksec33
INTEGER(KIND=JPIM)                 :: kdlen, kk
integer(kind=JPIM)                 :: kout, igroupid, isatid, &
                                    & ibufrtype,isubtype,iobstype,icodetype,&
                                    & isensor,ireportype,isatinst

REAL(KIND=JPRB), dimension(kvals)  :: values1


INTEGER(KIND=JPIM)                                :: i_001007
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_007001, i_005041, i_005043, i_005021
INTEGER(KIND=JPIM)                                :: i_007025, i_005022, i_002019
INTEGER(KIND=JPIM)                                :: i_007024
INTEGER(KIND=JPIM)                                :: i_005042   ! CHANNEL NUMBER
INTEGER(KIND=JPIM)                                :: i_014046   ! SCALED IASI RADIANCE
INTEGER(KIND=JPIM)                                :: i_025140   ! START CHANNEL

INTEGER(KIND=JPIM)                                :: i_033060   ! QC Flag
    
NAMELIST /CHANNELS2LOAD/ I__number_of_channels, I__channels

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

INTEGER(KIND=JPIM), dimension( 2)                 :: B_index
INTEGER(KIND=JPIM), dimension( 2)                 :: B_list=(/005042, 014046 /)


INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, rad_offset, collocated_imager_info_offset, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: start,inc

character(len=256), dimension(:), allocatable     :: csgn
LOGICAL                                           :: found, found_imager

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: thinning
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr

REAL(KIND=JPRB)                                   :: ZHOOK_HANDLE

LOGICAL                                           :: Lwrong_report, Lunknown_reportype

SAVE I__channels, I__number_of_channels

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_IASI',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

! READ in namelist of channels to load

Lwrong_report = .false.   ! We assume all reports are correct
Lunknown_reportype=.false.


ibufrtype = nvind
isubtype = nvind
iobstype = nvind
icodetype = nvind
isensor = nvind
isatinst = nvind
isatid = nvind



if(read_channels) then

  ! DEFAULT VALUES
  I__number_of_channels = MaxChans
  DO IChan = 1, I__number_of_channels
     I__channels(IChan) = IChan
  END DO

  open(unit=88,file='iasichannels',status='old')
  read(88,NML=CHANNELS2LOAD,IOSTAT=ios)
  if (ios /= 0) THEN
       WRITE(0,*)'Corrupt iasichans namelist file?'           
       call bexit(2)
  endif
  close(88)

  read_channels=.false.
end if

! Calculate constants required for radiance to BT conversion.

DO IChan = 1,MaxChans 
   Wavenumber = 645. + 0.25*(IChan-1)
   Planck_Coeffs_1(IChan) = plcon1 * Wavenumber**3
   Planck_Coeffs_2(IChan) = plcon2 * Wavenumber
END DO

IMAGER_Wavenumber(:,:)=0.0

IMAGER_Wavenumber(4,1)=2687.0   ! For Metop-A
IMAGER_Wavenumber(5,1)=927.2
IMAGER_Wavenumber(6,1)=837.7

IMAGER_Wavenumber(4,2)=2661.5   ! For Metop-B
IMAGER_Wavenumber(5,2)=931.3
IMAGER_Wavenumber(6,2)=837.9

iobs=0
jobs=0
ibufr=0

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
!   Set number of variables for iasi
!   --------------------------------
   
if( ksec1(7) == 240 ) then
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

rc = ODB_getsize(h, '@collocated_imager_information', nrows_collocated_imager_info, ncols_collocated_imager_info,poolno=pool_number)
!   write(0,*) 'No. of columns in "collocated_imager_information"-table: ',ncols_collocated_imager_info
!   write(0,*) 'No. of rows    in "collocated_imager_information"-table: ',nrows_collocated_imager_info

rc = ODB_getsize(h, '@radiance', nrows_rad, ncols_rad,poolno=pool_number)
!   write(0,*) 'No. of columns in "radiance"-table: ',ncols_rad
!   write(0,*) 'No. of rows    in "radiance"-table: ',nrows_rad


body_offset=nrows_body
sequence_number=nrows_hdr
sat_offset=nrows_sat
collocated_imager_info_offset=nrows_collocated_imager_info
rad_offset=nrows_rad
errstat_offset=nrows_errstat
    
if(ksec1(7) == 240) then
      
  select case ( my_nint(values(3)))
  case( 221 )
!             iasi
    number_of_levels=I__number_of_channels
    if(number_of_levels > MaxChans ) then
      print*,'The iasi data contain more than MaxChans channels. Message skipped.'
      IF (LHOOK) CALL DR_HOOK('BUFR2ODB_IASI',1,ZHOOK_HANDLE)
      return
    ENDIF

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

nrows_collocated_imager_info=number_of_subsets
if(.not. allocated(collocated_imager_info))  &
  allocate(collocated_imager_info(nrows_collocated_imager_info, &
           0:ncols_collocated_imager_info))
collocated_imager_info=0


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
    i_007001=0
    i_007024=0
    i_005021=0
    i_007025=0
    i_005022=0
    i_014046=0
    i_025140=0
    i_033060=0
      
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

    do ix=1,last
      if(kboxr(ix) == 001007) i_001007=ix
      if(kboxr(ix) == 002019 .AND. i_002019==0) i_002019=ix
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
      if(kboxr(ix) == 025140 .AND. i_025140 ==0) i_025140=ix
      if(kboxr(ix) == 033060) i_033060=ix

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

  iplatform=1
  if(i_001007 /= 0) then
    ibst=my_nint(vals(i_001007))
    write(csgn(i),'(i8)') ibst
    IF (ibst==3) THEN
      iplatform=2
    ENDIF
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
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
  if(i_005001 /= 0 .and. i_006001 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005001)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006001)        ! longitude
  elseif(i_005002 /= 0 .and. i_006002 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005002)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006002)        ! longitude
  else
    print*,'Latitude/Longitude is not found subtype=', ksec1(7)
    Lwrong_report=.true.

  ENDIF

  hdr(iobs,i_stalt) = vals(i_007001)    ! station height
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  hdr(iobs,i_sensor )= 16

  ii=i_025140
  size_of_csf = 0
  Channel_Scaling_Loop: do iy=1,Max_size_of_csf
     if (vals(ii) > MaxChans) EXIT Channel_Scaling_Loop
     size_of_csf = size_of_csf + 1
     start_channel(iy)=vals(ii)
     end_channel(iy)=vals(ii+1)
     channel_scale_factor(iy)=vals(ii+2)
     ii=ii+3
  end do Channel_Scaling_Loop
      
  if( ksec1(7) == 240 )then
    select case( my_nint(vals(i_002019)))
    case ( 221 )
!           iasi  8461 channels
      start=62
      f_start=f_001032+1
    case default
      print*,'Unexpected satellite instrument type subtype=', ksec1(7)
      Lwrong_report=.true.
    end select
  ENDIF



!     Loop through all levels
!     ------------------------

  entry_number=0
  ChannelLoop: do k=1,MaxChans !number_of_levels

    if( ksec1(7) == 240 )then

      select case( my_nint(vals(i_002019)))
      case ( 221 )
        inc=1
        start=start+2

      case default
      end select

    ENDIF

    B_index = 0

    do iy=start,start+inc
      do ix=1,size(B_list)
        ! Exit out of the channel loop if a satellite instrument descriptor is
        ! found (should be AVHRR)
        if(kboxr(iy) == 002019) Exit ChannelLoop
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 005042 ) i_005042=B_index(ix)
          if(B_list(ix) == 014046 ) i_014046=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

!   Check if channel number requested

    found=.false.
    do ix=1,I__number_of_channels
       
       if(nint(vals(i_005042)) == I__channels(ix)) then
          found=.true.
!         print*,'channel=',nint(vals(i_005042))
          exit
       end if
    end do

    if(.not. found) cycle

    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 014046)

!          Scaled iasi radiance
!          --------------------

        jobs=jobs+1
        entry_number=entry_number+1

!        val= g_rawra
        val= g_rawbt   ! Changed to BT as we are converting

       body(jobs,j_varno)  = val
        if(i_005042  /= 0) then
          body(jobs,j_vertco_type) = g_cha_number
        else
          print*,'There is no channel number as vertical coordinate subtype=', ksec1(7)
          Lwrong_report=.true.
        ENDIF

        br=i_014046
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
        body(jobs,j_obsvalue)=-nvind

        do iy=1,size_of_csf
           if(vals(i_005042) /= rvind) then
           chan = my_nint(vals(i_005042))
           if(chan >= start_channel(iy) .AND. &
                chan <= end_channel(iy)) then
              if(abs(vals(i_014046)-rvind) > eps .AND. vals(i_014046) > 0.) then
                 Radiance = vals(i_014046)/10**(channel_scale_factor(iy))
                 body(jobs,j_obsvalue) = Planck_Coeffs_2(chan) / &
                      (LOG(Planck_Coeffs_1(chan)/Radiance + 1._JPRB))
              end if
              exit
           end if
           end if
        end do


      case default


      end select

    ENDDO   ! 1 to number of variables

 ENDDO ChannelLoop   ! 1 to number of levels

found_imager=.false.

do iy=1,kbox
if(kboxr(iy) == 002019) then
   if(nint(vals(iy)) == 591) then
!     AVHRR/3 found
      found_imager=.true.
      exit
   end if
end if
end do

collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_num_clusters)        = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_max_cluster)         = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_vis)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_vis)          = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_ir)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir)          = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir2)          = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_largest_cluster_ir) = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_provider_qc)                = vals(i_033060)
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl1)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl2)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl3)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl4)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl5)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl6)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl7)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl1)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl2)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl3)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl4)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl5)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl6)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl7)           = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl1)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl2)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl3)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl4)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl5)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl6)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl7)            = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_fg_ir1)              = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_fg_ir2)              = rvind
collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_cloud_flag)          = rvind

if (found_imager) then

   cluster_fraction(:)=0.0
   max_cluster = 0
 
   ClusterLoop: do k=1,NumIMAGERClusters
    
      do while(kboxr(iy) /= 0025085) ! Find cluster fraction
         iy =iy + 1
      end do
      
      cluster_fraction(k)= vals(iy)

      if (cluster_fraction(k) > max_cluster) then
        imax_cluster = k 
        max_cluster=cluster_fraction(k)
      endif

      do ichan = 1,NumIMAGERChans
         
         if (nint(vals(iy+1)) /= ichan) then
            WRITE(*,*) 'Unexpected IMAGER channel number: ', ichan, &
                 nint(vals(iy+1))
            cluster_fraction(:)=0. ! Causes all IMAGER ODB variables to be RMDI
            EXIT ClusterLoop
         endif
         
         ! The value 5 below is a unit conversion:
         imager_mean(ichan,k)   = vals(iy+3)*10**(5.-vals(iy+2))
         imager_stddev(ichan,k) = vals(iy+5)*10**(5.-vals(iy+4))

         iy = iy + 5
      enddo

   enddo ClusterLoop
   
   IF (SUM(cluster_fraction(:)) > eps) THEN
      cluster_fraction(:) = cluster_fraction(:)/SUM(cluster_fraction(:))

      ! Count only non-zero-sized clusters. Those with zero size are
      ! outside the FOV.

      num_clusters = COUNT(cluster_fraction(:) > eps)

      do ichan=1,NumIMAGERChans
         if (ANY(ABS(imager_mean(ichan,:)) > 1.e10) .OR. &
              ANY(ABS(imager_stddev(ichan,:)) > 1.e10)) THEN
            total_imager_mean(ichan) = rvind
            total_imager_stddev(ichan) = rvind
         else
            sumsq = SUM(cluster_fraction(:)*(imager_stddev(ichan,:)**2 + &
                 imager_mean(ichan,:)**2 ))
            total_imager_mean(ichan) = &
                 SUM(cluster_fraction(:)*imager_mean(ichan,:))
            total_imager_stddev(ichan) = sumsq - total_imager_mean(ichan)**2
            if (total_imager_stddev(ichan) < 0.) THEN
               total_imager_stddev(ichan) = 0.0
            else
               total_imager_stddev(ichan) = SQRT(total_imager_stddev(ichan))
            endif
         endif
      end do


! Conversion from radiances to brightness temperatures

      do ichan=4,NumIMAGERChans

        if (total_imager_mean(ichan)>eps .and. total_imager_mean(ichan)<1.e10) then
          total_imager_mean_bt(ichan)=plcon2*IMAGER_Wavenumber(ichan,iplatform) / &
&           LOG(1.0 + (1.0e5*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3/total_imager_mean(ichan)) )
          total_imager_stddev_bt(ichan) = total_imager_stddev(ichan) * &
&          ( 1.0e5*plcon1 * plcon2 * IMAGER_Wavenumber(ichan,iplatform)**4 / &
&          ( total_imager_mean(ichan) * &
&           (total_imager_mean(ichan)+1.0e5*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3) * &
&          ( LOG ( 1.0 + 1.0e5*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3 / &
&            total_imager_mean(ichan) ) )**2) )
        else
          total_imager_mean_bt(ichan)=rvind
          total_imager_stddev_bt(ichan)=rvind
        endif

        do ii=1,NumIMAGERClusters

          if (imager_mean(ichan,ii)>eps .and. imager_mean(ichan,ii)<1.0e10) then
            imager_mean_bt(ichan,ii)=plcon2*IMAGER_Wavenumber(ichan,iplatform) / &
&             LOG(1.0 + (1.0e5*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3/imager_mean(ichan,ii)) )
            imager_stddev_bt(ichan,ii) = imager_stddev(ichan,ii) * &
&            ( 1.0e5*plcon1 * plcon2 * IMAGER_Wavenumber(ichan,iplatform)**4 / &
&            ( imager_mean(ichan,ii) * &
&             (imager_mean(ichan,ii)+1.0e5*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3) * &
&            ( LOG ( 1.0 + 1.0e5*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3 / &
&              imager_mean(ichan,ii) ) )**2) )
          else
            imager_mean_bt(ichan,ii)=rvind
            imager_stddev_bt(ichan,ii)=rvind
          endif

        enddo

      enddo


      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_num_clusters) = num_clusters
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_max_cluster) = MAXVAL(cluster_fraction(:))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_vis) = total_imager_mean(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_vis) = total_imager_stddev(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_ir) = total_imager_mean_bt(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir) = total_imager_stddev_bt(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir2) = total_imager_stddev_bt(6)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) = &
           & MAXVAL(imager_mean_bt(5,:),MASK=(imager_mean(5,:) < 1.e10))
      if (collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) > 1.e10) then
        collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) = rvind
      endif
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) = &
           & MINVAL(imager_mean_bt(5,:),MASK=((imager_mean(5,:) < 1.e10) &
           & .AND. (imager_mean(5,:) > 0.0)))
      if (collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) > 1.e10) then
        collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) = rvind
      endif
      if (imager_mean(5,imax_cluster) > 1.e10) then
         collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_largest_cluster_ir) = rvind
      else
         collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_largest_cluster_ir) = &
              imager_mean_bt(5,imax_cluster)
      end if


! Sorting according to descending fractional coverage

      do k=1,NumIMAGERClusters
        i_cluster_size_order(k)=k
      enddo

      do k=1,NumIMAGERClusters-1
        do j=k+1,NumIMAGERClusters
          if (cluster_fraction(j)>cluster_fraction(k)) then
            r_dummy=cluster_fraction(j)
            cluster_fraction(j)=cluster_fraction(k)
            cluster_fraction(k)=r_dummy
            ii=i_cluster_size_order(j)
            i_cluster_size_order(j)=i_cluster_size_order(k)
            i_cluster_size_order(k)=ii
          endif
        enddo
      enddo


      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl1) = &
&       imager_mean_bt(5,i_cluster_size_order(1))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl2) = &
&       imager_mean_bt(5,i_cluster_size_order(2))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl3) = &
&       imager_mean_bt(5,i_cluster_size_order(3))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl4) = &
&       imager_mean_bt(5,i_cluster_size_order(4))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl5) = &
&       imager_mean_bt(5,i_cluster_size_order(5))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl6) = &
&       imager_mean_bt(5,i_cluster_size_order(6))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl7) = &
&       imager_mean_bt(5,i_cluster_size_order(7))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl1) = &
&       imager_mean_bt(6,i_cluster_size_order(1))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl2) = &
&       imager_mean_bt(6,i_cluster_size_order(2))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl3) = &
&       imager_mean_bt(6,i_cluster_size_order(3))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl4) = &
&       imager_mean_bt(6,i_cluster_size_order(4))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl5) = &
&       imager_mean_bt(6,i_cluster_size_order(5))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl6) = &
&       imager_mean_bt(6,i_cluster_size_order(6))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl7) = &
&       imager_mean_bt(6,i_cluster_size_order(7))

      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl1) = &
&       cluster_fraction(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl2) = &
&       cluster_fraction(2)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl3) = &
&       cluster_fraction(3)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl4) = &
&       cluster_fraction(4)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl5) = &
&       cluster_fraction(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl6) = &
&       cluster_fraction(6)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl7) = &
&       cluster_fraction(7)

   END IF

end if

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
  sat(iobs,k_zenith)         =vals(i_007024)
  sat(iobs,k_azimuth)=vals(i_005021)
  sat(iobs,k_solar_zenith)   =vals(i_007025)
  sat(iobs,k_solar_azimuth)  =vals(i_005022)

  if(i == 1 ) then
    rad_offset=rad_offset
    sat(iobs,k_rad             ) = rad_offset
    sat(iobs,k_rad+1           ) = 1
    rad(iobs,idx_rad%r_collocated_imager_info    ) = collocated_imager_info_offset
    rad(iobs,idx_rad%r_collocated_imager_info+1  ) = 1
  else
    rad_offset=rad_offset+1
    sat(iobs,k_rad             ) = rad_offset
    sat(iobs,k_rad+1           ) = 1
    collocated_imager_info_offset=collocated_imager_info_offset+1
    rad(iobs,idx_rad%r_collocated_imager_info    ) = collocated_imager_info_offset
    rad(iobs,idx_rad%r_collocated_imager_info+1  ) = 1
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

  rad(iobs, idx_rad%r_scanline)          =vals(i_005041)
  rad(iobs, idx_rad%r_scanpos)           =vals(i_005043)
  rad(iobs, idx_rad%r_orbit)             =nvind    !missing
  rad(iobs, idx_rad%r_typesurf)          =nvind    !missing
  rad(iobs, idx_rad%r_cldcover)          =-nvind    !missing

ENDDO   ! 1 to number of subsets

!   Thinning and QC
!   -------------------





!   Write data into ODB
!   -------------------



if( iobs /=0 ) then

  where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
    hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
  ENDWHERE

  if (pool_number == 10) write(50,*) hdr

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
    deallocate(collocated_imager_info)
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

  where( collocated_imager_info(1:nrows_collocated_imager_info,1:ncols_collocated_imager_info) == rvind)
    collocated_imager_info(1:nrows_collocated_imager_info,1:ncols_collocated_imager_info)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@collocated_imager_information', collocated_imager_info, nrows_collocated_imager_info, poolno=pool_number)
  deallocate(collocated_imager_info)


 endif
else
  deallocate(hdr)
  deallocate(errstat)
  deallocate(body)
  deallocate(sat)
  deallocate(collocated_imager_info)
  deallocate(rad)
ENDIF

close(50)
close(51)

if (Lunknown_reportype) close(88)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_IASI',1,ZHOOK_HANDLE)

end subroutine bufr2odb_iasi
