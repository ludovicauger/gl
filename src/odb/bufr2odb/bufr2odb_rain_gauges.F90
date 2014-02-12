subroutine bufr2odb_rain_gauges(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_rain_gauges*


!     Purpose.
!     --------

!           Load bufr rain gauges into ODB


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

!          M. Dragosavac    *ECMWF*      2009/01/23 


!     Modifications.
!     --------------

!          P. Lopez, ECMWF, August 2012 : Changed for rain gauge assimilation.

!---------------------------------------------------------------------------

USE odb_module
USE bufr_module
USE init_module
USE varindex_module
USE getval_module

implicit none
INTERFACE
#include "map_reportype.h"
END INTERFACE


!-- ODB variable

character(len=10) :: dbase = 'ECMA'
INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat


!   Local variable


REAL(KIND=JPRB), parameter         :: eps=1.0E-6_JPRB
INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy,jj
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst, ios
INTEGER(KIND=JPIM)                 :: ik
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw
INTEGER(KIND=JPIM)                 :: iret
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime
integer(kind=jpim)                 :: kout, igroupid, isatid, &
                                    & ibufrtype,isubtype,iobstype,icodetype, &
                                    & isensor,ireportype,isatinst



INTEGER(KIND=JPIM)                                :: i_001220, i_001015
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_007001, i_021036, i_033003
INTEGER(KIND=JPIM)                                :: i_013211, i_013021, i_001001
    



INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension(4)                 :: B_index
INTEGER(KIND=JPIM), dimension(4)                 :: B_list=(/021036,013211,013021,033003/)
INTEGER(KIND=JPIM)                                :: br
INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,ksec17
INTEGER(KIND=JPIM)                                :: body_offset, length, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start
INTEGER(KIND=JPIM)                                :: time_period
INTEGER(KIND=JPIM)                                :: iacclen

character(len=256), dimension(:), allocatable     :: csgn
character(len=20)                                 :: csource

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB)                                    :: ZHOOK_HANDLE

LOGICAL                                           :: Lwrong_report, Lunknown_reportype

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_rain_gauges',0,ZHOOK_HANDLE)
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

number_of_variables=2


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) then
  print*,'busel error :',ierr
  call bexit(2)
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


body_offset=nrows_body
sequence_number=nrows_hdr
errstat_offset=nrows_errstat


!-- Create poolno=pool_number

!-- hdr

number_of_subsets=ksec3(3)
nrows_hdr =number_of_subsets  ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=number_of_variables*number_of_subsets  ! redefine nrows_body to numbers of variables

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=-nvind


!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------



do i=1,ksec3(3)   !  1 to number of subsets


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


    i_001220=0
    i_001015=0
    i_004001=0
    i_004002=0
    i_004003=0
    i_004004=0
    i_004005=0
    i_005001=0
    i_006001=0
    i_005002=0
    i_006002=0
    i_007001=0
    i_021036=0
    i_033003=0
    i_013211=0
    i_013021=0
    i_001001=0

    do ix=1,kbox 
      if(kboxr(ix) == 001220) i_001220=ix
      if(kboxr(ix) == 001015) i_001015=ix
      if(kboxr(ix) == 004001) i_004001=ix
      if(kboxr(ix) == 004002) i_004002=ix
      if(kboxr(ix) == 004003) i_004003=ix
      if(kboxr(ix) == 004004) i_004004=ix
      if(kboxr(ix) == 004005) i_004005=ix
      if(kboxr(ix) == 005001) i_005001=ix
      if(kboxr(ix) == 006001) i_006001=ix
      if(kboxr(ix) == 005002) i_005002=ix
      if(kboxr(ix) == 006002) i_006002=ix
      if(kboxr(ix) == 001001) i_001001=ix
   

!          vertical coordinates

      if(kboxr(ix) == 007001) i_007001=ix         ! Height or altitude
    ENDDO

    B_index = 0

    do iy=1,kbox 
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix) .AND. B_index(ix) == 0) B_index(ix)=iy
      ENDDO
    ENDDO

  ENDIF

  if(i_001015 /= 0) then
    ibst=my_nint(vals(i_001015))/1000
    csgn(i)=cvals(ibst)
  ENDIF
  if(i_001220 /= 0) then
    ibst=my_nint(vals(i_001220))/1000
    csource=cvals(ibst)(1:8)
  ENDIF



  if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
    idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
  else
    print*,'Date not complete.'
    call bexit(2)
  ENDIF

  if(i_004004 /= 0 .and. i_004005 /= 0) then
    itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100
  else
    print*,'Time not complete'
    call bexit(2)
  ENDIF


!     qc latitude

  if(i_005001 /= 0 ) then
    br=i_005001
  elseif(i_005002 /= 0 ) then
    br=i_005002
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF
  ival=0
  irval=0
! if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
! if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
! if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
! if(vals(br+klen) <= 23) ival= 3
  skip=27
  width=2
  call sbyte(irval,ival,skip,width)

!     qc longitude

  if(i_006001 /= 0 ) then
    br=i_006001
  elseif(i_006002 /= 0 ) then
    br=i_006002
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF

  ival=0
! if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
! if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
! if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
! if(vals(br+klen) <= 23) ival= 3
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)

!     qc station height

  br=i_007001
  ival=0
! if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
! if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
! if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
! if(vals(br+klen) <= 23) ival= 3

  skip=3
  width=2
  call sbyte(irval,ival,skip,width)

!     qc date/time

  ival=0

  skip=9
  width=2
  call sbyte(irval,ival,skip,width)

  ival=0

  skip=15
  width=2
  call sbyte(irval,ival,skip,width)


  
  ksec17= ksec1(7)

  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  hdr(iobs,i_distribtype) = 1           ! distribtype@hdr set to 1 to distribute on model grid
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_source)  = transfer(csource,str_real8)      ! rain gauge network name
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)      ! statid
  if(i_005001 /= 0 .and. i_006001 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005001)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006001)        ! longitude
  elseif(i_005002 /= 0 .and. i_006002 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005002)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006002)        ! longitude
  else
    print*,'Latitude/Longitude not found'
    call bexit(2)
  ENDIF
  hdr(iobs,i_numlev)  = 1               ! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  if(i_007001 /= 0 ) then
    hdr(iobs,i_stalt)=vals(i_007001)      ! station height
  else
    hdr(iobs,i_stalt)=0.0_JPRB
  ENDIF

!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     iobstype = 17
     icodetype = 3
     isensor = nvind
     isatid = nvind
!*AF set other MARS keys
     ireportype = -nvind
     igroupid = -nvind
! Rain gauge accumulation length (in seconds).
     iacclen = int(vals(i_001001)) * 3600
     call map_reportype(igroupid, isatid, &
                      & ibufrtype,isubtype,iobstype,icodetype,isensor,ireportype,isatinst, &
                      & accumulation_length=iacclen)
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


  entry_number=0

  do j=1,size(B_list)

    if(B_index(j) == 0) cycle


    select case( B_list(j))


    case( 021036)

!          Radar rain rates in m/s
!          -----------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_prc

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
!     if( br /= 0) then
!       if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
!       if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
!       if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
!       if(vals(br+klen) <= 23) ival= 3
!     ENDIF

      call sbyte(irval,ival,skip,width)

      br=B_list(j)
      ival=0
!     if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
!     if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
!     if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
!     if(vals(br+klen) <= 23) ival= 3


      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
      else
        body(jobs,j_press)=0.0_JPRB
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(B_index(j))


!     Add ln (RR(mm/h) + repslog) ; repslog = 1.0 

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_lnprc

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
!     if( br /= 0) then
!       if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
!       if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
!       if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
!       if(vals(br+klen) <= 23) ival= 3
!     ENDIF

      call sbyte(irval,ival,skip,width)

      br=B_list(j)
      ival=0
!     if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
!     if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
!     if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
!     if(vals(br+klen) <= 23) ival= 3


      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
      else
        body(jobs,j_press)=0.0_JPRB
      ENDIF
      body(jobs,j_press_rl)=-nvind

      if(dabs(vals(B_index(j))-rvind)/rvind >  eps) then
         body(jobs,j_obsvalue)=DLOG(vals(B_index(j))*3.6_JPRB*1.0D6+1.0_JPRB)
      else
         body(jobs,j_obsvalue)= -nvind
      end if
         
!       Rain gauge wind-induced bias correction (in RR space).
!LOP    Unit is mm/h to avoid current encoding precision issue on Mars ODB.
      body(jobs,j_wdeff_bcorr) = vals(B_index(j+2))*3.6_JPRB*1.0D6

!     Rain gauge representativity error.
      errstat(jobs, m_repres_error) = vals(B_index(j+1))

    case default


    end select

  ENDDO   ! 1 to number of variables


!     Update body length

  if(i == 1) then
    body_offset=body_offset
    errstat_offset=errstat_offset

    length=number_of_variables

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  else
    length=number_of_variables
    body_offset=body_offset+length
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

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

endif

if (Lunknown_reportype) close(88)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_rain_gauges',1,ZHOOK_HANDLE)

end subroutine bufr2odb_rain_gauges
