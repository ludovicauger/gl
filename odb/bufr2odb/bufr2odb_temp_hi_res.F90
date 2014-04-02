subroutine bufr2odb_temp_hi_res(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK



!**** *bufr2odb_temp_hi_res*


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
INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: conv(:,:)
REAL(KIND=JPRB), allocatable :: conv_body(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_convbody, ncols_convbody
INTEGER(KIND=JPIM) :: nrows_conv, ncols_conv
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat

!   Local variable

REAL(KIND=JPRB)     , parameter    :: zeps=1.0E-6_JPRB
REAL(KIND=JPRB)     , parameter    :: g=9.80665_JPRB

INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst, ios
INTEGER(KIND=JPIM)                 :: ind_008024,ind_222000
INTEGER(KIND=JPIM)                 :: ind_pressure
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
INTEGER(KIND=JPIM)                 :: izz, iz, last
integer(kind=jpim)                 :: kout, igroupid, isatid, &
                      & ibufrtype,isubtype,iobstype,icodetype,isensor,ireportype,isatinst
CHARACTER(LEN=4)                   :: c_up_no

INTEGER(KIND=JPIM)                                :: i_001011, i_001001, i_001002, i_001194
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_011001, i_011002, i_012101, i_012103
INTEGER(KIND=JPIM)                                :: i_010009, i_008042
INTEGER(KIND=JPIM)                                :: i_007004, i_007007
INTEGER(KIND=JPIM)                                :: i_002011, i_002012

!------------------------------------------------------------------------------------------------
! used for analysis variables

! used for departures

! Used in errstat table

! Used in summary quality control

! Used in quality control

!----------------------------------------------------------------------------------------------

INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 7)                 :: B_index
INTEGER(KIND=JPIM), dimension( 7)                 :: B_list=(/007004, &
 & 011001, 011002, 008042, 010009, 012101, 012103/) 

INTEGER(KIND=JPIM)                                :: br, b_surface, b_sign_w, b_sign_t
INTEGER(KIND=JPIM)                                :: b_trop, b_maxw, b_std

INTEGER(KIND=JPIM)                                :: ival,skip,width,irval
INTEGER(KIND=JPIM)                                :: body_offset, length, errstat_offset
INTEGER(KIND=JPIM)                                :: conv_offset, convbody_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc,f_start, f_inc

character(len=256), dimension(:), allocatable     :: csgn

INTEGER(KIND=JPIM)                                :: b2o_f008042
REAL(KIND=JPRB)                                   :: p

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr

REAL(KIND=JPRB)                                   :: ZHOOK_HANDLE

LOGICAL                                           :: Lwrong_report, Lunknown_reportype

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_TEMP_HI_RES',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

iobs=0
jobs=0
ibufr=0

Lwrong_report = .false. ! we assume all reports are correct
Lunknown_reportype=.false.
ibufrtype = nvind
isubtype = nvind
iobstype = nvind
icodetype = nvind
isensor = nvind
isatinst = nvind
isatid = nvind

!CALL BUPRQ(0,1,0)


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
   
if(ksec1(7) >= 91 .and. ksec1(7) <= 92 ) then
  number_of_variables=5
else
  number_of_variables= 9  
ENDIF


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ktdexl == 0) then
  print*,' Empty report. Skip it.'
  print*,' KSEC1 follows'
  print*,ksec1
  print*,' KSEC2 follows'
  print*,ksec2
  print*,' KSEC3 follows'
  print*,ksec3
 go to 900
endif

if(ierr /= 0) call bexit(2)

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

rc = ODB_getsize(h, '@conv', nrows_conv, ncols_conv,poolno=pool_number)
!   write(0,*) 'No. of columns in "conv"-table : ',ncols_conv
!   write(0,*) 'No. of rows    in "conv"-table : ',nrows_conv

rc = ODB_getsize(h, '@conv_body', nrows_convbody, ncols_convbody,poolno=pool_number)
!   write(0,*) 'No. of columns in "conv_body"-table : ',ncols_convbody
!   write(0,*) 'No. of rows    in "conv_body"-table : ',nrows_convbody

rc = ODB_getsize(h, '@body', nrows_body, ncols_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "body"-table: ',ncols_body
!   write(0,*) 'No. of rows    in "body"-table: ',nrows_body


body_offset=nrows_body
convbody_offset=nrows_convbody
conv_offset=nrows_conv
sequence_number=nrows_hdr
errstat_offset=nrows_errstat

number_of_levels=values(29)

!-- Create poolno=pool_number

!-- hdr

number_of_subsets=ksec3(3)
nrows_hdr =number_of_subsets  ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_conv =number_of_subsets  ! number of possitions or times = number of sub-sets

if(.not. allocated(conv))  allocate(conv(nrows_conv, 0:ncols_conv))
conv(1:nrows_conv, 1:ncols_conv)=-nvind


nrows_convbody=number_of_variables*number_of_levels*number_of_subsets  ! redefine nrows_body to numbers
!                                                              of variables * number of levels

if(.not. allocated(conv_body)) allocate(conv_body(nrows_convbody, 0:ncols_convbody))
conv_body(1:nrows_convbody, 1:ncols_convbody)=0

nrows_body=number_of_variables*number_of_levels*number_of_subsets  ! redefine nrows_body to numbers
!                                                              of variables * number of levels

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_levels*number_of_subsets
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
! call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)

  iobs=iobs+1
  sequence_number=sequence_number+1

!     Fill in hdr

    !--  Fill in body

  if( i == 1 ) then

    i_001011=0
    i_001194=0
    i_001001=0
    i_001002=0
    i_002011=0
    i_002012=0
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
    i_007004=0
    i_007007=0
    i_010009=0
    i_012101=0
    i_008042=0
      
!   analysis variables

!   summary qc

!   qc

    do ix=1,kbox
      if(kboxr(ix) ==001032) then
         ik=ix
         exit
      end if
    ENDDO

    last=kbox

    do ix=1,last !kbox
      if(kboxr(ix) == 001001) i_001001=ix
      if(kboxr(ix) == 001002) i_001002=ix
      if(kboxr(ix) == 001011) i_001011=ix
      if(kboxr(ix) == 001194) i_001194=ix
      if(kboxr(ix) == 002011) i_002011=ix
      if(kboxr(ix) == 002012) i_002012=ix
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


!       verical coordinates

      if(kboxr(ix) == 007007) i_007007=ix         ! Station height


    ENDDO

    B_index = 0

    do iy=1,kbox
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) B_index(ix)=iy
      ENDDO
    ENDDO

  ENDIF

  if(i_001001 /= 0) then
!        Check for missing block and station number
    if(abs(vals(i_001001)-rvind) < zeps .or. abs(vals(i_001002)-rvind) < zeps) then
      if(i_001011 /= 0) then
        ibst=my_nint(vals(i_001011))/1000
        csgn(i)=cvals(ibst)
      else
        print*,'Missing block or station number found.'
        print*,'This observation is skipped.'
        deallocate(body)
        deallocate(errstat)
        deallocate(conv)
        deallocate(conv_body)
        deallocate(hdr)
        go to 900
      endif
    elseif(vals(i_001001) > 99. .or. vals(i_001002) > 999.) then
      print*,'Block/station number greater than 99/999'
      print*,'This observation is skipped.'
      deallocate(body)
      deallocate(errstat)
      deallocate(conv)
      deallocate(conv_body)
      deallocate(hdr)
      go to 900
    ELSE
      ibst=my_nint(vals(i_001001)*1000+vals(i_001002))
      write(csgn(i),'(i5.5)',iostat=ios) ibst
      if(ios /= 0 ) then
        print*,'Wrong ident. Observation skipped.'
        deallocate(body)
        deallocate(errstat)
        deallocate(hdr)
        deallocate(conv)
        deallocate(conv_body)
        go to 900
      ENDIF
    ENDIF
  elseif(i_001011 /= 0) then
    ibst=my_nint(vals(i_001011))/1000
    csgn(i)=cvals(ibst)
  elseif(i_001194 /=0) then
    ibst=my_nint(vals(i_001194))/1000
    csgn(i)=cvals(ibst)
  ENDIF


  if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
    idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
  else
    print*,'Date not complete subtype=', ksec1(7)
    Lwrong_report=.true.
  ENDIF

  if(i_004004 /= 0 .and. i_004005 /= 0 .and. i_004006 /=0) then
    if(abs(vals(i_004006)-rvind) < zeps) then
      itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100
   else
      itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100+my_nint(vals(i_004006))
   endif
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


  number_of_levels=vals(35)

  hdr(iobs,i_subtype) = ksec1(7)                         ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)                         ! bufr_type
  hdr(iobs,i_date)    = idate                            ! date
  hdr(iobs,i_time)    = itime                            ! time
  hdr(iobs,i_rdbflag) = irval                            ! reports flags
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)      ! statid
  if(i_005001 /= 0 .and. i_006001 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005001)                ! latitude
    hdr(iobs,i_lon)     = vals(i_006001)                ! longitude
  elseif(i_005002 /= 0 .and. i_006002 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005002)                ! latitude
    hdr(iobs,i_lon)     = vals(i_006002)                ! longitude
  else
    print*,'Latitude/Longitude not found subtype=', ksec1(7)
    Lwrong_report=.true.
  ENDIF
  hdr(iobs,i_stalt) = vals(i_007007)                     ! station height
  hdr(iobs,i_numlev)  = number_of_levels                 ! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number                  ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  conv(iobs,idx_conv%n_anemoht)= -nvind 
  conv(iobs,idx_conv%n_sonde_type)= vals(i_002011)
  conv(iobs,idx_conv%n_baroht)= -nvind

!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     call buf2cmat_new(kout,ibufrtype, isubtype, iobstype, icodetype) 
     isensor = nvind
     isatid = nvind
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

  start=26

!     Loop through all levels

  entry_number=0
  do k=1,number_of_levels

    inc  =9
    start=start+10

    B_index = 0

    do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 007004 ) i_007004=B_index(ix)
          if(B_list(ix) == 008042 ) i_008042=B_index(ix)
          if(B_list(ix) == 010009 ) i_010009=B_index(ix)
          if(B_list(ix) == 012101 ) i_012101=B_index(ix)
          if(B_list(ix) == 012103 ) i_012103=B_index(ix)
          if(B_list(ix) == 011001 ) i_011001=B_index(ix)
          if(B_list(ix) == 011002 ) i_011002=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 011001)

!          Wind direction
!          --------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_dd
        body(jobs,j_varno)  = val
        if(i_007004  /= 0) then
          body(jobs,j_vertco_type) = g_pressure
          br=i_007004
        else
          print*,'There is no pressure vertical coordinate subtype=', ksec1(7)
          Lwrong_report=.true.
        ENDIF

        ival=0
        irval=0
        skip=27
        width=2

        call sbyte(irval,ival,skip,width)


        ival=0
        skip=12
        width=2
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007004 /= 0) then
          body(jobs,j_press)=vals(i_007004)
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_011001)

        ival=0
        irval=0
        if(abs(vals(i_008042)-rvind) < zeps) then
           conv_body(jobs,idx_conv_body%n_level)= 0
        else
           ival = vals(i_008042)
           if(abs(vals(i_007004)- rvind) < zeps) then
             if(abs(vals(i_010009)-rvind)< zeps) then
                conv_body(jobs,idx_conv_body%n_level)=0
             else
               conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
             end if
           else
             conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
           end if
        ENDIF


!          Wind speed
!          ----------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_ff

        body(jobs,j_varno)  = val
        if(i_007004  /= 0) then
          body(jobs,j_vertco_type) = g_pressure
        ENDIF

        ival=0
        irval=0
        skip=27
        width=2
        call sbyte(irval,ival,skip,width)


        ival=0
        skip=12
        width=2
        irval=0
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007004 /= 0) then
          body(jobs,j_press)=vals(i_007004)
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_011002)
        irval=0


        if(abs(vals(i_008042)-rvind) < zeps) then
          conv_body(jobs,idx_conv_body%n_level)= 0
        else
           ival = vals(i_008042)
           if(abs(vals(i_007004)- rvind) < zeps) then
             if(abs(vals(i_010009)-rvind)< zeps) then
               conv_body(jobs,idx_conv_body%n_level)=0
             else
               conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
             end if
           else
            conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
           end if
        ENDIF

!          u - wind component  - reserve space
!          -----------------------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_u

        body(jobs,j_varno)  = val
        if(i_007004  /= 0) then
          body(jobs,j_vertco_type) = g_pressure
        ENDIF

        ival=0
        irval=0
        skip=27
        width=2

        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007004 /= 0) then
          body(jobs,j_press)=vals(i_007004)
        ENDIF

        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=-nvind

        irval=0

        if(abs(vals(i_008042)-rvind) < zeps) then
           conv_body(jobs,idx_conv_body%n_level)= 0
        else
           ival = vals(i_008042)
           if(abs(vals(i_007004)- rvind) < zeps) then
             if(abs(vals(i_010009)-rvind)< zeps) then
                conv_body(jobs,idx_conv_body%n_level)= 0
             else
                conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
             end if
           else
             conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
           end if
        ENDIF

1001    continue

!          v - wind component
!          ------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_v

        body(jobs,j_varno)  = val
        if(i_007004  /= 0) then
          body(jobs,j_vertco_type) = g_pressure
        ENDIF

        ival=0
        irval=0
        skip=27
        width=2

        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007004 /= 0) then
          body(jobs,j_press)=vals(i_007004)
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=-nvind

        irval=0
        if(abs(vals(i_008042)-rvind) < zeps) then
           conv_body(jobs,idx_conv_body%n_level)= 0
        else
           ival = vals(i_008042)
           if(abs(vals(i_007004)- rvind) < zeps) then
             if(abs(vals(i_010009)-rvind)< zeps) then
                conv_body(jobs,idx_conv_body%n_level)=0
             else
                conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
             end if
           else
             conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
           end if
        ENDIF


1002    continue

      case( 012101)

        if(ksec1(7) /= 91 .and. ksec1(7) /= 92) then

!          Temperature
!          -----------

          jobs=jobs+1
          entry_number=entry_number+1

          val= g_t

          body(jobs,j_varno)  = val
          if(i_007004  /= 0) then
            body(jobs,j_vertco_type) = g_pressure
          ENDIF

          ival=0
          irval=0
          skip=27
          width=2
          call sbyte(irval,ival,skip,width)


          ival=0
          skip=12
          width=2
          call sbyte(irval,ival,skip,width)

          body(jobs,j_rdbflag)=irval
          body(jobs,j_entryno)=entry_number
          if(i_007004 /= 0) then
            body(jobs,j_press)=vals(i_007004)
          ENDIF

          body(jobs,j_press_rl)=-nvind
          body(jobs,j_obsvalue)=vals(i_012101)


          ival=0
          irval=0

          if(abs(vals(i_008042)-rvind) < zeps) then
             conv_body(jobs,idx_conv_body%n_level)= 0
          else
             ival = vals(i_008042)
             if(abs(vals(i_007004)- rvind) < zeps) then
               if(abs(vals(i_010009)-rvind)< zeps) then
                  conv_body(jobs,idx_conv_body%n_level)=0
               else
                  conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
               end if
             else
               conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
             end if
          ENDIF


1003      continue

        ENDIF

  
      case( 012103)

        if(ksec1(7) /= 91 .and. ksec1(7) /= 92) then

!          Dew point Temperature
!          -----------

          jobs=jobs+1
          entry_number=entry_number+1

          val= g_td

          body(jobs,j_varno)  = val
          if(i_007004  /= 0) then
            body(jobs,j_vertco_type) = g_pressure
          ENDIF

          ival=0
          irval=0
          skip=27
          width=2

          call sbyte(irval,ival,skip,width)


          ival=0
          skip=12
          width=2
          call sbyte(irval,ival,skip,width)

          body(jobs,j_rdbflag)=irval
          body(jobs,j_entryno)=entry_number
          if(i_007004 /= 0) then
            body(jobs,j_press)=vals(i_007004)
          ENDIF

          body(jobs,j_press_rl)=-nvind
          body(jobs,j_obsvalue)=vals(i_012103)

          irval=0
          if(abs(vals(i_008042)-rvind) < zeps) then
             conv_body(jobs,idx_conv_body%n_level)= 0
          else
             ival = vals(i_008042)
             if(abs(vals(i_007004)- rvind) < zeps) then
               if(abs(vals(i_010009)-rvind)< zeps) then
                  conv_body(jobs,idx_conv_body%n_level)=0
               else
                 conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
               end if
             else
               conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
             end if
          ENDIF


        END IF



!          Relative humudity



          jobs=jobs+1
          entry_number=entry_number+1

          val= g_rh

          body(jobs,j_varno)  = val
          if(i_007004  /= 0) then
            body(jobs,j_vertco_type) = g_pressure
          ENDIF

          ival=0
          irval=0
          skip=27
          width=2

          call sbyte(irval,ival,skip,width)

          body(jobs,j_rdbflag)=irval
          body(jobs,j_entryno)=entry_number
          if(i_007004 /= 0) then
            body(jobs,j_press)=vals(i_007004)
          ENDIF

          body(jobs,j_press_rl)=-nvind
          body(jobs,j_obsvalue)=-nvind
          ival=0
          irval=0

          if(abs(vals(i_008042)-rvind) < zeps) then
             conv_body(jobs,idx_conv_body%n_level)= 0
          else
             if(abs(vals(i_007004)- rvind) < zeps) then
               if(abs(vals(i_010009)-rvind)< zeps) then
                  conv_body(jobs,idx_conv_body%n_level)= 0
               else
                  conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
               end if
             else
               conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
             end if
          ENDIF


1004      continue

!          Specific humidity reserved space
!          --------------------------------

          jobs=jobs+1
          entry_number=entry_number+1

          val= g_q

          body(jobs,j_varno)  = val
          if(i_007004  /= 0) then
            body(jobs,j_vertco_type) = g_pressure
          ENDIF

          ival=0
          irval=0
          skip=27
          width=2

          call sbyte(irval,ival,skip,width)

          body(jobs,j_rdbflag)=irval
          body(jobs,j_entryno)=entry_number
          if(i_007004 /= 0) then
            body(jobs,j_press)=vals(i_007004)
          ENDIF

          body(jobs,j_press_rl)=-nvind
          body(jobs,j_obsvalue)=-nvind

          ival=0
          irval=0
          if(abs(vals(i_008042)-rvind) < zeps) then
             conv_body(jobs,idx_conv_body%n_level)= 0
          else
             ival = vals(i_008042)
             if(abs(vals(i_007004)- rvind) < zeps) then
               if(abs(vals(i_010009)-rvind)< zeps) then
                  conv_body(jobs,idx_conv_body%n_level)= 0
               else
                  conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
               end if
             else
               conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
             end if
          ENDIF


1005      continue

      case( 010009)

!       Geopotential
!       -----------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_z

        body(jobs,j_varno)  = val
        if(i_007004  /= 0) then
          body(jobs,j_vertco_type) = g_pressure
        ENDIF

        ival=0
        irval=0
        skip=27
        width=2

        call sbyte(irval,ival,skip,width)

        ival=0
        skip=12
        width=2
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007004 /= 0) then
          body(jobs,j_press)=vals(i_007004)
        ENDIF

        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_010009)
        ival=0
        irval=0
        if(abs(vals(i_008042)-rvind) < zeps) then
           conv_body(jobs,idx_conv_body%n_level)= 0
        else
           ival = vals(i_008042)
           if(abs(vals(i_007004)- rvind) < zeps) then
             if(abs(vals(i_010009)-rvind)< zeps) then
                conv_body(jobs,idx_conv_body%n_level)= 0
             else
                conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(100.0_JPRB*p(vals(i_010009)/g),ival )
             end if
           else
             conv_body(jobs,idx_conv_body%n_level)=b2o_f008042(vals(i_007004),ival)
           end if
        ENDIF


1006    continue

      case default


      end select

    ENDDO   ! 1 to number of variables

  ENDDO   ! 1 to number of levels


!     Update body length

  if(i == 1) then
    body_offset=body_offset
    convbody_offset=convbody_offset
    conv_offset=conv_offset
    errstat_offset=errstat_offset

    length=number_of_variables*number_of_levels

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_conv  )=conv_offset
    hdr(iobs,i_conv+1)=1

    conv(iobs,idx_conv%n_conv_body  )=convbody_offset
    conv(iobs,idx_conv%n_conv_body+1)=length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  else
    length=number_of_variables*number_of_levels

    body_offset=body_offset+length
    convbody_offset=convbody_offset+length
    conv_offset=conv_offset+1
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    hdr(iobs,i_conv  )=conv_offset
    hdr(iobs,i_conv+1)=1

    conv(iobs,idx_conv%n_conv_body  )=convbody_offset
    conv(iobs,idx_conv%n_conv_body+1)=length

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
  deallocate(conv)
  deallocate(conv_body)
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
  deallocate(errstat)

  where (conv(1:nrows_conv,1:ncols_conv) == rvind)
    conv(1:nrows_conv,1:ncols_conv)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@conv', conv, nrows_conv, poolno=pool_number)
  deallocate(conv)

  where (conv_body(1:nrows_convbody,1:ncols_convbody) == rvind)
    conv_body(1:nrows_convbody,1:ncols_convbody)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@conv_body', conv_body, nrows_convbody, poolno=pool_number)
  deallocate(conv_body)


endif

900 continue

if(allocated(csgn)) deallocate(csgn)

if (Lunknown_reportype) close(88)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_TEMP_HI_RES',1,ZHOOK_HANDLE)

end subroutine bufr2odb_temp_hi_res
