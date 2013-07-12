subroutine odb2bufr_qc_206(output_unit,error)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *odb2bufr_qc_206*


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
USE odbaccess_module
USE odb2bufr_varindex_module

implicit none

INTEGER(KIND=JPIM) , intent(inout)    :: output_unit
INTEGER(KIND=JPIM) , intent(inout)    :: error

!---------------------------------------------------------------------------
INTEGER(KIND=JPIM)                  :: year,iyear
INTEGER(KIND=JPIM)                  :: month
INTEGER(KIND=JPIM)                  :: day
INTEGER(KIND=JPIM)                  :: hour
INTEGER(KIND=JPIM)                  :: minute
INTEGER(KIND=JPIM)                  :: second
INTEGER(KIND=JPIM)                  :: no_elements
REAL(KIND=JPRB)                     :: latitude
REAL(KIND=JPRB)                     :: longitude
REAL(KIND=JPRB)                     :: statalt
INTEGER(KIND=JPIM)                  :: reminder
INTEGER(KIND=JPIM)                  :: datum
INTEGER(KIND=JPIM)                  :: time
INTEGER(KIND=JPIM), parameter       :: template_len=40
INTEGER(KIND=JPIM), dimension(template_len)  :: template
INTEGER(KIND=JPIM), dimension(template_len)  :: templateidx
INTEGER(KIND=JPIM)                  :: iptsub
INTEGER(KIND=JPIM)                  :: kel
INTEGER(KIND=JPIM)                  :: kdleng
INTEGER(KIND=JPIM)                  :: station_o
character(len=8)           :: yident
INTEGER(KIND=JPIM)                  :: first
INTEGER(KIND=JPIM)                  :: ival
INTEGER(KIND=JPIM)                  :: i_001007, i_004001, i_004002
INTEGER(KIND=JPIM)                  :: i_004003, i_004004, i_004005, i_005001
INTEGER(KIND=JPIM)                  :: i_006001, i_007004, i_015020, i_013098, i_012101
INTEGER(KIND=JPIM)                  :: i_222000, i_236000, i_031031, i_001031
INTEGER(KIND=JPIM)                  :: i_001032, i_033yyy, i_033210, i_031002
INTEGER(KIND=JPIM)                  :: i_033211, i_031001
INTEGER(KIND=JPIM)                  :: i_033yyyold, i_007004old, i_015020old, i_013098old, i_012101old
INTEGER(KIND=JPIM)                  :: i_033209, i_033208, i_033207, i_033206
INTEGER(KIND=JPIM)                  :: i_033205, i_033236, i_033245, i_033249
INTEGER(KIND=JPIM)                  :: i_033234, i_033250, i_033251, i_237000

!   Local variable


INTEGER(KIND=JPIM)                  :: i,j , jj, ij, isubtype, iii, ii, k
INTEGER(KIND=JPIM)                  :: iret
INTEGER(KIND=JPIM)                  :: iunit
INTEGER(KIND=JPIM)                  :: ierr
INTEGER(KIND=JPIM)                  :: ilen
INTEGER(KIND=JPIM)                  :: ioffset
INTEGER(KIND=JPIM)                  :: n
INTEGER(KIND=JPIM)                  :: jbodyold
INTEGER(KIND=JPIM)                  :: qcv
INTEGER(KIND=JPIM)                  :: iqcv
REAL(KIND=JPRB)                     :: qc_val
INTEGER(KIND=JPIM)                  :: rdbtype, ios

INTEGER(KIND=JPIM)                  :: no_var_206, novar
INTEGER(KIND=JPIM)                  :: no_layers

INTEGER(KIND=JPIM), parameter     :: number_of_qc=11
INTEGER(KIND=JPIM), dimension(number_of_qc) :: qc_var=(/033209, 033208, 033207, 033206, 033205, &
 & 033236, 033249, 033245, 033234,         &
 & 033250, 033251/) 
INTEGER(KIND=JPIM), dimension(number_of_qc) :: f033xxx
INTEGER(KIND=JPIM)                  :: isubs
INTEGER(KIND=JPIM),parameter        :: subsets_to_pack=1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
! subroutine interface

interface

subroutine get_templateidx(ksubtype,ktdlen,ktdlst,kdlen,kdata,ktemplate, ktemplateidx)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM)              , intent(inout):: ksubtype
INTEGER(KIND=JPIM)              , intent(inout):: ktdlen
INTEGER(KIND=JPIM), dimension(:), intent(inout):: ktdlst
INTEGER(KIND=JPIM)              , intent(inout):: kdlen
INTEGER(KIND=JPIM), dimension(:), intent(inout):: kdata
INTEGER(KIND=JPIM), dimension(:), intent(inout):: ktemplate
INTEGER(KIND=JPIM), dimension(:), intent(inout):: ktemplateidx
end subroutine get_templateidx

end interface

interface
subroutine create_bitmap(sidx,no_elements,no_subsets,kelem, bitmap)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM),  intent(inout)  :: sidx
INTEGER(KIND=JPIM),  intent(inout)  :: no_elements
INTEGER(KIND=JPIM),  intent(inout)  :: no_subsets
INTEGER(KIND=JPIM),  intent(inout)  :: kelem
REAL(KIND=JPRB) , dimension(:),intent(inout) :: bitmap
end subroutine create_bitmap
end interface


!--------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ODB2BUFR_QC_206',0,ZHOOK_HANDLE)
jbody       =  1
jbufr       =  0
bufr_offset = -1

do jhdr=1,nrows_hdr

  ktdlst=0
  template=0
  templateidx=0

  novar=3
  no_layers=hdr(jhdr,i_numlev) 
!*AF  satinst  =hdr(jhdr,i_satinst)
  satinst  =hdr(jhdr,i_sensor)

  no_var_206=1
  if(satinst == 161 .or. satinst == 172 .or. satinst == 386) then
    novar=5
    no_var_206=3
  ENDIF

  kdleng=13
  kdata(1)=no_layers  
  kdata(2)=novar*no_layers
  do i=3,13
    kdata(i)=no_layers * no_var_206
  ENDDO

!     Create content of section 3

  n=1
  ktdlst( n)=001031
  n=n+1
  ktdlst( n)=001032
  n=n+1
  ktdlst( n)=001007
  n=n+1
  ktdlst( n)=004001
  n=n+1
  ktdlst( n)=004002
  n=n+1
  ktdlst( n)=004003
  n=n+1
  ktdlst( n)=004004
  n=n+1
  ktdlst( n)=004005
  n=n+1
  ktdlst( n)=005001
  n=n+1
  ktdlst( n)=006001
  n=n+1
  if(satinst == 161 .or. satinst == 172 .or. satinst == 386) then
    ktdlst( n)=109000 
  else    
    ktdlst( n)=107000
  ENDIF
  n=n+1
  ktdlst( n)=031001    ! number of layers
  n=n+1
  ktdlst( n)=201131
  n=n+1
  ktdlst( n)=202129
  n=n+1
  ktdlst( n)=007004
  n=n+1
  ktdlst( n)=007004
  n=n+1
  ktdlst( n)=202000
  n=n+1
  ktdlst( n)=201000
  n=n+1
  ktdlst( n)=015020
  if(satinst == 161 .or. satinst == 172 .or. satinst == 386) then
!        Add temperature and integrated water vapour
    n=n+1
    ktdlst( n)=012101
    n=n+1
    ktdlst( n)=013098
  ENDIF
  n=n+1
  ktdlst( n)=222000
  n=n+1
  ktdlst( n)=236000
  n=n+1
  ktdlst( n)=101000
  n=n+1
  ktdlst( n)=031002
  n=n+1
  ktdlst( n)=031031
  n=n+1
  ktdlst( n)=001031
  n=n+1
  ktdlst( n)=001032
  n=n+1
  ktdlst( n)=101000
  n=n+1
  ktdlst( n)=031002
  n=n+1
  ktdlst( n)=qc_var(1)

  do i=2,number_of_qc
    n=n+1
    ktdlst( n)=222000
    n=n+1
    ktdlst( n)=237000
    n=n+1
    ktdlst( n)=001031
    n=n+1
    ktdlst( n)=001032
    n=n+1
    ktdlst( n)=101000
    n=n+1
    ktdlst( n)=031002
    n=n+1
    ktdlst( n)=qc_var(i)
  ENDDO

  ktdlen=n

  n=1
  template(n)=001031
  n=n+1
  template(n)=001032
  n=n+1
  template(n)=001007
  n=n+1
  template(n)=004001
  n=n+1
  template(n)=004002
  n=n+1
  template(n)=004003
  n=n+1
  template(n)=004004
  n=n+1
  template(n)=004005
  n=n+1
  template(n)=005001
  n=n+1
  template(n)=006001
  n=n+1
  template(n)=031001
  n=n+1
  template(n)=007004
  n=n+1
  template(n)=015020
  if(satinst == 161 .or.satinst == 172 .or. satinst == 386) then
    n=n+1
    template(n)=012101
    n=n+1
    template(n)=013098
  ENDIF
  n=n+1
  template(n)=222000
  n=n+1
  template(n)=236000
  n=n+1
  template(n)=031002
  n=n+1
  template(n)=031031
  n=n+1
  template(n)=qc_var(1)
  do i=2,number_of_qc
    n=n+1
    template(n)=qc_var(i)
  ENDDO


  call get_templateidx(subtype,ktdlen,ktdlst,kdleng,kdata,template,templateidx)


  n=1
  i_001031=templateidx(n)
  n=n+1
  i_001032=templateidx(n)
  n=n+1
  i_001007=templateidx(n)
  n=n+1
  i_004001=templateidx(n)
  n=n+1
  i_004002=templateidx(n)
  n=n+1
  i_004003=templateidx(n)
  n=n+1
  i_004004=templateidx(n)
  n=n+1
  i_004005=templateidx(n)
  n=n+1
  i_005001=templateidx(n)
  n=n+1
  i_006001=templateidx(n)
  n=n+1
  i_031001=templateidx(n)
  n=n+1
  i_007004=templateidx(n)
  n=n+1
  i_015020=templateidx(n)
  if(satinst == 161 .or. satinst == 172 .or. satinst == 386) then
    n=n+1
    i_012101=templateidx(n)
    n=n+1
    i_013098=templateidx(n)
  ENDIF
  n=n+1
  i_222000=templateidx(n)
  n=n+1
  i_236000=templateidx(n)
  n=n+1
  i_031002=templateidx(n)
  n=n+1
  i_031031=templateidx(n)
  n=n+1
  i_033209=templateidx(n)
  n=n+1
  i_033208=templateidx(n)
  n=n+1
  i_033207=templateidx(n)
  n=n+1
  i_033206=templateidx(n)
  n=n+1
  i_033205=templateidx(n)
  n=n+1
  i_033236=templateidx(n)
  n=n+1
  i_033249=templateidx(n)
  n=n+1
  i_033245=templateidx(n)
  n=n+1
  i_033234=templateidx(n)
  n=n+1
  i_033250=templateidx(n)
  n=n+1
  i_033251=templateidx(n)

  f033xxx( 1)=i_033209
  f033xxx( 2)=i_033208
  f033xxx( 3)=i_033207
  f033xxx( 4)=i_033206
  f033xxx( 5)=i_033205
  f033xxx( 6)=i_033236
  f033xxx( 7)=i_033249
  f033xxx( 8)=i_033245
  f033xxx( 9)=i_033234
  f033xxx(10)=i_033250
  f033xxx(11)=i_033251



  kel=5000
  first=1
  values=rvind

  isubs=0
  i_007004old=i_007004
  i_015020old=i_015020
  if(satinst == 161 .or. satinst == 172 .or. satinst == 386) then
    i_012101old=i_012101
    i_013098old=i_013098
  ENDIF


  isubs=isubs+1

  if (hdr(jhdr,1) /= bufr_offset) then ! Need next BUFR-message ?

    if (jbufr > 0) then
!            ilen=bufrlen(jbufr)*4
!            call pbwrite(iunit,tmpbufr,ilen,ierr)
    ENDIF

    jbufr = jbufr + 1
    tmpbufr(1:bufrlen(jbufr)) = bufr(bufroff(jbufr)+1:bufroff(jbufr)+bufrlen(jbufr),1)
    bufr_offset = hdr(jhdr,1)
  endif
!----------------------
!       Create bufr message containing analysis variables and departures


  iptsub=(isubs-1)*kel

 
  isubtype=hdr(jhdr,i_subtype)

  datum  =nint(hdr(jhdr,i_date))
  year=datum/10000
  reminder=datum - year*10000
  month=reminder/100
  day=reminder - month*100

  time   =nint(hdr(jhdr,i_time))
  hour=time/10000
  reminder=time - hour*10000
  minute=reminder/100
  second=reminder - minute*100

  yident=transfer(hdr(jhdr,i_statid),yident)
  read(yident,'(i8)',iostat=ios) station_o
  if(ios /= 0) then
    print*,'Internal read error ',ios
    print*,'Statid =',yident , ' Subtype =',isubtype
    print*,'station_o set to zero'
    station_o=0
  ENDIF


  latitude=hdr(jhdr,i_lat)
  longitude=hdr(jhdr,i_lon)


  if(first == 1 ) then
!           Create bufr section 0
!           ------------------------

    ksec0(  1)=0        ! total lenght of section 0
    ksec0(  2)=0        ! total length of bufr message
    ksec0(  3)=3        ! bufr edition number

!           Create content of section 1

    ksec1(  1)=18       ! length of section 1 in bytes
    ksec1(  2)=3        ! bufr edition number
    ksec1(  3)=98       ! Originating centre
    ksec1(  4)=1        ! Update sequence number
    ksec1(  5)=0        ! Presence of section 2
    ksec1(  6)=bufrtype
    ksec1(  7)=isubtype
    ksec1(  8)=1        ! Version numbeer of local tables used
    if(year > 2000) then
      iyear=year-2000
    else
      iyear=year-1900
    ENDIF
    ksec1(  9)=iyear     ! Year
    ksec1( 10)=month
    ksec1( 11)=day
    ksec1( 12)=hour
    ksec1( 13)=minute
    ksec1( 14)=0        ! bufr master table
    ksec1( 15)=13        ! version number of master tables used
    ksec1( 16)=0        ! Originating subcentre
    ksec1( 17)=0
    ksec1( 18)=0


    first=0
  ENDIF

  i_007004=i_007004old
  i_015020=i_015020old
  i_012101=i_012101old
  i_013098=i_013098old

  values(i_001031+iptsub)=98.0_JPRB
  values(i_001032+iptsub)=65.0_JPRB
  values(i_001007+iptsub)=station_o
  values(i_004001+iptsub)=year
  values(i_004002+iptsub)=month
  values(i_004003+iptsub)=day
  values(i_004004+iptsub)=hour
  values(i_004005+iptsub)=minute
  values(i_005001+iptsub)=latitude
  values(i_006001+iptsub)=longitude
  values(i_031001+iptsub)=no_layers !6.0_JPRB

         
  do i=1,number_of_qc

    if(i == 1) then
      jbodyold=jbody
    else
      jbody=jbodyold
    ENDIF

    i_007004=i_007004old
    i_015020=i_015020old
    i_012101=i_012101old
    i_013098=i_013098old


    i_033yyy=f033xxx(i)
    if(i /= 1) then
      i_222000=i_033yyy-5
      i_237000=i_033yyy-4
    ENDIF


    values(i_222000+iptsub)=0.0_JPRB

    if(i == 1) then
      values(i_236000+iptsub)=0.0_JPRB
      values(i_031031-1+iptsub)=novar*no_layers !18.0_JPRB ! delayed replication for bit map
      values(i_033yyy-1+iptsub)=no_layers*no_var_206   ! delayed replication for 033209
    else
      values(i_237000+iptsub)=0.0_JPRB
      values(i_033yyy-1+iptsub)=no_layers*no_var_206  ! Delayed replication 
    ENDIF

    values(i_033yyy-3+iptsub)=98.0_JPRB
    if(i >=1 .and. i <= 5) values(i_033yyy-2+iptsub)=66.0_JPRB
    if(i >=6 .and. i <= 9) values(i_033yyy-2+iptsub)=67.0_JPRB
    if(i >=10 .and.  i <=11) values(i_033yyy-2+iptsub)=65.0_JPRB

        

    k=0
    do while (body(jbody,1) == bufr_offset)

      k=k+1
      if(k > no_var_206*no_layers ) exit

      select case ( i )
      case ( 1 )
!                      033209
        iqcv=nint(body(jbody,j_anflag))
        call gbyte(iqcv,qcv,28,4)
        qc_val=qcv
      case ( 2 )
!                      033208
        qc_val=0
        iqcv=nint(body(jbody,j_anflag))
        call gbyte(iqcv,qcv,24,4)
        qc_val=qcv
      case ( 3 )
!                      033207
        qc_val=0
        iqcv=nint(body(jbody,j_anflag))
        call gbyte(iqcv,qcv,20,4)
        qc_val=qcv
      case ( 4 )
!                      033206
        qc_val=0
        iqcv=nint(body(jbody,j_anflag))
        call gbyte(iqcv,qcv,16,4)
        qc_val=qcv
      case ( 5 )
!                      033205
        qc_val=0
        iqcv=nint(body(jbody,j_anflag))
        call gbyte(iqcv,qcv,12,4)
        qc_val=qcv
      case ( 6 )
!                      033236 event1
        qc_val=rvind
        if(body(jbody,j_event1) /= rvind ) then
          qcv=body(jbody,j_event1)
          qc_val=ishft(qcv,1)
        ENDIF
      case ( 7 )
!                      033249 blacklist
        qc_val=rvind
        if(body(jbody,j_blacklist) /= rvind) then
          qcv=body(jbody,j_blacklist)
          qc_val=ishft(qcv,1)  ! to make right most bit as in bufr
        ENDIF

      case ( 8 )
!                      033245 event 2
        qc_val=rvind
        if(body(jbody,j_event2) /= rvind) then
          qcv=body(jbody,j_event2)
          qc_val=ishft(qcv,1)
        ENDIF

      case ( 9 )
!                      033234  status
        qc_val=rvind
        if(body(jbody,j_status) /= rvind) then
          iqcv=nint(body(jbody,j_status))
          call gbyte(iqcv,qcv,28,4)
          qc_val=ishft(qcv,1) ! to make right most bit as in bufr
        ENDIF
      case ( 10 )
!                      033250 fg_check1
        qc_val=rvind
        if(body(jbody,j_fg_check_1) /= rvind ) then
          qcv=body(jbody,j_fg_check_1)
          qc_val=body(jbody,j_fg_check_1)
        ENDIF
      case ( 11 )
!                      033251 fg_check2
        qc_val=rvind
        if(body(jbody,j_fg_check_2) /= rvind ) then
          qcv=body(jbody,j_fg_check_2)
          qc_val=qcv
        ENDIF
      case default
      end select


      select case ( nint(body(jbody,j_varno)))

      case (  206 )
!                             Ozone
        if(i == 1) then
          values(i_007004+iptsub)=body(jbody,j_press)
          values(i_007004+1+iptsub)=body(jbody,j_press_rl)
          i_007004=i_007004+novar

          values(i_015020+iptsub)=body(jbody,j_obsvalue)
          i_015020=i_015020+novar
          values(i_033yyy+iptsub)=qc_val
          i_033yyy=i_033yyy+1

        else
          values(i_033yyy+iptsub)=qc_val
          i_033yyy=i_033yyy+1

        ENDIF


      case ( 2 )
!                Temperature

        if(i == 1) then

          values(i_012101+iptsub)=body(jbody,j_obsvalue)
          i_012101=i_012101+novar
          values(i_033yyy+iptsub)=qc_val
          i_033yyy=i_033yyy+1

        else
          values(i_033yyy+iptsub)=qc_val
          i_033yyy=i_033yyy+1

        ENDIF


      case ( 9 )
!                Integrated water vapour density

        if(i == 1) then

          values(i_013098+iptsub)=body(jbody,j_obsvalue)
          i_013098=i_013098+novar
          values(i_033yyy+iptsub)=qc_val
          i_033yyy=i_033yyy+1

        else
          values(i_033yyy+iptsub)=qc_val
          i_033yyy=i_033yyy+1

        ENDIF


      case default

                 
      end select


      jbody = jbody + 1
      if(jbody > nrows_body) exit

    enddo ! do while (body ...

  ENDDO ! for number of qc

  if( isubs == subsets_to_pack .or. jhdr == nrows_hdr) then


!        Set bitmap
!        -----------
    no_elements=novar*no_layers 

    call create_bitmap(i_031031,no_elements,isubs,kel, values)

    do iii=1,isubs
      jj=i_031031-novar+(iii-1)*kel
      do ii=1,no_layers 
        jj=jj+novar
        values(jj)=1.0_JPRB
        values(jj+1)=1.0_JPRB
      ENDDO
    ENDDO


!        Back into BUFR format
!        ---------------------

    kdleng=13

    ksec3(3)=isubs
    if(isubs > 1) then
      ksec3(4)=192       !  compress
    else
      ksec3(4)=128
    ENDIF

    ksec1(5)=128          !  section 2 included in bufr message

!        Create RDB key
!        --------------

    k=0
    call buxdes(k,ksec1,ktdlen,ktdlst,kdleng,kdata,kel,ktdexl,ktdexp,cname,cunit,ierr)
    if(ierr /= 0) then
      print*,'BUXDES : error. Aborting'
      call bexit(2)
    ENDIF


    select case (ksec1(6))

    case  (  0)
      rdbtype=1
    case  (  1)
      rdbtype=1
    case  (  3)
      rdbtype=2
    case  (  5)
      rdbtype=3
    case  (  2)
      rdbtype=5
      if(ksec1(7) >= 91 .and. ksec1(7) <= 97) rdbtype=4
    case  ( 31)
      rdbtype=6
    case  (  4)
      rdbtype=7
    case  ( 12)
      rdbtype=12
    case  (  7)
      rdbtype=8
    case  (  8)
      rdbtype=9
    case  (253)
      rdbtype=253
    case default
      print*,'Unknown bufr type ',ksec1(6)
      call bexit(2)
    end select

    key(:)=0
    key(1)=52
    key(2)=rdbtype               ! RDB type
    key(3)=ksec1(7)        ! bufr subtype

    call bucrkey(kel,ktdexp,ksup,ksec1,ksec3,key,values,cvals,ierr)
    if(ierr /= 0) then
      print*,'error in bucrekey.'
      call bexit(2)
    ENDIF

!        Pack new rdb key
!        ----------------


    ksec2(1)=52
    call bupkey(key,ksec1,ksec2,ierr)
    if(ierr /= 0) then
      print*,'bupkey error'
      call bexit(2)
    ENDIF


    ierr=0
    kbufl=jbufl
    call bufren( ksec0,ksec1,ksec2,ksec3,ksec4, &
     & ktdlen,ktdlst,kdleng,kdata,kel, &
     & kvals,values,cvals,kbufl,kbufr,ierr) 
    if(ierr > 0) then
      call bexit(2)
    elseif(ierr < 0) then
      print*,'Encoding return_code=',ierr
      call bexit(2)
    ENDIF

!        Write data onto output file
!        ---------------------------

    ilen=kbufl*4
    call pbwrite(output_unit,kbufr,ilen,ierr)

    isubs=0
    first=1
  ENDIF

enddo ! do jhdr=1,nrows_hdr


IF (LHOOK) CALL DR_HOOK('ODB2BUFR_QC_206',1,ZHOOK_HANDLE)

end subroutine odb2bufr_qc_206
