subroutine iniitemloc
  ! set pointers that links the item location in the obstat code to the
  ! location in the odb sql and BUFR feedback
  ! The mapping is not any more static. All obstat items are disabled and
  ! A loop is performed over the sql request columns and once a wanted 
  ! keywork is located, the corresponding obstat item is enabled
  ! Consequently the order or the presence of non-mandatory info doesn't affect
  ! the good working of obstat
  ! This applies to ODB and user's ascii/binary files. For BUFR, the 
  ! static mapping still apply
  !
  ! MODIFICATIONS
  ! -------------
  ! M. DAHOUI       ECMWF        2009/06        Allow more flexibility regarding the SQL requests (order and content)
  ! M. DAHOUI       ECMWF        2011/04        Add support to ODB2 format and ODB cleanning
  !                                             if obstat is to be used in an environment where ODB2 is not installed 
  !                                             please remove reference to ODB2 from this file (check where 
  !                                             odbfiletype=='MFB' .or. odbfiletype=='OFB')
  ! D. PUECH        METEO-FRANCE 2011/11        Add more printing
  ! R. El Khatib    Meteo-France 17-Apr-2012    use cpp macro ODB_API_SUPPORT to protect ODB-2

use globvar
use msgpass
use obsdata
#ifdef ODB_API_SUPPORT
use odb_c_binding
use, intrinsic :: iso_c_binding
#endif

implicit none
integer iloc
integer isqltype, nc, rc, ihandle, isql, nbparams, ip, it

integer, allocatable :: colnum(:)
integer, allocatable :: colidx(:)
character(len=64) :: cdummy

integer :: NewParamNum(10),& 
           NewParamGribNum(10)


integer             :: k, j, i, ke, ks, ierr

integer             :: fcdepar_items(19), fcdepar_steps(19), fcfit_items(19)
integer             :: fcdepar_grib(19), fcfit_grib(19)

integer             :: fcdepar_steps_odb(19)=-1

character(len=18) :: clodbview
character(len=64), allocatable :: colname(:)
character(len=64), allocatable :: SQLcolname(:)
character(len=64) :: col
character(len=160) :: cline, ckey

character(len=64) :: NewParamName(10),&
                     NewParamSQL(10),&
                     NewParamCOMP(10)

#ifdef ODB_API_SUPPORT
integer(kind=C_INT) :: cerr, len_string
integer(kind=C_INT) :: odb2_type = -1

real(kind=C_DOUBLE), dimension(:), allocatable, target :: data_next
character(kind=C_CHAR, len=64) :: odb2name
character(kind=C_CHAR, len=64) :: config = C_NULL_CHAR
character(kind=C_CHAR), dimension(:), pointer  :: odb2_colname
integer(kind=C_INT) :: new_dataset

type(C_PTR) :: odb2, odb2_it
type(C_PTR) :: tab_ptr
#endif

logical :: lodb, lnewparams,luser,luserdata,lblkdef,lodbsql,lsensor,lstatid
logical :: lfcdep_step


!! Setup obs pointers EXACTLY like in module obsdata with their comments !!
!! It is expected that all real variables are first in the ODB request,
!! followed by all the integer requests. This allows obstat to be run 
!! at 32 bit real precision in order to save space.
!! The variables nbfbk_real, nbfbk_int and nvirtual that control
!! dimensioning of rfbk and mfbk in odbread are calcuted in this 
!! routine based on the assumption that this real, integer and 
!! virtual data split rule is conformed to.

! ifbkloc links the item number with the location in the rfbk and mfbk files

if (iverb>0 .and. myproc==1) print*,'iniitemloc:Setting up pointers of obs feedback items'
data fcdepar_items /57,58,91,92,93,94,110,111,112,113,114,115,116,117,118,119,120,121,122/
data fcfit_items   /59,60,96,97,98,99,130,131,132,133,134,135,136,137,138,139,140,141,142/
data fcdepar_steps /24,36,48,60,72,84,96,108,120,132,144,156,168,180,192,204,216,228,240/
data fcdepar_grib /40,42,100,102,104,106,116,118,120,122,124,126,128,130,132,134,136,138,140/
data fcfit_grib   /44,46,108,110,112,114,140,142,144,146,148,150,152,154,156,158,160,162,164/

! initialisation of stat items to the default value
idtyp_item=nindef
idtyp=nindef
irlat_item=nindef
irlat=nindef
irlon_item=nindef
irlon=nindef
imodlsm_item=nindef
imodlsm=nindef
idpre_item=nindef
idpre=nindef
idval_item=nindef
idval=nindef
ifgdp_item=nindef
ifgdp=nindef
iandp_item=nindef
iandp=nindef
iober_item=nindef
iober=nindef
ifger_item=nindef
ifger=nindef
il1dp_item=nindef
il1dp=nindef
ih1dp_item=nindef
ih1dp=nindef
il2dp_item=nindef
il2dp=nindef
ipbgr_item=nindef
ipbgr=nindef
ipval_item=nindef
ipval=nindef
ibcor_item=nindef
ibcor=nindef
istid_item=nindef
istid=nindef
ireporttype_item=nindef
ireporttype=nindef
ibcctrl_item=nindef
ibcctrl=nindef
ibcctrl_item=nindef
ibcctrl=nindef
isoe_item=nindef
isoe=nindef
ifov_item=nindef
ifov=nindef
icldcover_item=nindef
icldcover=nindef
ioskint_item=nindef
ioskint=nindef
imskint_item=nindef
imskint=nindef
iqi1_item=nindef
iqi1=nindef
iqi3_item=nindef
iqi3=nindef
ipclear_item=nindef
ipclear=nindef
iansens_item=nindef
iansens=nindef
ifcsens_item=nindef
ifcsens=nindef
idprl_item=nindef
idprl=nindef
ielev_item=nindef
ielev=nindef
iazim_item=nindef
iazim=nindef
ireo3qc_item=nindef
ireo3qc=nindef
irtyp_item=nindef
irtyp=nindef
iobtyp_item=nindef
iobtyp=nindef
iobsubtyp_item=nindef
iobsubtyp=nindef
irins_item=nindef
irins=nindef
idatastream_item=nindef
idatastream=nindef
irtim_item=nindef
irtim=nindef
idate_item=nindef
idate=nindef
idsta_item=nindef
idsta=nindef
irsta_item=nindef
irsta=nindef
irevt_item=nindef
irevt=nindef
irspe_item=nindef
irspe=nindef
idflg_item=nindef
idflg=nindef
idevt_item=nindef
idevt=nindef
itbcloud_item=nindef
itbcloud=nindef
iubfg_item=nindef
iubfg=nindef
iwind_item=nindef
iwind=nindef
inccv_item=nindef
inccv=nindef
ibent_item=nindef
ibent=nindef
iafit_item=nindef
iafit=nindef
ihbhr_item=nindef
ihbhr=nindef
ibfit_item=nindef
ibfit=nindef
iobsnorm_item=nindef
iobsnorm=nindef
idflag_act=nindef
idflag_act_item=nindef
idflag_pas=nindef
idflag_pas_item=nindef
idflag_rej=nindef
idflag_rej_item=nindef
idflag_blk=nindef
idflag_blk_item=nindef
idflag_rdbrej=nindef
idflag_rdbrej_item=nindef
idflag_datredu=nindef
idflag_datredu_item=nindef
idflag_levredu=nindef
idflag_levredu_item=nindef
idflag_red=nindef
idflag_red_item=nindef
idflag_dup=nindef
idflag_dup_item=nindef
idflag_varqc=nindef
idflag_varqc_item=nindef
idflag_fgchk=nindef
idflag_fgchk_item=nindef
isigoest_item=nindef
isigoest=nindef
isigbest_item=nindef
isigbest=nindef
isigaest_item=nindef
isigaest=nindef
irsigoest_item=nindef
irsigoest=nindef
irsigbest_item=nindef
irsigbest=nindef
irsigaest_item=nindef
irsigaest=nindef
iproduct_type_item=nindef
iproduct_type=nindef
ipolarisation=nindef
ipolarisation_item=nindef
iscanline_item=nindef
iscanline=nindef
ifcdp_item(:)=nindef
ifcdp(:)=nindef
ifcfit_item(:)=nindef
ifcfit(:)=nindef
icomp_method=nindef
icomp_method_item=nindef
newpar_item(1:10)=nindef
newpar(1:5)=nindef
idwak(1:50)=nindef
idpak(1:50)=nindef
idapak(1:50)=nindef
idwak_item(1:50)=nindef
idpak_item(1:50)=nindef
idapak_item(1:50)=nindef
ifar_item=nindef
ifar=nindef
imiss_item=nindef
imiss=nindef
ihits_item=nindef
ihits=nindef
icorn_item=nindef
icorn=nindef
iobp37=nindef
iobp37_item=nindef
ifgp37=nindef
ifgp37_item=nindef


luser=(cobsformat=='USER' .and. .not.lplot .and. .not.lmerge .and. .not.lfilter)

if (luser) then
    inquire(file=cuserFbInterface,exist=luserdata)
    if (luserdata) then
       nc=60
       it=1
       lblkdef=.false.
       user_fb_form='ascii'
       user_fb_format='none'
       user_fb_missing=nindef

       allocate(colname(nc))
       allocate(colnum(nc))

       open(unit=iunituserinterface,FILE=cuserFbInterface,form='formatted') 
       do
         read(iunituserinterface,fmt='(a160)',end=901) cline
         if (cline(1:5)=='form=') then
             read(cline,fmt=*) ckey,user_fb_form
         elseif (cline(1:7)=='format=') then
             read(cline,fmt=*) ckey,user_fb_format
         elseif (cline(1:8)=='missing=') then
             read(cline,fmt=*) ckey,user_fb_missing
         elseif (cline(1:16)=='BEGIN ATTRIBUTES') then
             if (lblkdef) call abor1('iniitemloc error: data interface attributes block already opened')
             lblkdef=.true.
         elseif (cline(1:14)=='END ATTRIBUTES') then
             if (.not.lblkdef) call abor1('iniitemloc error: data interface attributes block not opened opened')
             lblkdef=.false.
         elseif (cline(1:1)/='#') then
             read(cline,fmt=*) colname(it), colnum(it), ckey
             it=it+1
         endif
       enddo
       nc=it-1
       901 continue
       close (iunituserinterface)
    endif
endif

lnewparams=.false.
inquire(file="params",exist=lnewparams)

if (lnewparams)  then
    nbparams=1
    NewParamName(:)=""
    NewParamSQL(:)=""
    NewParamCOMP(:)=""
    NewParamNum(:)=nindef
    NewParamGribNum(:)=nindef
    open(unit=iunitparams,FILE="params",form='formatted')
    do while (nbparams < 10) 
      read(iunitparams,fmt=*,end=100) NewParamName(nbparams),NewParamSQL(nbparams),NewParamNum(nbparams),&
                           NewParamGribNum(nbparams),NewParamCOMP(nbparams)
      nbparams=nbparams+1
    enddo
100 continue
    close(iunitparams)
    nbparams=nbparams-1   
endif


lodb=(cobsformat=='ODB' .and. .not.lplot .and. .not.lmerge .and. .not.lfilter)

lfcdep_step=.false.
if (lodb .and. (odbfiletype=='MFB' .or. odbfiletype=='OFB')) then
#ifdef ODB_API_SUPPORT
  odb2name = trim(cfbFname)//C_NULL_CHAR
  call odb_start()

  odb2=odb_read_new(config,cerr)
  if (cerr /= 0) then
     print*, "Error ", cerr, " on odb_read_new"
     STOP
  end if

  odb2_it=odb_read_iterator_new(odb2,odb2name, cerr)
  if (cerr /= 0) then
     print*, "Error ", cerr, " on odb_read_iterator_new"
     STOP
  end if

  cerr=odb_read_get_no_of_columns(odb2_it,nc)
  if (cerr /= 0) then
     print*, "Error ", cerr, " on odb_read_get_no_of_columns"
     STOP
  end if

  allocate(colname(nc))
  colname(:)=' '

  isql=0
  do while (isql<nc)
    cerr = odb_read_get_column_name(odb2_it, isql, tab_ptr, len_string)
    if (cerr /= 0) then
      print*, "Error ", cerr, " on odb_read_get_column_name"
      STOP
    end if
    call C_F_POINTER(CPTR=tab_ptr, FPTR=odb2_colname, shape=(/len_string/))
    k=0
    do j=1, size(odb2_colname)
      k = j+1
      col(j:j)  = odb2_colname(j)
    enddo
    if (k > 1) then
      colname(isql+1)=col(1:k-1)
    else
      colname(isql+1)=''
    endif
    isql=isql+1
  enddo
  cerr=odb_read_delete(odb2)

  if (any(colname=='fc_step@fcdiagnostic_body_1')) lfcdep_step=.true.

  if (lfcdep_step) then  !read just one line from ODB to get the info about the forecast step
   allocate(data_next(0:nc-1), stat=ierr)
   ierr=odb_read_get_next_row(odb2_it, nc, data_next, new_dataset)
   k=1
   do j=1, nc
    if (k<10) then
     write(cdummy,'(A,I1)') 'fc_step@fcdiagnostic_body_',k
    else
     write(cdummy,'(A,I2)') 'fc_step@fcdiagnostic_body_',k
    endif
    if (index(colname(j),cdummy).gt.0) then
     loopnc: do i=1, nbr_fcdepar
       if (fcdepar_steps(i)==data_next(j-1)) then
        fcdepar_steps_odb(k)=i
        k=k+1
        exit loopnc
       endif
     enddo loopnc
    endif
   enddo
   deallocate(data_next)
   if (all(fcdepar_steps_odb==-1)) lfcdep_step=.false.
  endif


! Now read the SQL column provided in the SQL request
  lodbsql=.false.
  inquire(file="obstat_odb2sql",exist=lodbsql)
  if (lodbsql)  then
    odb2sqlnbcol=1
    allocate(SQLcolname(200))
    open(unit=iunitparams,FILE="obstat_odb2sql",form='formatted')
    do while (odb2sqlnbcol < 200)
      read(iunitparams,fmt=*,end=200) SQLcolname(odb2sqlnbcol)
      odb2sqlnbcol=odb2sqlnbcol+1
    enddo
200 continue
    close(iunitparams)
    odb2sqlnbcol=odb2sqlnbcol-1

  else
    call abor1('iniitemloc: The obstat_odb2sql request is not present!')
  endif

  ! Keep only one column for sensor
  do i=1, odb2sqlnbcol
    lsensor=(any(colname=='sensor@hdr') .or. any(colname=='sensor'))
    if ((trim(SQLcolname(i)) == 'satellite_instrument@sat' &
     & .or. trim(SQLcolname(i)) == 'satellite_instrument') .and. &
     & (any(SQLcolname=='sensor@hdr') &
     & .or. any(SQLcolname=='sensor'))) then
      where (colname=='satellite_instrument@sat' .and. lsensor) colname='none'
      where (colname=='satellite_instrument' .and. lsensor) colname='none'
    endif
  enddo

  ! Keep only one column for satellite_identifier@sat (if statid and satellite_identifier@sat both exist)
  do i=1, odb2sqlnbcol
    lstatid=(any(colname=='statid@hdr') .or. any(colname=='statid'))
    if ((trim(SQLcolname(i)) == 'satellite_identifier@sat' &
     & .or. trim(SQLcolname(i)) == 'satellite_identifier') .and. &
     & (any(SQLcolname=='statid@hdr') &
     & .or. any(SQLcolname=='statid'))) then
      where (colname=='satellite_identifier@sat' .and. lstatid) colname='none'
      where (colname=='satellite_identifier' .and. lstatid) colname='none'
    endif
  enddo

  !filter surf feedback data (when surface data is processed, feedback data should come from surfbody_feedback only)
  if (trim(ctovsornot)=='surf') then
   do i=1, odb2sqlnbcol
    k=index(SQLcolname(i),'@surfbody_feedback')
    if (k/=0) then
      do j=1, nc
        k=index(colname(j),'@surfbody_feedback')
        if (k/=0) then
          where (SQLcolname=='fg_depar@body' .or. SQLcolname=='fg_depar' .or. &
            & index(SQLcolname,'fg_depar@enda')/=0) SQLcolname='SQLnone'
          where (SQLcolname=='an_depar@body' .or. SQLcolname=='an_depar' .or. & 
            & index(SQLcolname,'an_depar@enda')/=0) SQLcolname='SQLnone'
          where (SQLcolname=='datum_status@body' .or. SQLcolname=='datum_status' &
            & .or. index(SQLcolname,'datum_status@enda')/=0) SQLcolname='SQLnone'
          where (SQLcolname=='datum_event1@body' .or. SQLcolname=='datum_event1' &
            & .or. index(SQLcolname,'fdatum_event1@enda')/=0) SQLcolname='SQLnone'
          where (SQLcolname=='lsm@modsurf' .or. SQLcolname=='lsm') SQLcolname='SQLnone'
        endif
      enddo
    endif
   enddo
  else
   do i=1, odb2sqlnbcol
    k=index(SQLcolname(i),'@surfbody_feedback')
    if (k/=0) SQLcolname(i)='SQLnone'
   enddo
   do i=1, nc
    k=index(colname(i),'@surfbody_feedback')
    if (k/=0) colname(i)='none'
   enddo
  endif

! Check the availability of the requested SQL columns
  allocate(colidx(odb2sqlnbcol))
  colidx=-1
  it=1
  do j=1, odb2sqlnbcol
    do i=1, nc
     cdummy=trim(colname(i))
     k=index(colname(i),'@')
     ke=index(colname(i),'@enda')
     ks=index(colname(i),'@surfbody_feedback_')
     if (k/=0 .and. ke==0 .and. ks==0) cdummy=cdummy(1:k-1)
     if (colidx(j)==-1 .and. (trim(SQLcolname(j))==trim(colname(i)) .or. &
     trim(SQLcolname(j))==trim(cdummy))) then
       colidx(j)=i
       it=it+1
     endif
    enddo
  enddo
  it=it-1

! Now keep only the available SQL columns
  nc=it
  deallocate(colname)
  allocate(odb2sqlcolnames(nc))
  allocate(odb2sqlidxcol(nc))
  allocate (colname(nc))
  k=1
  do j=1, odb2sqlnbcol
   if (colidx(j)/=-1) then
     odb2sqlidxcol(k)=colidx(j)
     odb2sqlcolnames(k)=SQLcolname(j)
     colname(k)=SQLcolname(j)
     k=k+1
   endif
  enddo
  nc=k-1
  odb2sqlnbcol=nc

! Special treatment for ENDA
  do j=1, odb2sqlnbcol
   cdummy=trim(colname(j))
   k=index(colname(j),'@enda')
   if (k/=0) cdummy=cdummy(1:k-1)
   k=index(colname(j),'@surfbody_feedback')
   if (k/=0) cdummy=cdummy(1:k-1)
   colname(j)=cdummy
  enddo

  if (allocated(SQLcolname)) deallocate(SQLcolname)
  if (allocated(colidx)) deallocate(colidx)
#endif
elseif (lodb) then
  clodbview='obstat_'//trim(ctovsornot)
  if (trim(ctovsornot)=='not_tovs') then
    clodbview='obstat'
    isqltype=0
  elseif (trim(ctovsornot)=='tovs') then
    isqltype=1
  elseif (trim(ctovsornot)=='resat' .or. trim(ctovsornot)=='reo3') then
    isqltype=2
  elseif (trim(ctovsornot)=='gpsro') then
    isqltype=3
  elseif (trim(ctovsornot)=='satob') then
    isqltype=4
  elseif (trim(ctovsornot)=='geos') then
    isqltype=5
  elseif (trim(ctovsornot)=='tovs_skin') then
    isqltype=6
  elseif (trim(ctovsornot)=='radar') then
    isqltype=7
  elseif (lera40) then
    clodbview='obstat_era40'
    isqltype=99
  else
    isqltype=0
  endif
  if (lslimsql) then
    clodbview=trim(clodbview)//'_slim'
  endif
  ihandle = ODB_open(odbfiletype, 'READONLY', ntotchunk)
  rc=ODB_addview(ihandle, clodbview)
  nc= ODB_getnames(ihandle,clodbview,'name')
  allocate(colname(nc))
  colname(:)=' '
  nc = ODB_getnames(ihandle,clodbview,'name',colname)
  rc = ODB_close(ihandle)
elseif (.not.luser) then
  nc=1
endif


! Over-dimension cobit, ifbkloc and isqlloc
if (allocated(cobit)) deallocate(cobit)
allocate (cobit(10000))
allocate (ifbkloc(10000))
allocate (isqlloc(10000))

! temporary solution to identify flags and parameters inside GRIB files
statgribParams(:)=255

cobit(:)='Undefined item'
ifbkloc(:)=nindef
isqlloc(:)=nindef

iloc=0
nbfbk_real=0
do isql=1, nc
! idtyp is varno@body      SQL location  1
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'varno@body' .or. TRIM(colname(isql)) == 'varno') .and. idtyp_item == nindef ) then 
      idtyp_item =2
      iloc=isql
      idtyp=iloc 
      cobit(idtyp_item)='Datum parameter code'
      ifbkloc(idtyp_item)=iloc
      isqlloc(iloc)=idtyp_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),idtyp_item,iloc,trim(cobit(idtyp_item))
    endif
  elseif (luser) then
    if (TRIM(colname(isql)) == 'varno' .and. idtyp_item == nindef .and. colnum(isql) /= 0) then 
      idtyp_item =2
      iloc=colnum(isql)
      idtyp=iloc 
      cobit(idtyp_item)='Datum parameter code'
      ifbkloc(idtyp_item)=iloc
      isqlloc(iloc)=idtyp_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    idtyp_item =2
    iloc=iloc+1
    idtyp=iloc 
    cobit(idtyp_item)='Datum parameter code'
    ifbkloc(idtyp_item)=iloc
    isqlloc(iloc)=idtyp_item
    nbfbk_real=nbfbk_real+1
  endif

! irlat is lat@hdr , converted to degrees      SQL location  2
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'lat@hdr' .or. TRIM(colname(isql)) == 'lat') .and. irlat_item == nindef ) then 
      irlat_item =4 
      iloc=isql
      irlat=iloc
      cobit(irlat_item)='Report latitude'
      ifbkloc(irlat_item)=iloc
      isqlloc(iloc)=irlat_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),irlat_item,iloc,trim(cobit(irlat_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'lat' .and. irlat_item == nindef .and. colnum(isql) /= 0 ) then
      irlat_item =4
      iloc=colnum(isql)
      irlat=iloc
      cobit(irlat_item)='Report latitude'
      ifbkloc(irlat_item)=iloc
      isqlloc(iloc)=irlat_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    irlat_item =4 
    iloc=iloc+1
    irlat=iloc
    cobit(irlat_item)='Report latitude'
    ifbkloc(irlat_item)=iloc
    isqlloc(iloc)=irlat_item
    nbfbk_real=nbfbk_real+1
  endif

! irlon is lon@hdr , converted to degrees      SQL location  3
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'lon@hdr' .or. TRIM(colname(isql)) == 'lon') .and. irlon_item == nindef ) then
      irlon_item =5 
      iloc=isql
      irlon=iloc
      cobit(irlon_item)='Report longitude'
      ifbkloc(irlon_item)=iloc
      isqlloc(iloc)=irlon_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),irlon_item,iloc,trim(cobit(irlon_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'lon' .and. irlon_item == nindef .and. colnum(isql) /= 0 ) then
      irlon_item =5
      iloc=colnum(isql)
      irlon=iloc
      cobit(irlon_item)='Report longitude'
      ifbkloc(irlon_item)=iloc
      isqlloc(iloc)=irlon_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    irlon_item =5 
    iloc=iloc+1
    irlon=iloc
    cobit(irlon_item)='Report longitude'
    ifbkloc(irlon_item)=iloc
    isqlloc(iloc)=irlon_item
    nbfbk_real=nbfbk_real+1
  endif

! imodlsm is modlsm@hdr
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'modlsm@hdr' .or. TRIM(colname(isql)) == 'lsm@modsurf' .or. &
      &  TRIM(colname(isql)) == 'modlsm' .or.  TRIM(colname(isql)) == 'lsm') .and. imodlsm_item==nindef ) then
      imodlsm_item=84
      iloc=isql
      imodlsm=iloc
      cobit(imodlsm_item)='Land Sea Mask'
      ifbkloc(imodlsm_item)=iloc
      isqlloc(iloc)=imodlsm_item 
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),imodlsm_item,iloc,trim(cobit(imodlsm_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'modlsm' .and. imodlsm_item==nindef .and. colnum(isql) /= 0 ) then
      imodlsm_item=84
      iloc=colnum(isql)
      imodlsm=iloc
      cobit(imodlsm_item)='Land Sea Mask'
      ifbkloc(imodlsm_item)=iloc
      isqlloc(iloc)=imodlsm_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    imodlsm_item=84
    iloc=iloc+1
    imodlsm=iloc
    cobit(imodlsm_item)='Land Sea Mask'
    ifbkloc(imodlsm_item)=iloc
    isqlloc(iloc)=imodlsm_item 
    nbfbk_real=nbfbk_real+1
  endif

! idpre is press@body, with some doctoring      SQL location  4
  if (lodb) then
    if ( (TRIM(colname(isql))=='press@body' .or. TRIM(colname(isql))=='vertco_reference_1@body' &
      & .or. TRIM(colname(isql))=='vertco_reference_1') .and. idpre_item==nindef ) then
      idpre_item =6 
      iloc=isql
      idpre=iloc
      cobit(idpre_item)='Datum vertical coordinate'
      ifbkloc(idpre_item)=iloc
      isqlloc(iloc)=idpre_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),idpre_item,iloc,trim(cobit(idpre_item))
    endif
  elseif(luser) then
    if ( TRIM(colname(isql)) == 'press' .and. idpre_item==nindef .and. colnum(isql) /= 0  ) then
      idpre_item =6
      iloc=colnum(isql)
      idpre=iloc
      cobit(idpre_item)='Datum vertical coordinate'
      ifbkloc(idpre_item)=iloc
      isqlloc(iloc)=idpre_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    idpre_item =6 
    iloc=iloc+1
    idpre=iloc
    cobit(idpre_item)='Datum vertical coordinate'
    ifbkloc(idpre_item)=iloc
    isqlloc(iloc)=idpre_item
    nbfbk_real=nbfbk_real+1
  endif

! idval is obsvalue@body      SQL location  5
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'obsvalue@body' .or. TRIM(colname(isql)) == 'obsvalue') .and. idval_item==nindef ) then
      idval_item =8 
      iloc=isql
      idval=iloc
      cobit(idval_item)='Datum observed value'
      ifbkloc(idval_item)=iloc
      isqlloc(iloc)=idval_item
      nbfbk_real=nbfbk_real+1
      statgribParams(idval_item)=2
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),idval_item,iloc, &
         trim(cobit(idval_item)),statgribParams(idval_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'obsvalue' .and. idval_item==nindef .and. colnum(isql) /= 0 ) then
      idval_item =8
      iloc=colnum(isql)
      idval=iloc
      cobit(idval_item)='Datum observed value'
      ifbkloc(idval_item)=iloc
      isqlloc(iloc)=idval_item
      nbfbk_real=nbfbk_real+1
      statgribParams(idval_item)=2
    endif
  else
    idval_item =8 
    iloc=iloc+1
    idval=iloc
    cobit(idval_item)='Datum observed value'
    ifbkloc(idval_item)=iloc
    isqlloc(iloc)=idval_item
    nbfbk_real=nbfbk_real+1
    statgribParams(idval_item)=2
  endif

! ifgdp is fg_depar@body      SQL location  6
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fg_depar@body' .or. TRIM(colname(isql)) == 'fg_depar') .and. ifgdp_item==nindef ) then
      ifgdp_item =9
      iloc=isql
      ifgdp=iloc
      cobit(ifgdp_item)='Background departure (o-b)'
      ifbkloc(ifgdp_item)=iloc
      isqlloc(iloc)=ifgdp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ifgdp_item)=4
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),ifgdp_item,iloc, &
         trim(cobit(ifgdp_item)),statgribParams(ifgdp_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fg_depar' .and. ifgdp_item==nindef .and. colnum(isql) /= 0 ) then
      ifgdp_item =9
      iloc=colnum(isql)
      ifgdp=iloc
      cobit(ifgdp_item)='Background departure (o-b)'
      ifbkloc(ifgdp_item)=iloc
      isqlloc(iloc)=ifgdp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ifgdp_item)=4
    endif
  else
    ifgdp_item =9
    iloc=iloc+1
    ifgdp=iloc
    cobit(ifgdp_item)='Background departure (o-b)'
    ifbkloc(ifgdp_item)=iloc
    isqlloc(iloc)=ifgdp_item
    nbfbk_real=nbfbk_real+1
    statgribParams(ifgdp_item)=4
  endif

! Now define positions for forecast departure columns
  do j=1, nbr_fcdepar
   if (lodb) then
    if (j<10) then
      write(cdummy,'(A,I1)') 'fc_depar@fcdiagnostic_body_',j
    else
      write(cdummy,'(A,I2)') 'fc_depar@fcdiagnostic_body_',j
    endif
    if (TRIM(colname(isql)) == trim(cdummy) .and.  ifcdp_item(j)==nindef ) then
     i=j
     if (lfcdep_step) then
       i=fcdepar_steps_odb(j)
     endif
     ifcdp_item(j)=fcdepar_items(i)
     iloc=isql
     ifcdp(j)=iloc
     write(cobit(ifcdp_item(j)),'(A,I3,A)') 'Forecast departure ',fcdepar_steps(i),'H'
     ifbkloc(ifcdp_item(j))=iloc
     isqlloc(iloc)=ifcdp_item(j)
     nbfbk_real=nbfbk_real+1
     statgribParams(ifcdp_item(j))=fcdepar_grib(i)
     write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ifcdp_item(j),iloc,trim(cobit(ifcdp_item(j)))
    endif
   elseif (luser) then
    write(cdummy,'(A,I1)') 'fc_depar_',j
    if (TRIM(colname(isql)) == trim(cdummy) .and.  ifcdp_item(j)==nindef .and. colnum(isql) /= 0 ) then
     ifcdp_item(j)=fcdepar_items(j)
     iloc=isql
     ifcdp(j)=iloc
     write(cobit(ifcdp_item(j)),'(A,I3,A)') 'Forecast departure',fcdepar_steps(j),'H'
     ifbkloc(ifcdp_item(j))=iloc
     isqlloc(iloc)=ifcdp_item(j)
     nbfbk_real=nbfbk_real+1
    endif
   else
     ifcdp_item(j)=fcdepar_items(j)
     iloc=isql
     ifcdp(j)=iloc
     write(cobit(ifcdp_item(j)),'(A,I3,A)') 'Forecast departure',fcdepar_steps(j),'H'
     ifbkloc(ifcdp_item(j))=iloc
     isqlloc(iloc)=ifcdp_item(j)
     nbfbk_real=nbfbk_real+1
   endif
  enddo

! iandp is an_depar@body      SQL location  7
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'an_depar@body' .or. TRIM(colname(isql)) == 'an_depar') .and. iandp_item==nindef ) then
      iandp_item =10
      iloc=isql
      iandp=iloc
      cobit(iandp_item)='Analysis departure (o-a)'
      ifbkloc(iandp_item)=iloc
      isqlloc(iloc)=iandp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(iandp_item)=6
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),iandp_item,iloc, &
        trim(cobit(iandp_item)),statgribParams(iandp_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'an_depar' .and. iandp_item==nindef .and. colnum(isql) /= 0 ) then
      iandp_item =10
      iloc=colnum(isql)
      iandp=iloc
      cobit(iandp_item)='Analysis departure (o-a)'
      ifbkloc(iandp_item)=iloc
      isqlloc(iloc)=iandp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(iandp_item)=6
    endif
  else
    iandp_item =10
    iloc=iloc+1
    iandp=iloc
    cobit(iandp_item)='Analysis departure (o-a)'
    ifbkloc(iandp_item)=iloc
    isqlloc(iloc)=iandp_item
    nbfbk_real=nbfbk_real+1
    statgribParams(iandp_item)=6
  endif

! iober is obs_error@errstat      SQL location  8
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'obs_error@errstat' .or. &
     &   TRIM(colname(isql)) == 'obs_error' .or.&
      TRIM(colname(isql)) == 'final_obs_error@errstat' .or. &
     &   TRIM(colname(isql)) == 'final_obs_error') .and. iober_item==nindef ) then
      iober_item =11
      iloc=isql
      iober =iloc
      cobit(iober_item)='Obs error'
      ifbkloc(iober_item)=iloc
      isqlloc(iloc)=iober_item
      nbfbk_real=nbfbk_real+1
      statgribParams(iober_item)=8
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),iober_item,iloc, &
        trim(cobit(iober_item)),statgribParams(iober_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'obs_error' .and. iober_item==nindef .and. colnum(isql) /= 0 ) then
      iober_item =11
      iloc=colnum(isql)
      iober =iloc
      cobit(iober_item)='Obs error'
      ifbkloc(iober_item)=iloc
      isqlloc(iloc)=iober_item
      nbfbk_real=nbfbk_real+1
      statgribParams(iober_item)=8
    endif
  else
    iober_item =11
    iloc=iloc+1
    iober =iloc
    cobit(iober_item)='Obs error'
    ifbkloc(iober_item)=iloc
    isqlloc(iloc)=iober_item
    nbfbk_real=nbfbk_real+1
    statgribParams(iober_item)=8
  endif

! ifger is fg_error@errstat      SQL location  9
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fg_error@errstat' .or. TRIM(colname(isql)) == 'fg_error') .and. ifger_item==nindef ) then
      ifger_item =12
      iloc=isql
      ifger=iloc
      cobit(ifger_item)='Background error'
      ifbkloc(ifger_item)=iloc
      isqlloc(iloc)=ifger_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ifger_item)=10
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),ifger_item,iloc, &
        trim(cobit(ifger_item)),statgribParams(ifger_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fg_error' .and. ifger_item==nindef .and. colnum(isql) /= 0 ) then
      ifger_item =12
      iloc=colnum(isql)
      ifger=iloc
      cobit(ifger_item)='Background error'
      ifbkloc(ifger_item)=iloc
      isqlloc(iloc)=ifger_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ifger_item)=10
    endif
  else
    ifger_item =12
    iloc=iloc+1
    ifger=iloc
    cobit(ifger_item)='Background error'
    ifbkloc(ifger_item)=iloc
    isqlloc(iloc)=ifger_item
    nbfbk_real=nbfbk_real+1
    statgribParams(ifger_item)=10
  endif

! The update tables and fg_check words are not available 

if (.not.(lslimsql.or.lera40)) then

  ! il1dp is final@update_1
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'final@update_1' .or. TRIM(colname(isql)) == 'final') .and. il1dp_item==nindef ) then
      il1dp_item =13
      iloc=isql
      il1dp=iloc
      cobit(il1dp_item)='Lo-res ana departure update 1'
      ifbkloc(il1dp_item)=iloc
      isqlloc(iloc)=il1dp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(il1dp_item)=12
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),il1dp_item,iloc, &
        trim(cobit(il1dp_item)),statgribParams(il1dp_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'final@update_1' .and. il1dp_item==nindef .and. colnum(isql) /= 0 ) then
      il1dp_item =13
      iloc=colnum(isql)
      il1dp=iloc
      cobit(il1dp_item)='Lo-res ana departure update 1'
      ifbkloc(il1dp_item)=iloc
      isqlloc(iloc)=il1dp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(il1dp_item)=12
    endif
  else
    il1dp_item =13
    iloc=iloc+1
    il1dp=iloc
    cobit(il1dp_item)='Lo-res ana departure update 1'
    ifbkloc(il1dp_item)=iloc
    isqlloc(iloc)=il1dp_item
    nbfbk_real=nbfbk_real+1
    statgribParams(il1dp_item)=12
  endif
  
  ! ih1dp is hires@update_2     
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'hires@update_2' .or. &
      & TRIM(colname(isql)) == 'hires')  .and. ih1dp_item==nindef ) then
      ih1dp_item =14
      iloc=isql
      ih1dp=iloc
      cobit(ih1dp_item)='Hi-res bg departure update 2'
      ifbkloc(ih1dp_item)=iloc
      isqlloc(iloc)=ih1dp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ih1dp_item)=14
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),ih1dp_item,iloc, &
        trim(cobit(ih1dp_item)),statgribParams(ih1dp_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'hires@update_2' .and. ih1dp_item==nindef .and. colnum(isql) /= 0 ) then
      ih1dp_item =14
      iloc=colnum(isql)
      ih1dp=iloc
      cobit(ih1dp_item)='Hi-res bg departure update 2'
      ifbkloc(ih1dp_item)=iloc
      isqlloc(iloc)=ih1dp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ih1dp_item)=14
    endif
  else
    ih1dp_item =14
    iloc=iloc+1
    ih1dp=iloc
    cobit(ih1dp_item)='Hi-res bg departure update 2'
    ifbkloc(ih1dp_item)=iloc
    isqlloc(iloc)=ih1dp_item
    nbfbk_real=nbfbk_real+1
    statgribParams(ih1dp_item)=14
  endif
  
  ! il2dp is final@update_2      
  if (lodb) then
    if ( TRIM(colname(isql)) == 'final@update_2' .and. il2dp_item==nindef ) then
      il2dp_item =15
      iloc=isql
      il2dp=iloc
      cobit(il2dp_item)='Lo-res ana departure update 2'
      ifbkloc(il2dp_item)=iloc
      isqlloc(iloc)=il2dp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(il2dp_item)=16
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),il2dp_item,iloc, &
        trim(cobit(il2dp_item)),statgribParams(il2dp_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'final@update_2' .and. il2dp_item==nindef .and. colnum(isql) /= 0 ) then
      il2dp_item =15
      iloc=colnum(isql)
      il2dp=iloc
      cobit(il2dp_item)='Lo-res ana departure update 2'
      ifbkloc(il2dp_item)=iloc
      isqlloc(iloc)=il2dp_item
      nbfbk_real=nbfbk_real+1
      statgribParams(il2dp_item)=16
    endif
  else
    il2dp_item =15
    iloc=iloc+1
    il2dp=iloc
    cobit(il2dp_item)='Lo-res ana departure update 2'
    ifbkloc(il2dp_item)=iloc
    isqlloc(iloc)=il2dp_item
    nbfbk_real=nbfbk_real+1
    statgribParams(il2dp_item)=16
  endif
  
  ! ipbgr is fg_check_1@update   
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fg_check_1@body' .or. TRIM(colname(isql)) == 'qc_pge@body' .or.&
        TRIM(colname(isql)) == 'qc_pge') .and. ipbgr_item==nindef ) then
      ipbgr_item =16
      iloc=isql
      ipbgr=iloc
      cobit(ipbgr_item)='Probability of gross error'
      ifbkloc(ipbgr_item)=iloc
      isqlloc(iloc)=ipbgr_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ipbgr_item,iloc,trim(cobit(ipbgr_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fg_check_1' .and. ipbgr_item==nindef .and. colnum(isql) /= 0 ) then
      ipbgr_item =16
      iloc=colnum(isql)
      ipbgr=iloc
      cobit(ipbgr_item)='Probability of gross error'
      ifbkloc(ipbgr_item)=iloc
      isqlloc(iloc)=ipbgr_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ipbgr_item =16
    iloc=iloc+1
    ipbgr=iloc
    cobit(ipbgr_item)='Probability of gross error'
    ifbkloc(ipbgr_item)=iloc
    isqlloc(iloc)=ipbgr_item
    nbfbk_real=nbfbk_real+1
  endif
  
  ! ipval is fg_check_2@update  
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fg_check_2@body' .or. TRIM(colname(isql)) == 'qc_l@body' .or. &
      TRIM(colname(isql)) == 'qc_l') .and. ipval_item==nindef ) then
      ipval_item =17
      iloc=isql
      ipval=iloc
      cobit(ipval_item)='Range of possible values'
      ifbkloc(ipval_item)=iloc
      isqlloc(iloc)=ipval_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ipval_item,iloc,trim(cobit(ipval_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fg_check_2' .and. ipval_item==nindef .and. colnum(isql) /= 0 ) then
      ipval_item =17
      iloc=colnum(isql)
      ipval=iloc
      cobit(ipval_item)='Range of possible values'
      ifbkloc(ipval_item)=iloc
      isqlloc(iloc)=ipval_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ipval_item =17
    iloc=iloc+1
    ipval=iloc
    cobit(ipval_item)='Range of possible values'
    ifbkloc(ipval_item)=iloc
    isqlloc(iloc)=ipval_item
    nbfbk_real=nbfbk_real+1
  endif
endif

! ibcor is biascorr@body    
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'biascorr@body' .or. TRIM(colname(isql)) == 'biascorr') .and. ibcor_item==nindef ) then
      ibcor_item =18
      iloc=isql
      ibcor=iloc
      cobit(ibcor_item)='Bias correction of obs'
      ifbkloc(ibcor_item)=iloc
      isqlloc(iloc)=ibcor_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ibcor_item)=18
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),ibcor_item,iloc, &
        trim(cobit(ibcor_item)),statgribParams(ibcor_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'biascorr' .and. ibcor_item==nindef .and. colnum(isql) /= 0 ) then
      ibcor_item =18
      iloc=colnum(isql)
      ibcor=iloc
      cobit(ibcor_item)='Bias correction of obs'
      ifbkloc(ibcor_item)=iloc
      isqlloc(iloc)=ibcor_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ibcor_item)=18
    endif
  else
    ibcor_item =18
    iloc=iloc+1
    ibcor=iloc
    cobit(ibcor_item)='Bias correction of obs'
    ifbkloc(ibcor_item)=iloc
    isqlloc(iloc)=ibcor_item
    nbfbk_real=nbfbk_real+1
    statgribParams(ibcor_item)=18
  endif

! istid is statid@hdr (only usable if rfbk is 64-bit)  
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'statid@hdr' .or. TRIM(colname(isql)) == 'statid') &
        & .and. istid_item==nindef ) then
      istid_item =20
      iloc=isql
      istid=iloc
      cobit(istid_item)='Integer station ID'
      ifbkloc(istid_item)=iloc
      isqlloc(iloc)=istid_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),istid_item,iloc,trim(cobit(istid_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'statid' .and. istid_item==nindef .and. colnum(isql) /= 0 ) then
      istid_item =20
      iloc=colnum(isql)
      istid=iloc
      cobit(istid_item)='Integer station ID'
      ifbkloc(istid_item)=iloc
      isqlloc(iloc)=istid_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    istid_item =20
    iloc=iloc+1
    istid=iloc
    cobit(istid_item)='Integer station ID'
    ifbkloc(istid_item)=iloc
    isqlloc(iloc)=istid_item
    nbfbk_real=nbfbk_real+1
  endif

if (.not.lera40) then
  ! Variational bias correction of obs is biasctrl@body     
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'biasctrl@body' .or. TRIM(colname(isql)) == 'biasctrl' .or. &
       TRIM(colname(isql)) == 'biascorr_fg@body' .or. TRIM(colname(isql)) == 'biascorr_fg') .and. ibcctrl_item==nindef ) then
      ibcctrl_item=21
      iloc=isql
      ibcctrl=iloc
      cobit(ibcctrl_item)='Variational bias correction of obs'
      ifbkloc(ibcctrl_item)=iloc
      isqlloc(iloc)=ibcctrl_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ibcctrl_item)=20
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),ibcctrl_item,iloc, &
        trim(cobit(ibcctrl_item)),statgribParams(ibcctrl_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'biasctrl' .and. ibcctrl_item==nindef .and. colnum(isql) /= 0 ) then
      ibcctrl_item=21
      iloc=colnum(isql)
      ibcctrl=iloc
      cobit(ibcctrl_item)='Variational bias correction of obs'
      ifbkloc(ibcctrl_item)=iloc
      isqlloc(iloc)=ibcctrl_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ibcctrl_item)=20
    endif
  else
    ibcctrl_item=21
    iloc=iloc+1
    ibcctrl=iloc
    cobit(ibcctrl_item)='Variational bias correction of obs'
    ifbkloc(ibcctrl_item)=iloc
    isqlloc(iloc)=ibcctrl_item
    nbfbk_real=nbfbk_real+1
    statgribParams(ibcctrl_item)=20
  endif
endif

  ! Solar elevation is solar_elevation@reo3
  ! Only retrieved for GEMS/ozone data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'solar_elevation@reo3' .or. &
      & TRIM(colname(isql)) == 'solar_elevation@resat' .or.  &
      & TRIM(colname(isql)) == 'solar_elevation') .and. isoe_item==nindef ) then
      isoe_item=34
      iloc=isql
      isoe=iloc
      cobit(isoe_item)='Solar elevation'
      ifbkloc(isoe_item)=iloc
      isqlloc(iloc)=isoe_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),isoe_item,iloc,trim(cobit(isoe_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'solar_elevation' .and. isoe_item==nindef .and. colnum(isql) /= 0 ) then
      isoe_item=34
      iloc=colnum(isql)
      isoe=iloc
      cobit(isoe_item)='Solar elevation'
      ifbkloc(isoe_item)=iloc
      isqlloc(iloc)=isoe_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    isoe_item=34
    iloc=iloc+1
    isoe=iloc
    cobit(isoe_item)='Solar elevation'
    ifbkloc(isoe_item)=iloc
    isqlloc(iloc)=isoe_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Reo3 Quality flag is quality_retrieval@reo3
  ! Only retrieved for GEMS/ozone data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'quality_retrieval@reo3' .or. &
         & TRIM(colname(isql)) == 'quality_retrieval@resat' .or. &
         & TRIM(colname(isql)) == 'quality_retrieval') .and. &
         &  ireo3qc_item==nindef ) then
      ireo3qc_item=53
      iloc=isql
      ireo3qc=iloc
      cobit(ireo3qc_item)='Reo3 quality'
      ifbkloc(ireo3qc_item)=iloc
      isqlloc(iloc)=ireo3qc_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ireo3qc_item,iloc,trim(cobit(ireo3qc_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'quality_retrieval' .and. ireo3qc_item==nindef .and. colnum(isql) /= 0 ) then
      ireo3qc_item=53
      iloc=colnum(isql)
      ireo3qc=iloc
      cobit(ireo3qc_item)='Reo3 quality'
      ifbkloc(ireo3qc_item)=iloc
      isqlloc(iloc)=ireo3qc_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ireo3qc_item=53
    iloc=iloc+1
    ireo3qc=iloc
    cobit(ireo3qc_item)='Reo3 quality'
    ifbkloc(ireo3qc_item)=iloc
    isqlloc(iloc)=ireo3qc_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Field of view (fov)  fov@atovs 
  ! Only retrieved for radiance data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fov@atovs' .or. TRIM(colname(isql)) == 'scanpos@radiance' &
      .or. TRIM(colname(isql)) == 'scanpos') .and. ifov_item==nindef ) then
      ifov_item=38
      iloc=isql
      ifov=iloc
      cobit(ifov_item)='Field of view'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ifov_item,iloc,trim(cobit(ifov_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fov' .and. ifov_item==nindef .and. colnum(isql) /= 0 ) then
      ifov_item=38
      iloc=colnum(isql)
      ifov=iloc
      cobit(ifov_item)='Field of view'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ifov_item=38
    iloc=iloc+1
    ifov=iloc
    cobit(ifov_item)='Field of view'
    ifbkloc(ifov_item)=iloc
    isqlloc(iloc)=ifov_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Cloud cover  
  ! Only retrieved for radiance data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'cldcover@atovs' .or. &
      & TRIM(colname(isql)) == 'cldcover@radiance' .or. TRIM(colname(isql)) == 'cldcover') .and. &
      & icldcover_item==nindef ) then
      icldcover_item=42
      iloc=isql
      icldcover=iloc
      cobit(icldcover_item)='Cloud cover'
      ifbkloc(icldcover_item)=iloc
      isqlloc(iloc)=icldcover_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),icldcover_item,iloc,trim(cobit(icldcover_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'cldcover' .and. icldcover_item==nindef .and. colnum(isql) /= 0 ) then
      icldcover_item=42
      iloc=colnum(isql)
      icldcover=iloc
      cobit(icldcover_item)='Cloud cover'
      ifbkloc(icldcover_item)=iloc
      isqlloc(iloc)=icldcover_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    icldcover_item=42
    iloc=iloc+1
    icldcover=iloc
    cobit(icldcover_item)='Cloud cover'
    ifbkloc(icldcover_item)=iloc
    isqlloc(iloc)=icldcover_item
    nbfbk_real=nbfbk_real+1
  endif


  ! Field of view (fov)  incidence_angle@smos 
  ! Only retrieved for smso data, otherwise missing data indicator
  if (lodb) then
    if ((TRIM(colname(isql)) == 'incidence_angle@smos' .or. &
      & TRIM(colname(isql)) == 'incidence_angle') .and. ifov_item==nindef ) then
      ifov_item=38
      iloc=isql
      ifov=iloc
      cobit(ifov_item)='SMOS Field of Fiew'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ifov_item,iloc,trim(cobit(ifov_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fov' .and. ifov_item==nindef .and. colnum(isql) /= 0 ) then
      ifov_item=38
      iloc=colnum(isql)
      ifov=iloc
      cobit(ifov_item)='SMOS Field of View'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ifov_item=38
    iloc=iloc+1
    ifov=iloc
    cobit(ifov_item)='SMOS Field of View'
    ifbkloc(ifov_item)=iloc
    isqlloc(iloc)=ifov_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Field of view (fov)  cellno@scatt 
  ! Only retrieved for scatt data, otherwise missing data indicator
  if (lodb) then
    if ((TRIM(colname(isql)) == 'cellno@scatt' .or. TRIM(colname(isql)) == 'cellno') .and. ifov_item==nindef ) then
      ifov_item=38
      iloc=isql
      ifov=iloc
      cobit(ifov_item)='Field of Fiew'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ifov_item,iloc,trim(cobit(ifov_item)) 
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fov' .and. ifov_item==nindef .and. colnum(isql) /= 0 ) then
      ifov_item=38
      iloc=colnum(isql)
      ifov=iloc
      cobit(ifov_item)='Field of View'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ifov_item=38
    iloc=iloc+1
    ifov=iloc
    cobit(ifov_item)='Field of View'
    ifbkloc(ifov_item)=iloc
    isqlloc(iloc)=ifov_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Field of view (fov)  fov@reo3 
  ! Only retrieved for radiance data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fov@reo3' .or. TRIM(colname(isql)) == 'fov@resat' .or. &
      & TRIM(colname(isql)) == 'fov') .and. ifov_item==nindef ) then
      ifov_item=38
      iloc=isql
      ifov=iloc
      cobit(ifov_item)='Field of view'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ifov_item,iloc,trim(cobit(ifov_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fov_reo3' .and. ifov_item==nindef .and. colnum(isql) /= 0 ) then
      ifov_item=38
      iloc=colnum(isql)
      ifov=iloc
      cobit(ifov_item)='Field of view'
      ifbkloc(ifov_item)=iloc
      isqlloc(iloc)=ifov_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ifov_item=38
    iloc=iloc+1
    ifov=iloc
    cobit(ifov_item)='Field of view'
    ifbkloc(ifov_item)=iloc
    isqlloc(iloc)=ifov_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Skin temperatures retrieved from observations:  mf_stddev@body
  ! Only retrieved for certain radiance data , otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'mf_stddev@body' .or. TRIM(colname(isql)) == 'mf_stddev') &
      & .and. ioskint_item==nindef ) then
      ioskint_item=49
      iloc=isql
      ioskint=iloc
      cobit(ioskint_item)='Obs Skin Temp'
      ifbkloc(ioskint_item)=iloc
      isqlloc(iloc)=ioskint_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ioskint_item,iloc,trim(cobit(ioskint_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'mf_stddev' .and. ioskint_item==nindef .and. colnum(isql) /= 0 ) then
      ioskint_item=49
      iloc=colnum(isql)
      ioskint=iloc
      cobit(ioskint_item)='Obs Skin Temp'
      ifbkloc(ioskint_item)=iloc
      isqlloc(iloc)=ioskint_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ioskint_item=49
    iloc=iloc+1
    ioskint=iloc
    cobit(ioskint_item)='Obs Skin Temp'
    ifbkloc(ioskint_item)=iloc
    isqlloc(iloc)=ioskint_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Model skin temperature: predictor_11@atovs_pred
  ! Only retrieved for certain radiance data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'predictor_11@atovs_pred' .or. &
         TRIM(colname(isql)) == 'predictor_11') .and. imskint_item==nindef ) then
      imskint_item=50
      iloc=isql
      imskint=iloc
      cobit(imskint_item)='Model Skin Temp'
      ifbkloc(imskint_item)=iloc
      isqlloc(iloc)=imskint_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),imskint_item,iloc,trim(cobit(imskint_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'predictor_11' .and. imskint_item==nindef .and. colnum(isql) /= 0 ) then
      imskint_item=50
      iloc=colnum(isql)
      imskint=iloc
      cobit(imskint_item)='Model Skin Temp'
      ifbkloc(imskint_item)=iloc
      isqlloc(iloc)=imskint_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    imskint_item=50
    iloc=iloc+1
    imskint=iloc
    cobit(imskint_item)='Model Skin Temp'
    ifbkloc(imskint_item)=iloc
    isqlloc(iloc)=imskint_item
    nbfbk_real=nbfbk_real+1
  endif


  ! Quality indicator 1 for SATOB
  ! Only retrieved for SATOB data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'qi_1@satob' .or. TRIM(colname(isql)) == 'qi_1' &
        .or. TRIM(colname(isql)) == 'qi_fc@satob' .or. TRIM(colname(isql)) == 'qi_fc') &
        .and. iqi1_item==nindef ) then
      iqi1_item=46
      iloc=isql
      iqi1=iloc
      cobit(iqi1_item)='SATOB QI (fc)'
      ifbkloc(iqi1_item)=iloc
      isqlloc(iloc)=iqi1_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),iqi1_item,iloc,trim(cobit(iqi1_item))
    endif
  elseif (luser) then
    if ( (TRIM(colname(isql)) == 'qi_1' .or. TRIM(colname(isql)) == 'qi_fc') &
        .and. iqi1_item==nindef .and. colnum(isql) /= 0 ) then
      iqi1_item=46
      iloc=colnum(isql)
      iqi1=iloc
      cobit(iqi1_item)='SATOB QI (fc)'
      ifbkloc(iqi1_item)=iloc
      isqlloc(iloc)=iqi1_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    iqi1_item=46
    iloc=iloc+1
    iqi1=iloc
    cobit(iqi1_item)='SATOB QI (fc)'
    ifbkloc(iqi1_item)=iloc
    isqlloc(iloc)=iqi1_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Quality indicator 3 for SATOB
  ! Only retrieved for SATOB data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'qi_3@satob' .or. TRIM(colname(isql)) == 'qi_3' &
       .or. TRIM(colname(isql)) == 'qi_nofc@satob' .or. TRIM(colname(isql)) == 'qi_nofc') &
       .and. iqi3_item==nindef ) then
      iqi3_item=47
      iloc=isql
      iqi3=iloc
      cobit(iqi3_item)='SATOB QI (nofc)'
      ifbkloc(iqi3_item)=iloc
      isqlloc(iloc)=iqi3_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),iqi3_item,iloc,trim(cobit(iqi3_item))
    endif
  elseif (luser) then
    if ( ( TRIM(colname(isql)) == 'qi_3' .or. TRIM(colname(isql)) == 'qi_nofc') &
        .and. iqi3_item==nindef .and. colnum(isql) /= 0 ) then
      iqi3_item=47
      iloc=colnum(isql)
      iqi3=iloc
      cobit(iqi3_item)='SATOB QI3'
      ifbkloc(iqi3_item)=iloc
      isqlloc(iloc)=iqi3_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    iqi3_item=47
    iloc=iloc+1
    iqi3=iloc
    cobit(iqi3_item)='SATOB QI (nofc)'
    ifbkloc(iqi3_item)=iloc
    isqlloc(iloc)=iqi3_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Percentage of clear pixels only available for GEOS
  ! So only retrieved for GEOS data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'csr_pclear@body' .or. &
      & TRIM(colname(isql)) == 'csr_pclear' .or. TRIM(colname(isql)) == 'csr_pclear@radiance_body') &
      & .and. ipclear_item==nindef ) then
      ipclear_item=48
      iloc=isql
      ipclear=iloc
      cobit(ipclear_item)='% clear pixels'
      ifbkloc(ipclear_item)=iloc
      isqlloc(iloc)=ipclear_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ipclear_item,iloc,trim(cobit(ipclear_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'csr_pclear' .and. ipclear_item==nindef .and. colnum(isql) /= 0 ) then
      ipclear_item=48
      iloc=colnum(isql)
      ipclear=iloc
      cobit(ipclear_item)='% clear pixels'
      ifbkloc(ipclear_item)=iloc
      isqlloc(iloc)=ipclear_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ipclear_item=48
    iloc=iloc+1
    ipclear=iloc
    cobit(ipclear_item)='% clear pixels'
    ifbkloc(ipclear_item)=iloc
    isqlloc(iloc)=ipclear_item
    nbfbk_real=nbfbk_real+1
  endif

  ! Analysis sensitivity to observations is an_sens_obs. Only available in CCMA
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'an_sens_obs@body' .or. &
       TRIM(colname(isql)) == 'an_sens_obs')  .and. iansens_item==nindef ) then
      iansens_item=51
      iloc=isql
      iansens=iloc
      cobit(iansens_item)='An sensitivity'
      ifbkloc(iansens_item)=iloc
      isqlloc(iloc)=iansens_item
      nbfbk_real=nbfbk_real+1
      statgribParams(iansens_item)=34
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),iansens_item,iloc, &
        trim(cobit(iansens_item)),statgribParams(iansens_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'an_sens_obs' .and. iansens_item==nindef .and. colnum(isql) /= 0 ) then
      iansens_item=51
      iloc=colnum(isql)
      iansens=iloc
      cobit(iansens_item)='An sensitivity'
      ifbkloc(iansens_item)=iloc
      isqlloc(iloc)=iansens_item
      nbfbk_real=nbfbk_real+1
      statgribParams(iansens_item)=34
    endif
  else
    iansens_item=51
    iloc=iloc+1
    iansens=iloc
    cobit(iansens_item)='An sensitivity'
    ifbkloc(iansens_item)=iloc
    isqlloc(iloc)=iansens_item
    nbfbk_real=nbfbk_real+1
    statgribParams(iansens_item)=34
  endif

  
  
  ! Forecast sensitivity to observations is fc_sens_obs. Only available in CCMA
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fc_sens_obs@body' .or. TRIM(colname(isql)) == 'fc_sens_obs') &
      & .and. ifcsens_item==nindef ) then
      ifcsens_item=52
      iloc=isql
      ifcsens=iloc
      cobit(ifcsens_item)='Fc sensitivity'
      ifbkloc(ifcsens_item)=iloc
      isqlloc(iloc)=ifcsens_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ifcsens_item)=30
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vreal',isql,trim(colname(isql)),ifcsens_item,iloc,&
         trim(cobit(ifcsens_item)),statgribParams(ifcsens_item)
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fc_sens_obs' .and. ifcsens_item==nindef .and. colnum(isql) /= 0 ) then
      ifcsens_item=52
      iloc=colnum(isql)
      ifcsens=iloc
      cobit(ifcsens_item)='Fc sensitivity'
      ifbkloc(ifcsens_item)=iloc
      isqlloc(iloc)=ifcsens_item
      nbfbk_real=nbfbk_real+1
      statgribParams(ifcsens_item)=30
    endif
  else
    ifcsens_item=52
    iloc=iloc+1
    ifcsens=iloc
    cobit(ifcsens_item)='Fc sensitivity'
    ifbkloc(ifcsens_item)=iloc
    isqlloc(iloc)=ifcsens_item
    nbfbk_real=nbfbk_real+1
    statgribParams(ifcsens_item)=30
  endif

  ! idprl is press_rl@body, with some doctoring      SQL location  4
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'press_rl@body' .or. TRIM(colname(isql)) == 'vertco_reference_2@body' &
      & .or. TRIM(colname(isql)) == 'vertco_reference_2') .and. &
      &  idprl_item==nindef ) then
     idprl_item = 83
     iloc=isql
     idprl=iloc
     cobit(idprl_item)='Datum 2nd vertical coordinate'
     ifbkloc(idprl_item)=iloc
     isqlloc(iloc)=idprl_item
     nbfbk_real=nbfbk_real+1
     write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),idprl_item,iloc,trim(cobit(idprl_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'press_rl' .and. idprl_item==nindef .and. colnum(isql) /= 0 ) then
     idprl_item = 83
     iloc=colnum(isql)
     idprl=iloc
     cobit(idprl_item)='Datum 2nd vertical coordinate'
     ifbkloc(idprl_item)=iloc
     isqlloc(iloc)=idprl_item
     nbfbk_real=nbfbk_real+1
    endif
  else
   idprl_item = 83
   iloc=iloc+1
   idprl=iloc
   cobit(idprl_item)='Datum 2nd vertical coordinate'
   ifbkloc(idprl_item)=iloc
   isqlloc(iloc)=idprl_item
   nbfbk_real=nbfbk_real+1
  endif

  ! Radar elevation: only retrieved for radar data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'elevation@radar_body' .or. &
      & TRIM(colname(isql)) == 'elevation') .and. ielev_item==nindef ) then
      ielev_item=81
      iloc=isql
      ielev=iloc
      cobit(ielev_item)='Radar elevation'
      ifbkloc(ielev_item)=iloc
      isqlloc(iloc)=ielev_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ielev_item,iloc,trim(cobit(ielev_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'elevation' .and. ielev_item==nindef .and. colnum(isql) /= 0 ) then
      ielev_item=81
      iloc=colnum(isql)
      ielev=iloc
      cobit(ielev_item)='Radar elevation'
      ifbkloc(ielev_item)=iloc
      isqlloc(iloc)=ielev_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ielev_item=81
    iloc=iloc+1
    ielev=iloc
    cobit(ielev_item)='Radar elevation'
    ifbkloc(ielev_item)=iloc
    isqlloc(iloc)=ielev_item
    nbfbk_real=nbfbk_real+1
  endif
  ! Radar azimuth: only retrieved for radar data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'azimuth@radar_body' .or. &
      & TRIM(colname(isql)) == 'azimuth') .and. iazim_item==nindef ) then
      iazim_item=82
      iloc=isql
      iazim=iloc
      cobit(iazim_item)='Radar azimuth'
      ifbkloc(iazim_item)=iloc
      isqlloc(iloc)=iazim_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),iazim_item,iloc,trim(cobit(iazim_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'azimuth' .and. iazim_item==nindef .and. colnum(isql) /= 0 ) then
      iazim_item=82
      iloc=colnum(isql)
      iazim=iloc
      cobit(iazim_item)='Radar azimuth'
      ifbkloc(iazim_item)=iloc
      isqlloc(iloc)=iazim_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    iazim_item=82
    iloc=iloc+1
    iazim=iloc
    cobit(iazim_item)='Radar azimuth'
    ifbkloc(iazim_item)=iloc
    isqlloc(iloc)=iazim_item
    nbfbk_real=nbfbk_real+1
  endif

  ! iobp37 
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'ob_p37@allsky' .or. &
      & TRIM(colname(isql)) == 'ob_p37') .and. iobp37_item==nindef ) then
      iobp37_item=67
      iloc=isql
      iobp37=iloc
      cobit(iobp37_item)='ob_p37@allsky'
      ifbkloc(iobp37_item)=iloc
      isqlloc(iloc)=iobp37_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),iobp37_item,iloc,trim(cobit(iobp37_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'ob_p37' .and. iobp37_item==nindef .and. colnum(isql) /= 0 ) then
      iobp37_item=67
      iloc=colnum(isql)
      iobp37=iloc
      cobit(iobp37_item)='ob_p37@allsky'
      ifbkloc(iobp37_item)=iloc
      isqlloc(iloc)=iobp37_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    iobp37_item=67
    iloc=iloc+1
    iobp37=iloc
    cobit(iobp37_item)='ob_p37@allsky'
    ifbkloc(iobp37_item)=iloc
    isqlloc(iloc)=iobp37_item
    nbfbk_real=nbfbk_real+1
  endif

  ! ifgp37 
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'fg_p37@allsky' .or. &
      & TRIM(colname(isql)) == 'fg_p37') .and. ifgp37_item==nindef ) then
      ifgp37_item=68
      iloc=isql
      ifgp37=iloc
      cobit(ifgp37_item)='fg_p37@allsky'
      ifbkloc(ifgp37_item)=iloc
      isqlloc(iloc)=ifgp37_item
      nbfbk_real=nbfbk_real+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vreal',isql,trim(colname(isql)),ifgp37_item,iloc,trim(cobit(ifgp37_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'fg_p37' .and. ifgp37_item==nindef .and. colnum(isql) /= 0 ) then
      ifgp37_item=68
      iloc=colnum(isql)
      ifgp37=iloc
      cobit(ifgp37_item)='fg_p37@allsky'
      ifbkloc(ifgp37_item)=iloc
      isqlloc(iloc)=ifgp37_item
      nbfbk_real=nbfbk_real+1
    endif
  else
    ifgp37_item=68
    iloc=iloc+1
    ifgp37=iloc
    cobit(ifgp37_item)='fg_p37@allsky'
    ifbkloc(ifgp37_item)=iloc
    isqlloc(iloc)=ifgp37_item
    nbfbk_real=nbfbk_real+1
  endif



! Averaged kernels
if (lodb) then
 if ((TRIM(colname(isql)) == 'wak_1@reo3_body' .or. TRIM(colname(isql)) == 'wak_1' .or. &
   TRIM(colname(isql)) == 'wak_1@resat_averaging_kernel') .and. idwak_item(1)==nindef ) then
   do j=1, 50
    idwak_item(j)=600+(j-1)
    iloc=isql+(j-1)
    idwak(j)=iloc
    cobit(idwak_item(j))='wak'
    ifbkloc(idwak_item(j))=iloc
    isqlloc(iloc)=idwak_item(j)
    nbfbk_real=nbfbk_real+1
   enddo
 endif
 if ((TRIM(colname(isql)) == 'pak_1@reo3_body' .or. TRIM(colname(isql)) == 'pak_1' .or. &
   TRIM(colname(isql)) == 'pak_1@resat_averaging_kernel') .and. idpak_item(1)==nindef ) then
   do j=1, 50
    idpak_item(j)=650+(j-1)
    iloc=isql+(j-1)
    idpak(j)=iloc
    cobit(idpak_item(j))='pak'
    ifbkloc(idpak_item(j))=iloc
    isqlloc(iloc)=idpak_item(j)
    nbfbk_real=nbfbk_real+1
   enddo
 endif
 if ((TRIM(colname(isql)) == 'apak_1@reo3_body' .or. TRIM(colname(isql)) == 'apak_1'  &
    .or. TRIM(colname(isql)) == 'apak_1@resat_averaging_kernel') .and. idapak_item(1)==nindef ) then
   do j=1, 50
    idapak_item(j)=700+(j-1)
    iloc=isql+(j-1)
    idapak(j)=iloc
    cobit(idapak_item(j))='apak'
    ifbkloc(idapak_item(j))=iloc
    isqlloc(iloc)=idapak_item(j)
    nbfbk_real=nbfbk_real+1
   enddo
 endif
else
 do j=1, 50
  idwak_item(j)=600+(j-1)
  iloc=iloc+1
  idwak(j)=iloc
  cobit(idwak_item(j))='wak'
  ifbkloc(idwak_item(j))=iloc
  isqlloc(iloc)=idwak_item(j)
  nbfbk_real=nbfbk_real+1
 enddo
 do j=1, 50
  idpak_item(j)=650+(j-1)
  iloc=iloc+1
  idpak(j)=iloc
  cobit(idpak_item(j))='pak'
  ifbkloc(idpak_item(j))=iloc
  isqlloc(iloc)=idpak_item(j)
  nbfbk_real=nbfbk_real+1
 enddo
 do j=1, 50
  idapak_item(j)=700+(j-1)
  iloc=iloc+1
  idapak(j)=iloc
  cobit(idapak_item(j))='apak'
  ifbkloc(idapak_item(j))=iloc
  isqlloc(iloc)=idapak_item(j)
  nbfbk_real=nbfbk_real+1
 enddo
endif

! User defined obstat parameters (Only those defined in the SQL query are taken into account)
if (lnewparams) then
 if (lodb) then
  do ip=1, nbparams
    if (TRIM(NewParamSQL(ip)) .ne. "0" .and. TRIM(NewParamSQL(ip)) .ne. "" ) then
      if ( TRIM(colname(isql)) == TRIM(NewParamSQL(ip)) .and. newpar_item(ip)==nindef ) then
         newpar_item(ip) = NewParamNum(ip)
         iloc=isql
         newpar(ip)=iloc
         cobit(newpar_item(ip))=TRIM(NewParamName(ip))
         ifbkloc(newpar_item(ip))=iloc
         isqlloc(iloc)=newpar_item(ip)
         nbfbk_real=nbfbk_real+1
         statgribParams(newpar_item(ip))=NewParamGribNum(ip)
         write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'Vnew ',isql,trim(colname(isql)),newpar_item(ip),iloc,&
            trim(cobit(newpar_item(ip))),statgribParams(newpar_item(ip))
      endif
    endif
  enddo
elseif (luser) then
  do ip=1, nbparams
    if (TRIM(NewParamSQL(ip)) .ne. "0" .and. TRIM(NewParamSQL(ip)) .ne. "" ) then
      if ( TRIM(colname(isql)) == TRIM(NewParamSQL(ip)) .and. newpar_item(ip)==nindef .and. colnum(isql) /= 0 ) then
         newpar_item(ip) = NewParamNum(ip)
         iloc=colnum(isql)
         newpar(ip)=iloc
         cobit(newpar_item(ip))=TRIM(NewParamName(ip))
         ifbkloc(newpar_item(ip))=iloc
         isqlloc(iloc)=newpar_item(ip)
         nbfbk_real=nbfbk_real+1
         statgribParams(newpar_item(ip))=NewParamGribNum(ip)
      endif
    endif
  enddo
else
  do ip=1, nbparams
    if (TRIM(NewParamSQL(ip)) .ne. "0" .and. TRIM(NewParamSQL(ip)) .ne. "" ) then
      if ( newpar_item(ip)==nindef) then
         newpar_item(ip) = NewParamNum(ip)
         iloc=iloc+1
         newpar(ip)=iloc
         cobit(newpar_item(ip))=TRIM(NewParamName(ip))
         ifbkloc(newpar_item(ip))=iloc
         isqlloc(iloc)=newpar_item(ip)
          nbfbk_real=nbfbk_real+1
         statgribParams(newpar_item(ip))=NewParamGribNum(ip)
      endif
    endif
  enddo
 endif
endif

enddo

! Check that the real items in the SQL request are in the correct position (real items followed by integer items)
if (lodb .and. .not.lplot .and. .not.lmerge .and. .not.lfilter) then
 if (maxval(ifbkloc(:),MASK=ifbkloc(:)/=nindef) .gt. nbfbk_real) then
  call abor1('iniitemloc: Check your SQL request: Real items should be specified first')
 endif
endif

! Integer part of ODB request follows here  ----------------------- 
nbfbk_int=0
do isql=1, nc 

! irtyp extracted below from codetype@hdr    SQL location nbfbk_real+1
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'codetype@hdr' .or. &
      & TRIM(colname(isql)) == 'codetype')  .and. irtyp_item==nindef ) then
      irtyp_item =1 
      iloc=isql
      irtyp=iloc 
      cobit(irtyp_item)='Report type'
      ifbkloc(irtyp_item)=iloc
      isqlloc(iloc)=irtyp_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),irtyp_item,iloc,trim(cobit(irtyp_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'codetype' .and. irtyp_item==nindef .and. colnum(isql) /= 0 ) then
      irtyp_item =1
      iloc=colnum(isql)
      irtyp=iloc
      cobit(irtyp_item)='Report type'
      ifbkloc(irtyp_item)=iloc
      isqlloc(iloc)=irtyp_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    irtyp_item =1 
    iloc=iloc+1
    irtyp=iloc 
    cobit(irtyp_item)='Report type'
    ifbkloc(irtyp_item)=iloc
    isqlloc(iloc)=irtyp_item
    nbfbk_int=nbfbk_int+1
  endif

! iobtyp is the obstype extracted below from obstype@hdr    SQL location nbfbk_real+1
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'obstype@hdr' .or. &
      & TRIM(colname(isql)) == 'obstype') .and. iobtyp_item==nindef ) then
      iobtyp_item =71 
      iloc=isql
      iobtyp=iloc 
      cobit(iobtyp_item)='Obs type'
      ifbkloc(iobtyp_item)=iloc
      isqlloc(iloc)=iobtyp_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),iobtyp_item,iloc,trim(cobit(iobtyp_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'obstype' .and. iobtyp_item==nindef .and. colnum(isql) /= 0 ) then
      iobtyp_item =71
      iloc=colnum(isql)
      iobtyp=iloc
      cobit(iobtyp_item)='Obs type'
      ifbkloc(iobtyp_item)=iloc
      isqlloc(iloc)=iobtyp_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    iobtyp_item =71 
    iloc=iloc+1
    iobtyp=iloc 
    cobit(iobtyp_item)='Obs type'
    ifbkloc(iobtyp_item)=iloc
    isqlloc(iloc)=iobtyp_item
    nbfbk_int=nbfbk_int+1
  endif

! iobsubtyp is the subtype extracted below from subtype@hdr    SQL location nbfbk_real+1
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'subtype@hdr' .or. &
      & TRIM(colname(isql)) == 'subtype') .and. iobsubtyp_item==nindef ) then
      iobsubtyp_item =72 
      iloc=isql
      iobsubtyp=iloc 
      cobit(iobsubtyp_item)='Obs subtype'
      ifbkloc(iobsubtyp_item)=iloc
      isqlloc(iloc)=iobsubtyp_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),iobsubtyp_item,iloc,trim(cobit(iobsubtyp_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'subtype' .and. iobsubtyp_item==nindef .and. colnum(isql) /= 0 ) then
      iobsubtyp_item =72
      iloc=colnum(isql)
      iobsubtyp=iloc
      cobit(iobsubtyp_item)='Obs subtype'
      ifbkloc(iobsubtyp_item)=iloc
      isqlloc(iloc)=iobsubtyp_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    iobsubtyp_item =72 
    iloc=iloc+1
    iobsubtyp=iloc 
    cobit(iobsubtyp_item)='Obs subtype'
    ifbkloc(iobsubtyp_item)=iloc
    isqlloc(iloc)=iobsubtyp_item
    nbfbk_int=nbfbk_int+1
  endif

! ireprottype is reportype@hdr
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'reportype@hdr' .or. &
       TRIM(colname(isql)) == 'reportype') .and. ireporttype_item==nindef ) then
      ireporttype_item =85
      iloc=isql
      ireporttype=iloc
      cobit(ireporttype_item)='Datum Report type'
      ifbkloc(ireporttype_item)=iloc
      isqlloc(iloc)=ireporttype_item
      nbfbk_int=nbfbk_int+1
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'reporttype' .and. ireporttype_item==nindef .and. colnum(isql) /= 0 ) then
      ireporttype_item =85
      iloc=colnum(isql)
      ireporttype=iloc
      cobit(ireporttype_item)='Datum Report type'
      ifbkloc(ireporttype_item)=iloc
      isqlloc(iloc)=ireporttype_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    ireporttype_item =85
    iloc=iloc+1
    ireporttype=iloc
    cobit(ireporttype_item)='Datum Report type'
    ifbkloc(ireporttype_item)=iloc
    isqlloc(iloc)=ireporttype_item
    nbfbk_int=nbfbk_int+1
  endif

! istid is satellite_identifier@sat  
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'satellite_identifier@sat'                   &
        & .or. TRIM(colname(isql)) == 'satellite_identifier') .and. istid_item==nindef ) then
      istid_item =20
      iloc=isql
      istid=iloc
      cobit(istid_item)='Satellite Identifier'
      ifbkloc(istid_item)=iloc
      isqlloc(iloc)=istid_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint',isql,trim(colname(isql)),istid_item,iloc,trim(cobit(istid_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'statid' .and. istid_item==nindef .and. colnum(isql) /= 0 ) then
      istid_item =20
      iloc=colnum(isql)
      istid=iloc
      cobit(istid_item)='Satellite Identifier'
      ifbkloc(istid_item)=iloc
      isqlloc(iloc)=istid_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    istid_item =20
    iloc=iloc+1
    istid=iloc
    cobit(istid_item)='Satellite Identifier'
    ifbkloc(istid_item)=iloc
    isqlloc(iloc)=istid_item
    nbfbk_int=nbfbk_int+1
  endif

! irins is generated below using codetype@hdr and sensor@hdr    SQL location nbfbk_real+2
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'sensor@hdr' .or. TRIM(colname(isql)) == 'satellite_instrument@hdr' &
      .or. TRIM(colname(isql)) == 'satellite_instrument@sat' .or.  &
      & TRIM(colname(isql)) == 'sensor' .or. TRIM(colname(isql)) == 'satellite_instrument') &
       .and. irins_item==nindef ) then
      irins_item =3 
      iloc=isql
      irins=iloc
      cobit(irins_item)='Report instrument/sensor type'
      ifbkloc(irins_item)=iloc
      isqlloc(iloc)=irins_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),irins_item,iloc,trim(cobit(irins_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'sensor' .and. irins_item==nindef .and. colnum(isql) /= 0 ) then
      irins_item =3
      iloc=colnum(isql)
      irins=iloc
      cobit(irins_item)='Report instrument/sensor type'
      ifbkloc(irins_item)=iloc
      isqlloc(iloc)=irins_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    irins_item =3 
    iloc=iloc+1
    irins=iloc
    cobit(irins_item)='Report instrument/sensor type'
    ifbkloc(irins_item)=iloc
    isqlloc(iloc)=irins_item
    nbfbk_int=nbfbk_int+1
  endif

  ! Computation method
  if (lodb) then
   if ( (TRIM(colname(isql)) == 'comp_method@satob' .or. TRIM(colname(isql)) == 'comp_method') &
      .and. icomp_method_item==nindef ) then
     icomp_method_item=55
     iloc=isql
     icomp_method=iloc
     cobit(icomp_method_item)='SATOB computation method'
     ifbkloc(icomp_method_item)=iloc
     isqlloc(iloc)=icomp_method_item
     nbfbk_int=nbfbk_int+1
   endif
  endif

! idatastream possibly available for tovs data
  ! idatastream is datastream@sat 
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'datastream@sat' .or. &
      & TRIM(colname(isql)) == 'datastream') .and. idatastream_item==nindef ) then
      idatastream_item =54
      iloc=isql
      idatastream=iloc
      cobit(idatastream_item)='Datastream'
      ifbkloc(idatastream_item)=iloc
      isqlloc(iloc)=idatastream_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),idatastream_item,iloc,trim(cobit(idatastream_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'datastream' .and. idatastream_item==nindef .and. colnum(isql) /= 0 ) then
      idatastream_item =54
      iloc=colnum(isql)
      idatastream=iloc
      cobit(idatastream_item)='Datastream'
      ifbkloc(idatastream_item)=iloc
      isqlloc(iloc)=idatastream_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    idatastream_item =54
    iloc=iloc+1
    idatastream=iloc
    cobit(idatastream_item)='Datastream'
    ifbkloc(idatastream_item)=iloc
    isqlloc(iloc)=idatastream_item
    nbfbk_int=nbfbk_int+1
  endif

  ! Sanline scanline@atovs or scanline@ssmi
  ! Only retrieved for radiance data, otherwise missing data indicator
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'scanline@atovs' .or. TRIM(colname(isql)) == 'scanline@ssmi' .or. &
          & TRIM(colname(isql)) == 'scanline') &
          .and. iscanline_item==nindef ) then
      iscanline_item=63
      iloc=isql
      iscanline=iloc
      cobit(iscanline_item)='Scan line'
      ifbkloc(iscanline_item)=iloc
      isqlloc(iloc)=iscanline_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),iscanline_item,iloc,trim(cobit(iscanline_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'scanline' .and. iscanline_item==nindef .and. colnum(isql) /= 0 ) then
      iscanline_item=63
      iloc=colnum(isql)
      iscanline=iloc
      cobit(iscanline_item)='Scan line'
      ifbkloc(iscanline_item)=iloc
      isqlloc(iloc)=iscanline_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    iscanline_item=63
    iloc=iloc+1
    iscanline=iloc
    cobit(iscanline_item)='Scan line'
    ifbkloc(iscanline_item)=iloc
    isqlloc(iloc)=iscanline_item
    nbfbk_int=nbfbk_int+1
  endif

! irtim is time@hdr, converted    SQL location nbfbk_real+3
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'time@hdr' .or. TRIM(colname(isql)) == 'time') .and. irtim_item==nindef ) then
      irtim_item =7 
      iloc=isql
      irtim=iloc
      cobit(irtim_item)='Report time (hours)'
      ifbkloc(irtim_item)=iloc
      isqlloc(iloc)=irtim_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),irtim_item,iloc,trim(cobit(irtim_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'time' .and. irtim_item==nindef .and. colnum(isql) /= 0 ) then
      irtim_item =7
      iloc=colnum(isql)
      irtim=iloc
      cobit(irtim_item)='Report time (hours)'
      ifbkloc(irtim_item)=iloc
      isqlloc(iloc)=irtim_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    irtim_item =7 
    iloc=iloc+1
    irtim=iloc
    cobit(irtim_item)='Report time (hours)'
    ifbkloc(irtim_item)=iloc
    isqlloc(iloc)=irtim_item
    nbfbk_int=nbfbk_int+1
  endif

! idate is date@hdr    SQL location nbfbk_real+4
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'date@hdr' .or. TRIM(colname(isql)) == 'date') .and. idate_item==nindef ) then
      idate_item =19
      iloc=isql
      idate=iloc
      cobit(idate_item)='Date yyyymmdd'
      ifbkloc(idate_item)=iloc
      isqlloc(iloc)=idate_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),idate_item,iloc,trim(cobit(idate_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'date' .and. idate_item==nindef .and. colnum(isql) /= 0 ) then
      idate_item =19
      iloc=colnum(isql)
      idate=iloc
      cobit(idate_item)='Date yyyymmdd'
      ifbkloc(idate_item)=iloc
      isqlloc(iloc)=idate_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    idate_item =19
    iloc=iloc+1
    idate=iloc
    cobit(idate_item)='Date yyyymmdd'
    ifbkloc(idate_item)=iloc
    isqlloc(iloc)=idate_item
    nbfbk_int=nbfbk_int+1
  endif

! ipolarisation is polarisation@smos, converted    
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'polarisation@smos' .or. TRIM(colname(isql)) == 'polarisation')&
      & .and. ipolarisation_item==nindef ) then
      ipolarisation_item =62 
      iloc=isql
      ipolarisation=iloc
      cobit(ipolarisation_item)='SMOS polarisation'
      ifbkloc(ipolarisation_item)=iloc
      isqlloc(iloc)=ipolarisation_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),ipolarisation,iloc,trim(cobit(ipolarisation))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'polarisation' .and. ipolarisation_item==nindef .and. colnum(isql) /= 0 ) then
      ipolarisation_item =62
      iloc=colnum(isql)
      ipolarisation=iloc
      cobit(ipolarisation_item)='SMOS polarisation'
      ifbkloc(ipolarisation_item)=iloc
      isqlloc(iloc)=ipolarisation_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    ipolarisation_item =62 
    iloc=iloc+1
    ipolarisation=iloc
    cobit(ipolarisation_item)='SMOS polarisation'
    ifbkloc(ipolarisation_item)=iloc
    isqlloc(iloc)=ipolarisation_item
    nbfbk_int=nbfbk_int+1
  endif


! idsta is status@body , shifted    SQL location nbfbk_real+5
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'status@body' .or. TRIM(colname(isql)) == 'datum_status@body' .or. &
       &  TRIM(colname(isql)) == 'datum_status') .and. &
       & idsta_item==nindef ) then
      idsta_item =22
      iloc=isql
      idsta=iloc
      cobit(idsta_item)='Datum status (bits 27-30)'
      ifbkloc(idsta_item)=iloc
      isqlloc(iloc)=idsta_item
      nbfbk_int=nbfbk_int+1
    endif
  elseif (.not.luser) then
    idsta_item =22
    iloc=iloc+1
    idsta=iloc
    cobit(idsta_item)='Datum status (bits 27-30)'
    ifbkloc(idsta_item)=iloc
    isqlloc(iloc)=idsta_item
    nbfbk_int=nbfbk_int+1
  endif

! irsta is status@hdr  , shifted    SQL location nbfbk_real+6
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'status@hdr' .or. TRIM(colname(isql)) == 'report_status@hdr' .or. &
       & TRIM(colname(isql)) == 'report_status') .and. &
       & irsta_item==nindef ) then
      irsta_item =23
      iloc=isql
      irsta=iloc
      cobit(irsta_item)='report status (bits 27-30)'
      ifbkloc(irsta_item)=iloc
      isqlloc(iloc)=irsta_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),irsta_item,iloc,trim(cobit(irsta_item))
    endif
  elseif (.not.luser) then
    irsta_item =23
    iloc=iloc+1
    irsta=iloc
    cobit(irsta_item)='report status (bits 27-30)'
    ifbkloc(irsta_item)=iloc
    isqlloc(iloc)=irsta_item
    nbfbk_int=nbfbk_int+1
  endif

! irevt is event1@hdr  , shifted    SQL location nbfbk_real+7
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'event1@hdr' .or. TRIM(colname(isql)) == 'report_event1@hdr' .or. &
       & TRIM(colname(isql)) == 'report_event1') .and. &
       & irevt_item==nindef ) then
      irevt_item =24
      iloc=isql
      irevt=iloc
      cobit(irevt_item)='report/blk events (17+15bits)'
      ifbkloc(irevt_item)=iloc
      isqlloc(iloc)=irevt_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),irevt_item,iloc,trim(cobit(irevt_item))
    endif
  elseif (.not.luser) then
    irevt_item =24
    iloc=iloc+1
    irevt=iloc
    cobit(irevt_item)='report/blk events (17+15bits)'
    ifbkloc(irevt_item)=iloc
    isqlloc(iloc)=irevt_item
    nbfbk_int=nbfbk_int+1
  endif

! irspe is rdbflag@hdr (probably inconsistent with BUFR processing)    SQL location nbfbk_real+8
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'rdbflag@hdr' .or. TRIM(colname(isql)) == 'report_rdbflag@hdr' .or. &
         TRIM(colname(isql)) == 'report_rdbflag') .and. &
       & irspe_item==nindef ) then
      irspe_item =25
      iloc=isql
      irspe=iloc
      cobit(irspe_item)='report-type specific events'
      ifbkloc(irspe_item)=iloc
      isqlloc(iloc)=irspe_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),irspe_item,iloc,trim(cobit(irspe_item))
    endif
  elseif (.not.luser) then
    irspe_item =25
    iloc=iloc+1
    irspe=iloc
    cobit(irspe_item)='report-type specific events'
    ifbkloc(irspe_item)=iloc
    isqlloc(iloc)=irspe_item
    nbfbk_int=nbfbk_int+1
  endif

! idflg is anflag@body     SQL location nbfbk_real+9
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'anflag@body' .or. TRIM(colname(isql)) == 'datum_anflag@body' .or. &
       & TRIM(colname(isql)) == 'datum_anflag') .and. &
       & idflg_item==nindef ) then
      idflg_item =26
      iloc=isql
      idflg=iloc
      cobit(idflg_item)='datum flags (4+4+4+4bits 16-31)'
      ifbkloc(idflg_item)=iloc
      isqlloc(iloc)=idflg_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),idflg_item,iloc,trim(cobit(idflg_item))
    endif
  elseif (.not.luser) then
    idflg_item =26
    iloc=iloc+1
    idflg=iloc
    cobit(idflg_item)='datum flags (4+4+4+4bits 16-31)'
    ifbkloc(idflg_item)=iloc
    isqlloc(iloc)=idflg_item
    nbfbk_int=nbfbk_int+1
  endif

! idevt is event1@body , shifted    SQL location nbfbk_real+10
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'event1@body' .or. TRIM(colname(isql)) == 'datum_event1@body' .or. &
       & TRIM(colname(isql)) == 'datum_sfc_event' .or. TRIM(colname(isql)) == 'datum_event1') .and. &
       & idevt_item==nindef ) then
      idevt_item =27
      iloc=isql
      idevt=iloc
      cobit(idevt_item)='datum events (bits 4-30)'
      ifbkloc(idevt_item)=iloc
      isqlloc(iloc)=idevt_item
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),idevt_item,iloc,trim(cobit(idevt_item))
    endif
  elseif (.not.luser) then
    idevt_item =27
    iloc=iloc+1
    idevt=iloc
    cobit(idevt_item)='datum events (bits 4-30)'
    ifbkloc(idevt_item)=iloc
    isqlloc(iloc)=idevt_item
    nbfbk_int=nbfbk_int+1
  endif

! itbcloud is tbcloud@hdr
  if (lodb) then
    if ( (TRIM(colname(isql)) == 'tbcloud@hdr' .or. TRIM(colname(isql)) == 'report_tbcloud@allsky' .or. &
      TRIM(colname(isql)) == 'report_tbcloud') .and. &
      & itbcloud_item==nindef ) then
      itbcloud_item=75
      iloc=isql
      itbcloud=iloc
      cobit(itbcloud_item)='Cloud/rain status'
      ifbkloc(itbcloud_item)=iloc
      isqlloc(iloc)=itbcloud_item 
      nbfbk_int=nbfbk_int+1
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30)') 'Vint ',isql,trim(colname(isql)),itbcloud_item,iloc,trim(cobit(itbcloud_item))
    endif
  elseif (luser) then
    if ( TRIM(colname(isql)) == 'tbcloud' .and. itbcloud_item==nindef .and. colnum(isql) /= 0 ) then
      itbcloud_item=75
      iloc=colnum(isql)
      itbcloud=iloc
      cobit(itbcloud_item)='Cloud/rain status'
      ifbkloc(itbcloud_item)=iloc
      isqlloc(iloc)=itbcloud_item
      nbfbk_int=nbfbk_int+1
    endif
  else
    itbcloud_item=75
    iloc=iloc+1
    itbcloud=iloc
    cobit(itbcloud_item)='Cloud/rain status'
    ifbkloc(itbcloud_item)=iloc
    isqlloc(iloc)=itbcloud_item 
    nbfbk_int=nbfbk_int+1
  endif

! Only valid for user defined feedback data
if (luser) then
    if ( TRIM(colname(isql)) == 'active' .and. idflag_act_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_act_item=300
      iloc=colnum(isql)
      idflag_act=iloc
      cobit(idflag_act_item)='Obs Active status'
      ifbkloc(idflag_act_item)=iloc
      isqlloc(iloc)=idflag_act_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'passive' .and. idflag_pas_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_pas_item=301
      iloc=colnum(isql)
      idflag_pas=iloc
      cobit(idflag_pas_item)='Obs Passive status'
      ifbkloc(idflag_pas_item)=iloc
      isqlloc(iloc)=idflag_pas_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'rejected' .and. idflag_rej_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_rej_item=302
      iloc=colnum(isql)
      idflag_rej=iloc
      cobit(idflag_rej_item)='Obs rejection status'
      ifbkloc(idflag_rej_item)=iloc
      isqlloc(iloc)=idflag_rej_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'blacklisted' .and. idflag_blk_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_blk_item=303
      iloc=colnum(isql)
      idflag_blk=iloc
      cobit(idflag_blk_item)='Obs blacklist status'
      ifbkloc(idflag_blk_item)=iloc
      isqlloc(iloc)=idflag_blk_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'rdb_rejected' .and. idflag_rdbrej_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_rdbrej_item=304
      iloc=colnum(isql)
      idflag_rdbrej=iloc
      cobit(idflag_rdbrej_item)='Obs rdb rejection status'
      ifbkloc(idflag_rdbrej_item)=iloc
      isqlloc(iloc)=idflag_rdbrej_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'datun_redundant' .and. idflag_datredu_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_datredu_item=305
      iloc=colnum(isql)
      idflag_datredu=iloc
      cobit(idflag_datredu_item)='datum redundunt'
      ifbkloc(idflag_datredu_item)=iloc
      isqlloc(iloc)=idflag_datredu_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'level_redundant' .and. idflag_levredu_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_levredu_item=306
      iloc=colnum(isql)
      idflag_levredu=iloc
      cobit(idflag_levredu_item)='level redundunt'
      ifbkloc(idflag_levredu_item)=iloc
      isqlloc(iloc)=idflag_levredu_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'duplicate' .and. idflag_dup_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_dup_item=307
      iloc=colnum(isql)
      idflag_dup=iloc
      cobit(idflag_dup_item)='duplication status'
      ifbkloc(idflag_dup_item)=iloc
      isqlloc(iloc)=idflag_dup_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'redundant' .and. idflag_red_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_red_item=308
      iloc=colnum(isql)
      idflag_red=iloc
      cobit(idflag_red_item)='Redundant'
      ifbkloc(idflag_red_item)=iloc
      isqlloc(iloc)=idflag_red_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'varqc_flag' .and. idflag_varqc_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_varqc_item=309
      iloc=colnum(isql)
      idflag_varqc=iloc
      cobit(idflag_varqc_item)='VarQC-Flag'
      ifbkloc(idflag_varqc_item)=iloc
      isqlloc(iloc)=idflag_varqc_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'fgcheck' .and. idflag_fgchk_item==nindef .and. colnum(isql) /= 0 ) then
      idflag_fgchk_item=310
      iloc=colnum(isql)
      idflag_fgchk=iloc
      cobit(idflag_fgchk_item)='FG Check'
      ifbkloc(idflag_fgchk_item)=iloc
      isqlloc(iloc)=idflag_fgchk_item 
      nbfbk_int=nbfbk_int+1
    endif
    if ( TRIM(colname(isql)) == 'product_type' .and. iproduct_type_item==nindef .and. colnum(isql) /= 0 ) then
      iproduct_type_item=311
      iloc=colnum(isql)
      iproduct_type=iloc
      cobit(iproduct_type_item)='reo3 product type'
      ifbkloc(iproduct_type_item)=iloc
      isqlloc(iloc)=iproduct_type_item 
      nbfbk_int=nbfbk_int+1
    endif
endif

enddo


if (luser) iloc=maxval(colnum(:))


! These are virtual items, computed only in updsoft. They are not
! read from ODB. So no isqlloc() is available.

iubfg_item =28
iloc=iloc+1
iubfg=iloc
cobit(iubfg_item)='Background dept (no bias corr)'
ifbkloc(iubfg_item)=iloc
statgribParams(iubfg_item)=22


iwind_item =29
iloc=iloc+1
iwind=iloc
cobit(iwind_item)='Wind speed'
ifbkloc(iwind_item)=iloc
statgribParams(iwind_item)=24

inccv_item =30
iloc=iloc+1
inccv=iloc
cobit(inccv_item)='incremental convergence'
ifbkloc(inccv_item)=iloc

ibent_item =31
iloc=iloc+1
ibent=iloc
cobit(ibent_item)='Bennett''s diagnostic'
ifbkloc(ibent_item)=iloc

iafit_item =32
iloc=iloc+1
iafit=iloc
cobit(iafit_item)='Normalised analysis fit'
ifbkloc(iafit_item)=iloc
statgribParams(iafit_item)=26

ihbhr_item =33
iloc=iloc+1
ihbhr=iloc
cobit(ihbhr_item)='Sqrt(HBH+R)'
ifbkloc(ihbhr_item)=iloc

ibfit_item =35
iloc=iloc+1
ibfit=iloc
cobit(ibfit_item)='Normalised background fit'
ifbkloc(ibfit_item)=iloc
statgribParams(ibfit_item)=28

iarfit_item =36
iloc=iloc+1
iarfit=iloc
cobit(iarfit_item)='Relative analysis fit'
ifbkloc(iarfit_item)=iloc

ibrfit_item =37
iloc=iloc+1
ibrfit=iloc
cobit(ibrfit_item)='Relative background fit'
ifbkloc(ibrfit_item)=iloc

isigoest_item =39
iloc=iloc+1
isigoest=iloc
cobit(isigoest_item)='Est obs std error'
ifbkloc(isigoest_item)=iloc

isigbest_item =40
iloc=iloc+1
isigbest=iloc
cobit(isigbest_item)='Est bkg std error'
ifbkloc(isigbest_item)=iloc

isigaest_item =41
iloc=iloc+1
isigaest=iloc
cobit(isigaest_item)='Est ana std error'
ifbkloc(isigaest_item)=iloc

irsigoest_item =43
iloc=iloc+1
irsigoest=iloc
cobit(irsigoest_item)='Est rel obs std error'
ifbkloc(irsigoest_item)=iloc

irsigbest_item =44
iloc=iloc+1
irsigbest=iloc
cobit(irsigbest_item)='Est rel bkg std error'
ifbkloc(irsigbest_item)=iloc

irsigaest_item =45
iloc=iloc+1
irsigaest=iloc
cobit(irsigaest_item)='Est rel ana std error'
ifbkloc(irsigaest_item)=iloc

iobsnorm_item =56
iloc=iloc+1
iobsnorm=iloc
cobit(iobsnorm_item)='Normalised observation'
ifbkloc(iobsnorm_item)=iloc
statgribParams(iobsnorm_item)=32

do j=1, nbr_fcdepar
 if (ifcdp_item(j)/=nindef) then
  i=j
  if (lfcdep_step .and. fcdepar_steps_odb(j)/=-1) then
   i=fcdepar_steps_odb(j)
  endif
  ifcfit_item(j) = fcfit_items(i)
  iloc=iloc+1
  ifcfit(j)=iloc
  write(cobit(ifcfit_item(j)),'(A,I3,A)') 'Normalised Forecast departure',fcdepar_steps(i),'H'
  ifbkloc(ifcfit_item(j))=iloc
  statgribParams(ifcfit_item(j))=fcfit_grib(i)
 endif
enddo

! false alarm rate
ifar_item=86
iloc=iloc+1
ifar=iloc
cobit(ifar_item)='False alarm rate'
ifbkloc(ifar_item)=iloc
statgribParams(ifar_item)=60

! misses rate
imiss_item=87
iloc=iloc+1
imiss=iloc
cobit(imiss_item)='Misses rate'
ifbkloc(imiss_item)=iloc
statgribParams(imiss_item)=62

! hit rate
ihits_item=88
iloc=iloc+1
ihits=iloc
cobit(ihits_item)='Hit rate'
ifbkloc(ihits_item)=iloc
statgribParams(ihits_item)=64

! correct-nulls 
icorn_item=89
iloc=iloc+1
icorn=iloc
cobit(icorn_item)='correct-nulls rate'
ifbkloc(icorn_item)=iloc
statgribParams(icorn_item)=66


write(6,'(a7,i5,i5,1x,a35,i5)') 'Virtual',28,ifbkloc(28),trim(cobit(28)),statgribParams(28)
write(6,'(a7,i5,i5,1x,a35,i5)') 'Virtual',29,ifbkloc(29),trim(cobit(29)),statgribParams(29)
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',30,ifbkloc(30),trim(cobit(30))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',31,ifbkloc(31),trim(cobit(31))
write(6,'(a7,i5,i5,1x,a35,i5)') 'Virtual',32,ifbkloc(32),trim(cobit(32)),statgribParams(32)
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',33,ifbkloc(33),trim(cobit(33))
write(6,'(a7,i5,i5,1x,a35,i5)') 'Virtual',35,ifbkloc(35),trim(cobit(35)),statgribParams(35)
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',36,ifbkloc(36),trim(cobit(36))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',37,ifbkloc(37),trim(cobit(37))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',39,ifbkloc(39),trim(cobit(39))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',40,ifbkloc(40),trim(cobit(40))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',41,ifbkloc(41),trim(cobit(41))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',41,ifbkloc(41),trim(cobit(41))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',43,ifbkloc(43),trim(cobit(43))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',44,ifbkloc(44),trim(cobit(44))
write(6,'(a7,i5,i5,1x,a35)') 'Virtual',45,ifbkloc(45),trim(cobit(45))
write(6,'(a7,i5,i5,1x,a35,i5)') 'Virtual',56,ifbkloc(56),trim(cobit(56)),statgribParams(56)

! User defined obstat parameters (We treat here virtual items)
if (lnewparams) then
 do ip=1, nbparams
   if (TRIM(NewParamCOMP(ip)) .ne. "0" .and. TRIM(NewParamCOMP(ip)) .ne. "" .and. newpar_item(ip)==nindef ) then
     newpar_item(ip) = NewParamNum(ip)
     iloc=iloc+1
     newpar(ip)=iloc
     cobit(newpar_item(ip))=TRIM(NewParamName(ip))
     ifbkloc(newpar_item(ip))=iloc
     statgribParams(newpar_item(ip))=NewParamGribNum(ip)
      write(6,'(a5,i4,1x,a30,i5,i5,1x,a30,i5)') 'VNEW ',isql,'--',newpar_item(ip),iloc,&
         trim(cobit(newpar_item(ip))),statgribParams(newpar_item(ip)) 
   endif
 enddo
endif


nvirtual=iloc-nbfbk_real-nbfbk_int

! Check the existence of mandatory information
if (luser) then
  if (irtyp == nindef) call abor1('iniitemloc: codetype@hdr is mandatory. Please add it to your request')
  if (idtyp == nindef) call abor1('iniitemloc: varno@body is mandatory. Please add it to your request')
  if (irins == nindef) call abor1('iniitemloc: sensor@hdr is mandatory. Please add it to your request')
  if (irlat == nindef) call abor1('iniitemloc: lat@hdr is mandatory. Please add it to your request')
  if (irlon == nindef) call abor1('iniitemloc: lon@hdr is mandatory. Please add it to your request')
  if (istid == nindef .and. ireporttype == nindef) &
       call abor1('iniitemloc: statid@hdr or reportype@hdr is mandatory. Please add it to your request')
  if (irtim == nindef) call abor1('iniitemloc: time@hdr is mandatory. Please add it to your request')
  if (idate == nindef) call abor1('iniitemloc: date@hdr is mandatory. Please add it to your request')
  if (idval == nindef) call abor1('iniitemloc: obsvalue@body is mandatory. Please add it to your request')
  if (idpre == nindef) call abor1('iniitemloc: press@body is mandatory. Please add it to your request')
  if (ifgdp == nindef) call abor1('iniitemloc: fg_depar@body is mandatory. Please add it to your request')
  if (iandp == nindef) call abor1('iniitemloc: an_depar@body is mandatory. Please add it to your request')
  if (idflag_act == nindef) call abor1('iniitemloc: idflag_act is mandatory. Please add it to your request')
  if (idflag_blk == nindef) call abor1('iniitemloc: idflag_blk is mandatory. Please add it to your request')
  if (idflag_rej == nindef) call abor1('iniitemloc: idflag_rej is mandatory. Please add it to your request')
  if (idflag_pas == nindef) call abor1('iniitemloc: idflag_pas is mandatory. Please add it to your request')
else
  if (irtyp == nindef .and. ireporttype == nindef) &
  call abor1('iniitemloc: codetype@hdr is mandatory. Please add it to your request')
  if (idtyp == nindef) call abor1('iniitemloc: varno@body is mandatory. Please add it to your request')
  if (irins == nindef) call abor1('iniitemloc: sensor@hdr is mandatory. Please add it to your request')
  if (irlat == nindef) call abor1('iniitemloc: lat@hdr is mandatory. Please add it to your request')
  if (irlon == nindef) call abor1('iniitemloc: lon@hdr is mandatory. Please add it to your request')
  if (istid == nindef .and. ireporttype == nindef) &
  call abor1('iniitemloc: statid@hdr or reportype@hdr is mandatory. Please add it to your request')
  if (irtim == nindef) call abor1('iniitemloc: time@hdr is mandatory. Please add it to your request')
  if (idate == nindef) call abor1('iniitemloc: date@hdr is mandatory. Please add it to your request')
  if (idval == nindef) call abor1('iniitemloc: obsvalue@body is mandatory. Please add it to your request')
  if (idpre == nindef) call abor1('iniitemloc: press@body is mandatory. Please add it to your request')
  if (ifgdp == nindef) call abor1('iniitemloc: fg_depar@body is mandatory. Please add it to your request')
  if (iandp == nindef) call abor1('iniitemloc: an_depar@body is mandatory. Please add it to your request')
endif

write(6,fmt='(3(A,I3))') 'iniitemloc:Calculated nbfbk_real=',nbfbk_real, &
    & '   nbfbk_int= ',nbfbk_int,'   nvirtual=  ',nvirtual

  if (allocated(colname)) deallocate(colname)
#ifdef ODB_API_SUPPORT
  if (allocated(data_next)) deallocate(data_next)
#endif
end subroutine iniitemloc
