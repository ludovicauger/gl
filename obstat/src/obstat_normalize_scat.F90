PROGRAM obstat_normalize_scat
!
!  DESCRIPTION
!  -----------
!  Gather scatter statistics from different dates/times
!
!  INTERFACE
!  ---------
!    Standalone program
!
!  EXTERNALS
!  ---------
!    None
!
!  MODIFICATIONS
!  -------------
!
!  M. DAHOUI         ECMWF        200906         *Original*
!



IMPLICIT NONE

 
! 2. File input
!--------------
  INTEGER            :: &
    unit_in=10    ! input unit number
  CHARACTER(LEN=280)  ::  &
    file_in       ! input file

  character(LEN=80)    :: file_asc_scat

  character(LEN=160)   :: title

  INTEGER, PARAMETER  :: maxsteps=1060,&
                         maxnxscat=100,&
                         maxnyscat=100,&
                         maxlevels=50

  INTEGER :: satellite,sensor,iuscat

  integer :: dataDate, dataTime

! 3. Arrays for column selection and data
!----------------------------------------
  LOGICAL :: l_hour
  logical :: ldata, ldata_found,lswap_axis,ltime_include
  INTEGER ::  &
    date                   ,& ! date of each data recoed (yyyymmddhh) 
    date_start,date_end    ,& ! date of each data recoed (yyyymmddhh) 
    hour,hh,delt           ,& ! hour to select (if l_hour)
    nobs=0                 ,& ! total number of selected data
    ntot=0                  ! total number of read data

  integer :: nvalx, nvaly, nfacx, nfacy 

  real, allocatable :: data_in(:)

  real, allocatable :: pres_t(:), pres_b(:)

  REAL                :: &
    fac(2)                 ,& ! scaling factor for x-axis data
    miss_nc=1.e20          ,& ! missing value indicator
    zx, zy, zxm, zym, zxp, zyp ,&! one data entry for x-axis, y-axis
    zz, zzm                   ! one data entry for field to be plotted if col_zz /=-1
  
! 4. Arrays for plot specification
!---------------------------------
  CHARACTER(LEN=90)      :: &
    ctitle1="Scatterplot"      ,& ! plot title
    ctitle2=" "      ,& ! plot title
    ctitle3=" "      ,& ! plot title
    ctitle4=" "      ,& ! plot title
    ctext_h=" "  
  CHARACTER(LEN=40)      :: &
    ctext=" " ,& ! plot title
    ctext_zz=" " ,&     ! title of field that's being plotted
    unit_yx(2)=" "   ,& ! unit for both axes
    title_yx(2)=" "  ,& !
    titlep_yx(2)=" " ,& ! title for data on both axes
    titlem_yx(2)=" "    ! title for subtracted data on both axes
  CHARACTER (LEN=12):: ctem
  CHARACTER (LEN=16):: cdate_start=" ", cdate_end=" "
  CHARACTER (LEN=3) :: cpress
  REAL                   :: &
    bin_min_yx(2)=(/0.,0./)     ,& ! min for x and y axis
    bin_max_yx(2)=(/100.,100./) ,& ! max for x and y axis
    bin_inc_yx(2)=(/1.,1./)     ,& ! inc for x and y axis
    bin_tic_yx(2)=(/10.,10./)   ,&
    level(maxlevels)   ! tick frequency for x and y axis

! 5. variables for statistics (part of Jean Bidlots original program)
!    and plotting subroutine
!---------------------------------------------------------------------
  REAL ::  &
    XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR ,&
    sumx,sumy,sumxx,sumyy,sumxy,sumxy2 ,&
    colp_dat_yx_min(2),colp_dat_yx_max(2)   ,& ! min, max of axis values
    colm_dat_yx_min(2),colm_dat_yx_max(2)    ! min, max of subtracted data values

  real :: xpt, xptd, xhelp,yhelp,sid,rv
 
  CHARACTER (LEN=80):: &
    txt1=" "        ! help string

  LOGICAL :: &
    l_rel =.false.   ,& ! switch to plot relative differences
    l_mean=.true.    ,& ! switch to get dots at mean y for each z bin
    l_corr=.false.   ,& ! switch to add additional text on stats
                        ! (e.g. for fg versus ana : bias,rms,corr coeff)
    l_level_list=.true. ! =false: interval used for plotting
                        ! = true: level list used for plotting

  LOGICAL :: lct, ltstart, ltend

  INTEGER          :: &
    nlevels         ,&
    nbinx,nbiny     ,& ! numberof bins on y,x axis
    ibin_x,ibin_y    ! index bins on y,x axis
                      ! loop

  REAL, ALLOCATABLE:: &
    biny(:)         ,&
    binx(:)         ,&
    array(:,:)      ,&
    array_zz(:,:) 

  INTEGER :: isel_chan, isel_flag

  INTEGER :: itime, idate,idate1,itime1,idate2,itime2,idate2_t,itime2_t,ip,count_t,index_s,index_e
  INTEGER :: iyymmddhh,iyymmddhh_e,iyymmddhh1,iyymmddhh2,it,ict,il,iy,if,ia,iaa
  INTEGER :: ill, iyy, iff, ix, isctx, iscty, iscb,i,j

  CHARACTER (LEN=10):: &
    cmin,cmax   

  CHARACTER (LEN=20):: scat_it_x, scat_it_y, scat_it
  CHARACTER (LEN=10):: isel_area
  CHARACTER (LEN=20):: cflag

  INTEGER :: binx_id, biny_id

  INTEGER :: IGsat, IGsensor,nblev,nbflag,nbscateritems,nbareas
  INTEGER, ALLOCATABLE :: scatitemx(:), scatitemy(:),flagsel(:)
  CHARACTER (LEN=10), allocatable :: areas(:) 

  CHARACTER (LEN=80), allocatable :: scatitemx_names(:)
  CHARACTER (LEN=80), allocatable :: scatitemy_names(:)

  INTEGER, ALLOCATABLE :: times(:), times_in(:)
  REAL, ALLOCATABLE :: zbinx(:,:),zbiny(:,:),&
                       zincx(:), zincy(:)
  REAL, ALLOCATABLE :: zmaxx(:),zminx(:),zmaxy(:),zminy(:),&
                       zsumx(:),zsumy(:),zsumxx(:),zsumyy(:),&
                       zsumxy(:),zsumxy2(:) 
  INTEGER, ALLOCATABLE :: nxscat(:),nyscat(:)
  INTEGER, ALLOCATABLE :: nsumxy(:,:,:)

  CHARACTER(LEN=20) :: ckey
  CHARACTER(LEN=240) :: cline
  REAL :: zbinx0, zbiny0,zincxt, zincyt
 
  REAL :: zmaxxt,zminxt,zmaxyt,zminyt,&
                       zsumxt,zsumyt,zsumxxt,zsumyyt,&
                       zsumxyt,zsumxy2t
  INTEGER :: nxscatt,nyscatt,nsumt
  INTEGER, ALLOCATABLE :: nsumxyt(:,:)

  CHARACTER (LEN=240):: &
    mode         ,&! calling mode / data type
    mode_title     ! calling mode / data type

type struct4D
  integer :: nxscat, nyscat
  integer, dimension(:,:,:), pointer :: scat4D
  integer, dimension(:), pointer :: nsum
  real, dimension(:), pointer :: zbinx, zbiny
  real, dimension(:), pointer :: zmaxx, zminx
  real, dimension(:), pointer :: zmaxy, zminy
  real, dimension(:), pointer :: zsumx, zsumy
  real, dimension(:), pointer :: zsumxx, zsumyy
  real, dimension(:), pointer :: zsumxy, zsumxy2
  real :: zincx, zincy,zbinx00,zbiny00
end type struct4D

type strucscat
  type(struct4D), dimension(:,:,:), pointer :: ScatG
end type strucscat

type(strucscat) :: statscat

! 6. Namelist input
!--------------------

!-------------------------------------------------------------------------------
! Begin program sat_scat_plot
!-------------------------------------------------------------------------------
 NAMELIST /input/file_in,date_start,date_end
 PRINT*,'BEGIN of normalize_scat'

 date_start=-1     !Default, cover all the period
 date_end=-1       !Default, cover all the period


 read(*,input)

 if (TRIM(file_in) == "" ) then
   PRINT*, "No scat file to normalize. Abort"
   STOP
 endif

 
!-------------------------------------------------------------------------------
! Section 0: set up defaults
!-------------------------------------------------------------------------------
  nlevels=2
  level(1)=1.
  level(2)=100.

  allocate (times_in(maxsteps))

  OPEN(unit_in,file=file_in,FORM='formatted',STATUS='OLD',ERR=200)
  PRINT*,'Opened file_in ',TRIM(file_in)


  count_t=1
  ict=1
  lct=.false.
  read_loop: DO

   ltime_include=.false.
   read(unit_in,'(a15)',END=100) ckey
   if (ckey(1:15) /= "#obstat scatter") backspace(unit_in)

   read(unit_in,'(a7,1x,2(i8.8,1x,i4.4,1x),i3.3,1x,i3.3,1x,i3.3,1x,i3.3,1x,i3.3,1x,I1)',END=100) &
      ckey,idate,itime,idate2_t,itime2_t,IGsat,IGsensor,nbscateritems,nblev,nbflag,nbareas
   !WRITE(*,*) "SCAT FILE HEADER=",idate,itime,IGsat,IGsensor,nbscateritems,nblev,nbflag,nbareas
   read(unit_in,'(a6,2x,a160)') ckey,title

   iyymmddhh=(idate*100)+itime/100
   iyymmddhh_e=(idate2_t*100)+itime2_t/100


   if ( (date_start .eq. -1 .and. date_end .eq. -1) .OR. (iyymmddhh .ge. date_start .and. iyymmddhh_e .le. date_end)) then 
     ltime_include=.true.
   endif
   if (ltime_include) then
    if ( count_t == 1 ) then
      times_in(count_t)=iyymmddhh
      count_t=count_t+1
      iyymmddhh1=iyymmddhh
      iyymmddhh2=iyymmddhh_e
    else
      lct=.false.
      looptime1: do i=1, count_t
        if ( iyymmddhh == times_in(i) ) then
           ict=i
           lct=.true.
           exit looptime1
        endif
      enddo looptime1
      if (.not.lct) then
         times_in(count_t)=iyymmddhh
         ict=count_t
         count_t=count_t+1
      endif
    endif
    if ( iyymmddhh1 .gt. iyymmddhh ) then
        iyymmddhh1=iyymmddhh
    endif
    if ( iyymmddhh2 .lt. iyymmddhh_e ) then
        iyymmddhh2=iyymmddhh_e
    endif
   endif

    if (.not.allocated(scatitemx)) ALLOCATE(scatitemx(nbscateritems))
    if (.not.allocated(scatitemy)) ALLOCATE(scatitemy(nbscateritems))
    if (.not.allocated(flagsel)) ALLOCATE(flagsel(nbflag))
    if (.not.allocated(areas)) ALLOCATE(areas(nbareas))
    read(unit_in,'(a6,1x,a)') ckey, cpress

    if (trim(cpress) == 'yes') then
     allocate(pres_t(nblev))
     allocate(pres_b(nblev))
     read(unit_in,fmt='(a240)') cline
     read(cline,fmt=*) ckey,(pres_t(il),il=1,nblev)
     read(unit_in,fmt='(a240)') cline
     read(cline,fmt=*) ckey,(pres_b(il),il=1,nblev)
    endif

    read(unit_in,*) scatitemx(:)
    read(unit_in,*) scatitemy(:)
    read(unit_in,*) flagsel(:)
    read(unit_in,*) areas(:)


    if (.not. allocated(scatitemx_names)) allocate(scatitemx_names(nbscateritems))
    if (.not. allocated(scatitemy_names)) allocate(scatitemy_names(nbscateritems))

    do ia=1, nbscateritems
     read(unit_in,'(a)') scatitemx_names(ia)
     read(unit_in,'(a)') scatitemy_names(ia)
    enddo 


    if (.not.associated(statscat%ScatG)) then
      allocate(statscat%ScatG(nbareas,nblev,nbscateritems))
      do ia=1, nbareas
       do il=1, nblev
        do iy=1, nbscateritems
          nullify(statscat%ScatG(ia,il,iy)%scat4D)
        enddo
       enddo
      enddo
    endif



    ldata=.false.
    ldata_found=.false.
    lswap_axis=.false.
    do ia=1, nbareas
    do il=1, nblev
     do iy=1, nbscateritems
       do if=1, nbflag
         read(unit_in,'(a15,1x,5(i3.3,1x),4(f8.2,1x),2(i3.3,1x))') ckey,iaa,ill,iff,isctx,iscty,&
           zbinx0,zbiny0,zincxt,zincyt,nxscatt,nyscatt
          read(unit_in,'(a13,1x,a)') ckey,cline
          read(cline,fmt=*)  zmaxxt,zminxt,zmaxyt,zminyt,zsumxt,zsumyt,&
                 zsumxxt,zsumyyt,zsumxyt,zsumxy2t,nsumt

         allocate(nsumxyt(nxscatt,nyscatt))
         if (.not.associated(statscat%ScatG(ia,il,iy)%scat4D)) then
           allocate(statscat%ScatG(ia,il,iy)%scat4D(nbflag,nxscatt,nyscatt))
           allocate(statscat%ScatG(ia,il,iy)%zmaxx(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zmaxy(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zminx(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zminy(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zsumx(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zsumy(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zsumxx(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zsumyy(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zsumxy(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%zsumxy2(nbflag))
           allocate(statscat%ScatG(ia,il,iy)%nsum(nbflag))
           statscat%ScatG(ia,il,iy)%scat4D(:,:,:)=0.
           statscat%ScatG(ia,il,iy)%zmaxx(:)=0
           statscat%ScatG(ia,il,iy)%zmaxy(:)=0
           statscat%ScatG(ia,il,iy)%zminx(:)=0
           statscat%ScatG(ia,il,iy)%zminy(:)=0
           statscat%ScatG(ia,il,iy)%zsumx(:)=0
           statscat%ScatG(ia,il,iy)%zsumy(:)=0
           statscat%ScatG(ia,il,iy)%zsumxx(:)=0
           statscat%ScatG(ia,il,iy)%zsumyy(:)=0
           statscat%ScatG(ia,il,iy)%zsumxy(:)=0
           statscat%ScatG(ia,il,iy)%zsumxy2(:)=0
         endif
 
         do ix=1,nxscatt
            read(unit_in,*) nsumxyt(ix,:)
         enddo
         read(unit_in,'(a)') ckey 
 
         if (ltime_include) then
          statscat%ScatG(ia,il,iy)%zbinx00=zbinx0
          statscat%ScatG(ia,il,iy)%zbiny00=zbiny0
          statscat%ScatG(ia,il,iy)%zincx=zincxt
          statscat%ScatG(ia,il,iy)%zincy=zincyt
          statscat%ScatG(ia,il,iy)%nxscat=nxscatt
          statscat%ScatG(ia,il,iy)%nyscat=nyscatt
  
          statscat%ScatG(ia,il,iy)%scat4D(if,:,:)=statscat%ScatG(ia,il,iy)%scat4D(if,:,:)+nsumxyt(:,:)
          statscat%ScatG(ia,il,iy)%zmaxx(if)=max(statscat%ScatG(ia,il,iy)%zmaxx(if),zmaxxt)
          statscat%ScatG(ia,il,iy)%zminx(if)=min(statscat%ScatG(ia,il,iy)%zminx(if),zminxt)
          statscat%ScatG(ia,il,iy)%zmaxy(if)=max(statscat%ScatG(ia,il,iy)%zmaxy(if),zmaxyt)
          statscat%ScatG(ia,il,iy)%zminy(if)=min(statscat%ScatG(ia,il,iy)%zminy(if),zminyt)
          statscat%ScatG(ia,il,iy)%zsumx(if)=statscat%ScatG(ia,il,iy)%zsumx(if)+zsumxt
          statscat%ScatG(ia,il,iy)%zsumy(if)=statscat%ScatG(ia,il,iy)%zsumy(if)+zsumyt
          statscat%ScatG(ia,il,iy)%zsumxx(if)=statscat%ScatG(ia,il,iy)%zsumxx(if)+zsumxxt
          statscat%ScatG(ia,il,iy)%zsumyy(if)=statscat%ScatG(ia,il,iy)%zsumyy(if)+zsumyyt
          statscat%ScatG(ia,il,iy)%zsumxy(if)=statscat%ScatG(ia,il,iy)%zsumxy(if)+zsumxyt
          statscat%ScatG(ia,il,iy)%zsumxy2(if)=statscat%ScatG(ia,il,iy)%zsumxy2(if)+zsumxy2t
          statscat%ScatG(ia,il,iy)%nsum(if)=sum(statscat%ScatG(ia,il,iy)%scat4D(if,:,:))
         endif
       enddo
      enddo
     enddo
   enddo

  enddo read_loop
200 CONTINUE
100 CONTINUE
  count_t=count_t-1

  idate1=iyymmddhh1/100
  itime1=100*(iyymmddhh1-idate1*100)
  idate2=iyymmddhh2/100
  itime2=100*(iyymmddhh2-idate2*100)

  write(file_asc_scat,'(A,A1,I10,A1,I10)') TRIM(file_in),'_',times_in(1),'_',times_in(count_t)
  iuscat=80
  
  open(iuscat,file=file_asc_scat,ACCESS='SEQUENTIAL',FORM='FORMATTED')

    write(iuscat,'(a15)') '#obstat scatter'

    write(iuscat,'(a7,1x,2(i8.8,1x,i4.4,1x),i3.3,1x,i3.3,1x,i3.3,1x,i3.3,1x,i3.3,1x,I1)')  &
    "HEADER=",iDate1,iTime1,idate2,itime2,IGsat,IGsensor,nbscateritems,&
    nblev, nbflag,nbareas
    write(iuscat,'(a,2x,a)') "title=",trim(title)
    write(iuscat,'(a,1x,a)') "press=",cpress
    if (trim(cpress) == 'yes') then
      write(iuscat,'(''pres_t= '', 25(F7.0,1X))') pres_t(:)
      write(iuscat,'(''pres_b= '', 25(F7.0,1X))') pres_b(:)
    endif

  write(iuscat,*) scatitemx(:)
  write(iuscat,*) scatitemy(:)
  write(iuscat,*) flagsel(:)
  write(iuscat,*) areas(:)

  do ia=1, nbscateritems
    write(iuscat,'(a)') scatitemx_names(ia)
    write(iuscat,'(a)') scatitemy_names(ia)
  enddo 

   do ia=1, nbareas
   do il=1, nblev
    do iy=1, nbscateritems
      do if=1, nbflag
  
     write(iuscat,'(a,1x,5(i3.3,1x),4(f8.2,1x),2(i3.3,1x))') "BEGIN SCATITEM ", ia, il, &
       flagsel(if), &
       scatitemx(iy),scatitemy(iy),statscat%ScatG(ia,il,iy)%zbinx00,&
          statscat%ScatG(ia,il,iy)%zbiny00,&
          statscat%ScatG(ia,il,iy)%zincx,statscat%ScatG(ia,il,iy)%zincy,&
          statscat%ScatG(ia,il,iy)%nxscat,statscat%ScatG(ia,il,iy)%nyscat

     write(iuscat,'(a,11(E15.8,1x))') "GLOBAL STATS ", statscat%ScatG(ia,il,iy)%zmaxx(if),&
       statscat%ScatG(ia,il,iy)%zminx(if),statscat%ScatG(ia,il,iy)%zmaxy(if),&
       statscat%ScatG(ia,il,iy)%zminy(if),statscat%ScatG(ia,il,iy)%zsumx(if),&
       statscat%ScatG(ia,il,iy)%zsumy(if),statscat%ScatG(ia,il,iy)%zsumxx(if),&
       statscat%ScatG(ia,il,iy)%zsumyy(if),statscat%ScatG(ia,il,iy)%zsumxy(if),&
       statscat%ScatG(ia,il,iy)%zsumxy2(if),real(statscat%ScatG(ia,il,iy)%nsum(if))
     do ix=1, statscat%ScatG(ia,il,iy)%nxscat
       write(iuscat,*)  statscat%ScatG(ia,il,iy)%scat4D(if,ix,:)
     enddo
     write(iuscat,'(a,1x,i2.2)') "END SCATITEM "

       enddo
     enddo
   enddo
   enddo

  close(iuscat)

END PROGRAM obstat_normalize_scat

