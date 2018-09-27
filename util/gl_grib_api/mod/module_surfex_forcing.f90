module surfex_forcing

USE glkind, ONLY: jpim,jprb
USE typez, ONLY : grib_api_key
USE grib_api_list, ONLY: unit_of_time
USE namelist_control, ONLY : pppkey,lwrite_pponly,yforcing_filetype,time_unit

implicit none

save

INTEGER(KIND=jpim),PARAMETER                 :: sfxdim=11
INTEGER(KIND=jpim),PARAMETER                 :: sfxdim_const=4
INTEGER(KIND=jpim)                           :: sfx_t_ind
CHARACTER(LEN=20),DIMENSION(sfxdim)          :: sfxvar
CHARACTER(LEN=20),DIMENSION(sfxdim_const)    :: sfxvar_const
CHARACTER(LEN=200),allocatable,DIMENSION(:)  :: infiles 
CHARACTER(LEN=6)  :: MODEL
INTEGER(KIND=jpim)           :: YEAR
INTEGER(KIND=jpim)           :: MONTH
INTEGER(KIND=jpim)           :: DAY
REAL(KIND=jprb)              :: TIME
INTEGER(KIND=jpim)           :: NPOINTS               ! number of forcing points
INTEGER(KIND=jpim)           :: NTIMES                ! number of forcing time-step in input file
REAL(KIND=jprb)              :: ZTSTEPFRC             ! time step of atmospheric forcing (s)
LOGICAL                      :: initialized=.false.
LOGICAL                      :: dateset=.false.
INTEGER(KIND=jpim)           :: newdate,newtime
!
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PCO2      ! CO2 concentration (kg/m3) 
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PDIR_SW   ! Solar direct   radiation (W/m2)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PSCA_SW   ! Solar diffused radiation (W/m2)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PLW       ! Longwave radiation (W/m2)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PWINDSPEED! Wind speed (m/s)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PWINDDIR  ! Wind dir. (deg. from N, clockwise)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PRAIN     ! rain rate (kg/m2/s)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PSNOW     ! snow rate (kg/m2/s)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PTA       ! temperature (K)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PQA       ! humidity (kg/m3)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: PPS       ! pressure (Pa)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:)      :: PZREF     ! height of temperature forcing (m)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:)      :: PUREF     ! height of wind forcing (m)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:)      :: PZS       ! orography (m)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:)      :: PLON      ! longitude (degrees)
REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:)      :: PLAT      ! latitude  (degrees)

REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)    :: LASTACC   

TYPE(grib_api_key) :: forcing_key

contains

subroutine setup_model()
  implicit none
  integer(KIND=jpim) :: i 
 
  sfxvar(1)='PCO2'      
  sfxvar(2)='PDIR_SW'
  sfxvar(3)='PSCA_SW'
  sfxvar(4)='PLW'
  sfxvar(5)='PWINDSPEED'
  sfxvar(6)='PWINDDIR'
  sfxvar(7)='PRAIN'
  sfxvar(8)='PSNOW'
  sfxvar(9)='PTA'
  sfxvar(10)='PQA'
  sfxvar(11)='PPS'
  sfxvar_const(1)='PZREF'
  sfxvar_const(2)='PUREF'
  sfxvar_const(3)='PLON'
  sfxvar_const(4)='PLAT'

  do i=1,sfxdim
    ! Order is important!!!
    select case(trim(sfxvar(i)))
      case('PCO2')
        select case(trim(model))
          case("ALARO")
            PPPKEY(i:i)%pid = -99
            PPPKEY(i:i)%levtype = '#'
            PPPKEY(i:i)%level = -99
            PPPKEY(i:i)%tri = -99
          case("AROME")
            !!!!!! Should have a parameter?
            PPPKEY(i:i)%pid = -99
            PPPKEY(i:i)%levtype = '#'
            PPPKEY(i:i)%level = -99
            PPPKEY(i:i)%tri = -99
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i)) 
            call abort
        end select
      case('PDIR_SW')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid = 117
            PPPKEY(i:i)%levtype = 'heightAboveGround'
            PPPKEY(i:i)%level =   0
            PPPKEY(i:i)%tri =   4
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case('PSCA_SW')
        select case(trim(model))
          case("ALARO","AROME")
            !!! Should be possible to find from files?
            PPPKEY(i:i)%pid = -99
            PPPKEY(i:i)%levtype = '#'
            PPPKEY(i:i)%level = -99
            PPPKEY(i:i)%tri = -99
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case('PLW')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid = 115
            PPPKEY(i:i)%levtype = 'heightAboveGround'
            PPPKEY(i:i)%level =   0
            PPPKEY(i:i)%tri =   4
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case('PWINDSPEED')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid =  32
            PPPKEY(i:i)%levtype = 'hybrid'
            PPPKEY(i:i)%level =  -1
            PPPKEY(i:i)%tri =   0
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case('PWINDDIR')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid =  31
            PPPKEY(i:i)%levtype = 'hybrid'
            PPPKEY(i:i)%level =  -1
            PPPKEY(i:i)%tri =   0
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case('PRAIN')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid = 181
            PPPKEY(i:i)%levtype = 'hybrid'
            PPPKEY(i:i)%level =   0
            PPPKEY(i:i)%tri =   4
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i)) 
            call abort
        end select
      case('PSNOW')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid = 185  
            PPPKEY(i:i)%levtype = 'hybrid'
            PPPKEY(i:i)%level =   0
            PPPKEY(i:i)%tri =   4
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case('PTA')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid =  11
            PPPKEY(i:i)%levtype = 'hybrid'
            PPPKEY(i:i)%level =  -1
            PPPKEY(i:i)%tri =   0
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i)) 
            call abort
        end select
      case('PQA')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid =  51
            PPPKEY(i:i)%levtype = 'hybrid'
            PPPKEY(i:i)%level =  -1
            PPPKEY(i:i)%tri =   0
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case('PPS')
        select case(trim(model))
          case("ALARO","AROME")
            PPPKEY(i:i)%pid =   1
            PPPKEY(i:i)%levtype = 'heightAboveGround'
            PPPKEY(i:i)%level =   0
            PPPKEY(i:i)%tri =   0
          case default
            write(*,*) 'ERROR: Model ',trim(model),' is not defined for ',trim(sfxvar(i))
            call abort
        end select
      case default
        write(*,*) 'The needed SURFEX forcing variable ',trim(sfxvar(i)),' is not implemented!'
        call abort
    end select
  enddo

  ! Z0 is sfxdim+1
  select case(trim(model))
    case("ALARO","AROME")
      PPPKEY(sfxdim+1:sfxdim+1)%pid =   6
      PPPKEY(sfxdim+1:sfxdim+1)%levtype = 'heightAboveGround'
      PPPKEY(sfxdim+1:sfxdim+1)%level =   0
      PPPKEY(sfxdim+1:sfxdim+1)%tri =   0
  end select 
end subroutine setup_model

! Routine for constant surfex forcing values that are found in the input file
subroutine set_surfex_forc_z0(nx,ny,field_in)
  use interpol, only : setup_interpol
  use namelist_control, only : printlev,outgeo
  use konstants,only : gravit

  implicit none
  integer(KIND=jpim),INTENT(IN)                :: nx,ny
  real(kind=jprb),dimension(nx,ny),intent(in)  :: field_in
  real(kind=jprb),dimension(nx*ny)             :: field

  if (sfx_t_ind /= 1 ) then
    write(*,*) 'This routine should only be called for the first file!'
    call abort
  else
    ! First time this routine is called we set the dimensions from the grib file
    if ( .not.initialized ) then
      ! Dimension
      npoints=outgeo%nlon*outgeo%nlat
      call allocate_forcing_arrays
      ! Setup interpolation to get lat/lon field
      CALL setup_interpol(outgeo,outgeo)
    endif
  endif

  call convert2dto1d(nx,ny,field_in,field)

  if ( printlev > 1 ) write(*,*) 'Setting PZS',field_in(1,1)
  PZS=max(0._jprb,field)/gravit

end subroutine

! Routine for constant surfex forcing values that are taken from the geometry
subroutine set_surfex_const_forc(nx,ny)
  use grib_api_list, only : glist,nhead
  use interpol, only : lon,lat
  use konstants,only : gravit,epsilo,rair
  use namelist_control, only : printlev,outgeo
  implicit none
  integer(KIND=jpim)                 :: i
  integer(kind=jpim),intent(in)      :: nx,ny
  integer(kind=jpim)                 :: nhor
  integer(KIND=jpim)                 :: ii
  real(kind=jprb),dimension(nx*ny)   :: field
  real(kind=jprb),dimension(nx*ny,2) :: ph
  real(kind=jprb),dimension(nx*ny)   :: pf
  real(kind=jprb)                    :: tv,zepsm1,tlapse

  if ( .not.initialized ) then
    write(*,*) 'This routine should not be called if not initialized first!'
    call abort
  endif

  if (sfx_t_ind /= 1 ) then
    write(*,*) 'This routine should only be called for the first file!'
    call abort
  endif
 
  if ( printlev > 1 ) write(*,*) 'Setting constant values from first file'
  nhor=nx*ny
  do i=1,sfxdim_const
    select case(trim(model))
      case("ALARO","AROME")
        select case (trim(sfxvar_const(i)))
          case('PLON')
            call convert2dto1d(nx,ny,lon,field)
          case('PLAT')
            call convert2dto1d(nx,ny,lat,field)
          case('PUREF','PZREF')
            ! Calculate height for lowest model level
            ! Needs PTA,PPS and PQA from first time step
            ph(:,2)=pps(1,:)
            ph(:,1)=glist(nhead)%ahalf(outgeo%nlev)+glist(nhead)%bhalf(outgeo%nlev)*pps(1,:)
            pf(:)  =glist(nhead)%afull(outgeo%nlev)+glist(nhead)%bfull(outgeo%nlev)*pps(1,:)
            zepsm1 = 1._jprb/epsilo - 1._jprb
            tlapse = 0.0065_jprb
            do ii=1,nhor
              tv=(1._jprb+zepsm1*pqa(1,ii))*pta(1,ii)
              field(ii)=log( ph(ii,2)/pf(ii) )*rair*tv
            enddo
            field=field/gravit
       end select
    end select

    if ( printlev > 2 ) write(*,*) 'Setting ',sfxvar_const(i),field(1)

    ! Assign variables
    select case(trim(sfxvar_const(i)))
      case("PZREF")
        PZREF(:)=field
      case("PUREF")
        PUREF(:)=field
      case("PLON")
        PLON(:)=field
      case("PLAT")
        PLAT(:)=field
    end select
    if ( printlev > 2 ) write(*,*) 'Variable set'
  enddo
end subroutine set_surfex_const_forc

! General Routine for surfex forcing values that are found in the input file
! Values are possibly scaled/modified
subroutine make_surfex_compatible(i,nx,ny,field_in)
  use grib_api_list, only : glist,nhead
  use interpol, only : setup_interpol
  use namelist_control, only : printlev,outgeo,pppkey

  implicit none
  integer(KIND=jpim),INTENT(IN)                :: i,nx,ny
  integer(KIND=jpim)                           :: ii
  real(kind=jprb),dimension(nx,ny),intent(in)  :: field_in
  real(kind=jprb),dimension(nx*ny)             :: field,tmp
  integer(kind=jpim)                           :: basedate,basetime,validdate,validtime
  integer(kind=jpim)                           :: tstep,hours,minutes,seconds

  ! First time this routine is called we set the dimensions from the grib file
  if ( .not.initialized ) then
    ! Dimension
    npoints=outgeo%nlon*outgeo%nlat
    call allocate_forcing_arrays
    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(outgeo,outgeo)
  endif

  ! First time we are here for a file for t=1 we set the date and time from the file
  if (( .not.dateset ).and.( sfx_t_ind == 1 )) then
    ! Forecast base time + forecast length
    basedate=glist(nhead)%key(2)%date
    basetime=glist(nhead)%key(2)%time*100
    tstep=glist(nhead)%key(2)%endstep*60*unit_of_time(time_unit)

    ! Set SURFEX start time from valid time of first file
    call adddtg(basedate,basetime,tstep,validdate,validtime)
    year=validdate/10000
    month=(validdate-(year*10000))/100
    day=(validdate-(year*10000)-(month*100))
    hours=(validtime/10000)
    minutes=(validtime-(hours*10000))/100
    seconds=(hours*3600)+(minutes*60)+(validtime-(hours*10000)-(minutes*100))
    time=real(seconds)
    if ( printlev > 3 ) then
      write(*,*) npoints,outgeo%nlon,outgeo%nlat
      write(*,*) year,month,day,time,glist(nhead)%key(2)%endstep
    endif
    dateset=.true.
  endif

  if ( printlev > 2 ) write(*,*) 'Setting ',sfxvar(i),field_in(1,1)

  ! Convert from 2D to 1D
  if ( pppkey(i)%pid > 0 ) then
    call convert2dto1d(nx,ny,field_in,field)
  else
    field=0._jprb
  endif

  ! Special case like constant values or accumulated values
  select case(trim(model))
    case("ALARO","AROME")
      select case (trim(sfxvar(i)))
        ! Accumulated values
        case('PRAIN','PSNOW')
          tmp=max(0._jprb,field)
          field=(max(0._jprb,field)-lastacc(:,i))/real(ZTSTEPFRC)
          lastacc(:,i)=tmp
        case('PLW','PDIR_SW')
          tmp=max(0._jprb,field)
          field=(max(0._jprb,field)-lastacc(:,i))/real(ZTSTEPFRC)
          ! If coldstart we set radiation fluxes in file1 from file2 if fluxes are zero
          if (sfx_t_ind == 2 ) then
            select case (trim(sfxvar(i)))
              case('PLW')
                if ( MAXVAL(PLW(1,:)) == 0._jprb ) then
                  PLW(1,:)=field
                ENDIF
              case('PDIR_SW')
                if ( MAXVAL(PDIR_SW(1,:)) == 0._jprb ) then
                  PDIR_SW(1,:)=field
                endif
            end select
          endif
          lastacc(:,i)=tmp
        case('PSC_SW')
          field=0._jprb
          field=field/real(ZTSTEPFRC)
        case('PCO2')
          do ii=1,npoints
            ! If CO2 is 0, set it to 0.000620 ~ 350 ppm
            if (field(ii) == 0._jprb ) then
              field(ii)=0.000620_jprb
            endif
          enddo
     end select
  end select

  ! Assign variables
  select case(trim(sfxvar(i)))
    case("PCO2")
      PCO2(sfx_t_ind,:)=field
    case("PDIR_SW")
      PDIR_SW(sfx_t_ind,:)=field
    case("PSCA_SW")
      PSCA_SW(sfx_t_ind,:)=field
    case("PLW")
      PLW(sfx_t_ind,:)=field
    case("PWINDSPEED")
      PWINDSPEED(sfx_t_ind,:)=field
    case("PWINDDIR")
      PWINDDIR(sfx_t_ind,:)=field
    case("PRAIN")
      PRAIN(sfx_t_ind,:)=field
    case("PSNOW")
      PSNOW(sfx_t_ind,:)=field
    case("PTA")
      PTA(sfx_t_ind,:)=field
    case("PQA")
      PQA(sfx_t_ind,:)=field
    case("PPS")
      PPS(sfx_t_ind,:)=field
  end select
  if ( printlev > 3 ) write(*,*) 'Variable set'
end subroutine make_surfex_compatible

subroutine surfex_forcing_init()
  use namelist_control, only : printlev
  implicit none

  lwrite_pponly=.true.
  select case(trim(model))
    case("alaro")
      model="ALARO"
    case("arome")
      model="AROME"
  end select
  if ( printlev > 0 ) write(*,*) 'Model is: ',trim(model)
  call setup_model()
end subroutine surfex_forcing_init

subroutine surfex_forcing_finalize()
  implicit none
  call deallocate_forcing_arrays
end subroutine surfex_forcing_finalize

subroutine allocate_forcing_arrays()
  implicit none
  allocate(PCO2(1:NTIMES,1:NPOINTS))
  allocate(PDIR_SW(1:NTIMES,1:NPOINTS))
  allocate(PSCA_SW(1:NTIMES,1:NPOINTS))
  allocate(PLW(1:NTIMES,1:NPOINTS))
  allocate(PWINDSPEED(1:NTIMES,1:NPOINTS))
  allocate(PWINDDIR(1:NTIMES,1:NPOINTS))
  allocate(PRAIN(1:NTIMES,1:NPOINTS))
  allocate(PSNOW(1:NTIMES,1:NPOINTS))
  allocate(PTA(1:NTIMES,1:NPOINTS))
  allocate(PQA(1:NTIMES,1:NPOINTS))
  allocate(PPS(1:NTIMES,1:NPOINTS))
  allocate(PZREF(NPOINTS))
  allocate(PUREF(NPOINTS))
  allocate(PZS(NPOINTS))
  allocate(PLON(NPOINTS))
  allocate(PLAT(NPOINTS))
  allocate(LASTACC(NPOINTS,sfxdim))

  PDIR_SW    = 0.0_jprb
  PWINDSPEED = 0.0_jprb
  PSCA_SW    = 0.0_jprb
  PLW        = 0.0_jprb
  PRAIN      = 0.0_jprb
  PSNOW      = 0.0_jprb
  PWINDDIR   = 0.0_jprb
  PCO2       = 0.0_jprb

  lastacc=0._jprb
  initialized=.true.
end subroutine allocate_forcing_arrays

subroutine deallocate_forcing_arrays()
  implicit none
  deallocate(PCO2)
  deallocate(PDIR_SW)
  deallocate(PSCA_SW)
  deallocate(PLW)
  deallocate(PWINDSPEED)
  deallocate(PWINDDIR)
  deallocate(PRAIN)
  deallocate(PSNOW)
  deallocate(PTA)
  deallocate(PQA)
  deallocate(PPS)
  deallocate(PZREF)
  deallocate(PUREF)
  deallocate(PZS)
  deallocate(PLON)
  deallocate(PLAT)
  deallocate(LASTACC)
end subroutine deallocate_forcing_arrays

function ic2dat(kd)
  implicit none
  ! converts julian daynumber since 19000101 into gregorian yyyymmdd
  integer(kind=jpim),intent(in) :: kd
  integer(kind=jpim)            :: ic2dat
  integer(kind=jpim)            :: iy, im, id, l, n

  L  = KD + 68569 + 2415020
  N  = 4*L / 146097
  L  = L - ( 146097*N + 3 ) / 4
  IY = 4000 * ( L+1 ) / 1461001
  L  = L - 1461 * IY / 4 + 31
  IM = 80 * L / 2447
  ID = L - 2447 * IM / 80
  L  = IM / 11
  IM = IM + 2 - 12 * L
  IY = 100 * ( N- 49 ) + IY + L
  ic2dat=10000*iy+im*100+id
end function

subroutine adddtg(kdi,kti,kfp,kd,kt)
  implicit none
  !returns new date yyyymmdd and time hhmmss by adding kfp (seconds,
  !may be negative) to old values
  integer(kind=jpim),intent(in)  :: kdi,kti,kfp
  integer(kind=jpim),intent(out) :: kd,kt
  integer(kind=jpim),parameter   :: ispd=86400
  integer(kind=jpim)             :: ic,id,ih,ir,im,is
  ! convert to century date
  ic=idat2c(kdi)

  ! split kfp into days and seconds
  id=kfp/ispd
  if(kfp.lt.0)id=id-1
  is=kfp-id*ispd

  ! decode kti into seconds, and add to seconds from kti
  ih=kti/10000
  ir=kti-ih*10000
  im=ir/100
  is=is + ir-im*100 + im*60 + ih*3600

  ! split seconds into days and seconds
  ir=is/ispd
  id=id+ir
  is=is-ir*ispd

  ! add days, convert to yyyymmdd format
  ic=ic+id
  kd=ic2dat(ic)

  ! convert seconds to hhmmss format
  ih=is/3600
  ir=is-ih*3600
  im=ir/60
  is=ir-im*60
  kt=ih*10000 + im*100 + is
end subroutine

function idat2c(kd)
  implicit none
  integer(kind=jpim) :: kd
  integer(kind=jpim) :: idat2c
  integer(kind=jpim) :: iy,ir,im,id
  ! for given kd(yyyymmdd) return day number since 19000101

  iy=kd/10000
  ir=kd-iy*10000
  if(iy.lt.100)iy=iy+1900
  im=ir/100+1
  id=ir-im*100

  if(im.le.3)then
    iy=iy-1
    im=im+12
  endif

  ir=iy/100

  idat2c=365*iy-693923+iy/4-ir+ir/4+int(30.6001*im)+id
end function

subroutine convert2dto1d(nx,ny,field_in,field)
  use namelist_control, only : printlev
  use konstants,only : gravit

  implicit none
  integer(KIND=jpim),INTENT(IN)                :: nx,ny
  integer(KIND=jpim)                           :: ii,jj
  real(kind=jprb),dimension(nx,ny),intent(in)  :: field_in
  real(kind=jprb),dimension(nx*ny),intent(out) :: field

  do jj=1,ny
    do ii=1,nx
      field(ii+(jj-1)*nx)=field_in(ii,jj)
    enddo
  enddo

end subroutine convert2dto1d

end module surfex_forcing

