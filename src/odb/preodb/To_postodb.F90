program to_postodb

USE PARKIND1  ,ONLY : JPIM     ,JPRB

use odb_module
use body_module

implicit none

type grp_t
  character(len=10) :: dbase
  character(len=8) :: name
  INTEGER(KIND=JPIM) :: obstype, codetype, sensor
  INTEGER(KIND=JPIM) :: grid_type
  REAL(KIND=JPRB)    :: zlatinc, zloninc
  INTEGER(KIND=JPIM) :: nvars
  character(len=8), pointer :: varname(:,:)
  character(len=32) :: views_in(3)
  character(len=32) :: views_out(3)
  INTEGER(KIND=JPIM) :: nplev
  INTEGER(KIND=JPIM), pointer :: plev(:)
end type grp_t

type(grp_t) :: grp
character(len=8) :: grpname

REAL(KIND=JPRB) :: zlatinc, zloninc

INTEGER(KIND=JPIM) :: j, jp, npools_in, npools_out, hin, hout, rc
INTEGER(KIND=JPIM) :: utc, numargs
character(len=10) :: dbname_in, dbname_out
character(len=10) :: dbstatus_in, dbstatus_out
logical :: all_in_onego
INTEGER(KIND=JPIM) :: grid_type
character(len=256) :: arg
INTEGER(KIND=JPIM) iargc

numargs = iargc()

if (numargs < 1) then
  call getarg(0, arg)
  write(0,*)'Usage: '//trim(arg)//' [-n -1 -g[1|2]-ilatinc -l[ECMA|CCMA]] obs_group_name'
  call exit(1)
endif

call getarg(numargs, arg)
grpname = trim(arg)

write(0,*)'*** Processing obs. group "'//trim(grpname)//'" ...'

dbstatus_in = 'READONLY'
dbstatus_out = 'UNKNOWN'
all_in_onego = .FALSE.
grid_type = 1 ! Full grid; 2=reduced grid
zlatinc = 2.0d0
dbname_in = 'ECMA'
dbname_out = 'POSTODB'

do j=1,numargs-1
  call getarg(j, arg)
  if (arg == '-n') then
    dbstatus_out = 'NEW'
  else if (arg == '-1') then
    all_in_onego = .TRUE.
  else if (arg(1:2) == '-g') then
    arg = adjustl(trim(arg(3:)))
    read(arg,*) grid_type
  else if (arg(1:2) == '-l') then
    dbname_in = adjustl(trim(arg(3:)))
  else if (arg(1:2) == '-i') then
    arg = adjustl(trim(arg(3:)))
    read(arg,*) zlatinc
  else
    write(0,*)'***Warning: Unrecognized option "'//trim(arg)//'"'    
  endif
enddo

grid_type = max(1,min(grid_type,2))
zlatinc = max(0.1d0,min(zlatinc,10d0)) ! Make sure in a reasonable range
zloninc = zlatinc ! For grid_type=2: just a nominal one

write(0,*)'zlatinc, zloninc, grid_type =',zlatinc, zloninc, grid_type
write(0,*)'Output database ="'//trim(dbname_out)//'", status="'//trim(dbstatus_out)//'"'

CALL b_alloc(1)

grp%dbase = dbname_in
grp%name = grpname
grp%codetype = -1
grp%sensor = -1
grp%grid_type = grid_type
grp%zlatinc = zlatinc
grp%zloninc = zloninc
grp%views_out(:) = (/'out_desc', &
                     'out_hdr ', &
                     'out_body'/)

select case (grpname)

case ('SURFACE')
  grp%dbase = 'PREODB'
  grp%obstype = 1
  grp%nvars = 4
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$t2m   ','$td2m  ','$rh2m  ','$sdepth'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'T2M    ','TD2M   ','RH2M   ','SDEPTH '/)
  grp%views_in(:)  = (/'in_desc        ', &
                       'in_surface_hdr ', &
                       'in_surface_body'/)
  grp%nplev = 0
  allocate(grp%plev(grp%nplev))

case ('SYNOP')
  grp%obstype = 1
  grp%nvars = 5
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$u   ','$v   ','$ps  ','$z   ','$rh2m'/)
  grp%varname(:,2) = (/'$u10m','$v10m','$ps  ','$z   ','$rh2m'/)
  grp%varname(:,3) = (/'U    ','V    ','PS   ','Z    ','RH2M '/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_surf_hdr ', &
                       'in_surf_body'/)
  grp%nplev = 0
  allocate(grp%plev(grp%nplev))

case ('DRIBU')
  grp%obstype = 4
  grp%nvars = 4
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$u   ','$v   ','$ps  ','$z   '/)
  grp%varname(:,2) = (/'$u10m','$v10m','$ps  ','$z   '/)
  grp%varname(:,3) = (/'U    ','V    ','PS   ','Z    '/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_surf_hdr ', &
                       'in_surf_body'/)
  grp%nplev = 0
  allocate(grp%plev(grp%nplev))

case ('PAOB')
  grp%obstype = 8
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$ps'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'PS '/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_surf_hdr ', &
                       'in_surf_body'/)
  grp%nplev = 0
  allocate(grp%plev(grp%nplev))

case ('AIREP')
  grp%obstype = 2
  grp%nvars = 3
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$u  ','$v  ','$t  '/)
  grp%varname(:,2) = (/'$u  ','$v  ','$t2m'/)
  grp%varname(:,3) = (/'U   ','V   ','T   '/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_plev_hdr ', &
                       'in_plev_body'/)
  grp%nplev = nstdpress
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = press_hpa(1:grp%nplev)

case ('TEMPILOT')
  grp%obstype = 5  ! ... and 6
  grp%nvars = 3
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$u   ','$v   ','$t   '/)
  grp%varname(:,2) = (/'$u10m','$v10m','$t2m '/)
  grp%varname(:,3) = (/'U    ','V    ','T    '/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_plev_hdr ', &
                       'in_plev_body'/)
  grp%nplev = nstdpress
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = press_hpa(1:grp%nplev)

case ('SATOB')
  grp%obstype = 3
  grp%nvars = 2
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$u   ','$v   '/)
  grp%varname(:,2) = (/'$u10m','$v10m'/)
  grp%varname(:,3) = (/'U    ','V    '/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_plev_hdr ', &
                       'in_plev_body'/)
  grp%nplev = nstdpress
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = press_hpa(1:grp%nplev)

case ('HIRS')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 0
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 20
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('MSU')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 1
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 4
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('SSU')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 2
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 3
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('AMSUA')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 3
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 15
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('AMSUB')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 4
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 5
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('VTPR1')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 7
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 8
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('VTPR2')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 8
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 8
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('METEOSAT')
  grp%obstype = 7
  grp%codetype = 210 
  grp%sensor = 20
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt'/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB    '/)
  grp%views_in(:)  = (/'in_desc    ', &
                       'in_sat_hdr ', &
                       'in_sat_body'/)
  grp%nplev = 2
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('SSMI')
  grp%obstype = 7
  grp%codetype = 215
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$rawbt  '/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'TB      '/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_ssmi_hdr ', &
                       'in_ssmi_body'/)
  grp%nplev = 7
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = channel_no(1:grp%nplev)

case ('SSMIRETR')
  grp%obstype = 7
  grp%codetype = 215
  grp%nvars = 2
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$ff     ','$pwc    '/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'WINDSPEE','PWC     '/)
  grp%views_in(:)  = (/'in_desc         ', &
                       'in_ssmiretr_hdr ', &
                       'in_ssmiretr_body'/)
  grp%nplev = 0
  allocate(grp%plev(grp%nplev))

case ('TOMS')
  grp%obstype = 7
  grp%codetype = 206
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$o3lay '/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'O3LAYER'/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_toms_hdr ', &
                       'in_toms_body'/)
  grp%nplev = 0
  allocate(grp%plev(grp%nplev))

case ('SBUV')
  grp%obstype = 7
  grp%codetype = 206
  grp%nvars = 1
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$o3lay '/)
  grp%varname(:,2) = grp%varname(:,1)
  grp%varname(:,3) = (/'O3LAYER'/)
  grp%views_in(:)  = (/'in_desc     ', &
                       'in_sbuv_hdr ', &
                       'in_sbuv_body'/)
  grp%nplev = nstdpress_sbuv
  allocate(grp%plev(grp%nplev)) ; grp%plev(:) = press_hpa_sbuv(1:grp%nplev)

case ('SCATT')
  grp%obstype = 9
  grp%nvars = 2
  allocate(grp%varname(grp%nvars,3))
  grp%varname(:,1) = (/'$scatff','$scatdd'/)
  grp%varname(:,2) = (/'$scatdd','$scatff'/)
  grp%varname(:,3) = (/'U      ','V      '/)
  grp%views_in(:)  = (/'in_desc      ', &
                       'in_scatt_hdr ', &
                       'in_scatt_body'/)
  grp%nplev = 0
  allocate(grp%plev(grp%nplev))

case default
  write(0,*)'***Error: Unrecognized group name "'//trim(grpname)//'"'
  call exit(1)
end select

dbname_in = grp%dbase
write(0,*)'Input database ="'//trim(dbname_in)//'", status="'//trim(dbstatus_in)//'"'

npools_in = 0
hin = ODB_open(dbname_in, dbstatus_in, npools_in)
write(0,*)'Input database '//trim(dbname_in)//' : no. of pools=',npools_in

npools_out = grp%nvars ! One pool per variable
hout = ODB_open(dbname_out, dbstatus_out, npools_out)
write(0,*)'Output database '//trim(dbname_out)//' : no. of pools=',npools_out

CALL b_init_elem(hin, hout, &
                 1, grp%name, grp%obstype, grp%codetype, grp%sensor, &
                 grp%grid_type, grp%zlatinc, grp%zloninc, &
                 grp%plev(:), &
                 grp%varname(:,:), &
                 grp%views_in(:), &
                 grp%views_out(:))

utc = -1

CALL b_initial_state(hin, hout, &
                     utc, &
                     1, grp%name, grp%obstype, grp%codetype, grp%sensor)

if (all_in_onego) then
  jp = -1
  CALL b_gather(hin, &
                jp, &
                1, grp%obstype, grp%codetype, grp%sensor)
else
  do jp=1,npools_in
    CALL b_gather(hin, &
                  jp, &
                  1, grp%obstype, grp%codetype, grp%sensor)
    rc = ODB_swapout(hin, '*', poolno=jp)
  enddo
endif

rc = ODB_close(hin, save=.FALSE.)  

CALL b_update(hout, &
              utc, &
              1, grp%obstype, grp%codetype, grp%sensor)

rc = ODB_close(hout, save=.TRUE.)
end program to_postodb
