PROGRAM msg_combine

 !
 ! Combine MSG related data and make a 
 ! 3D model state update
 ! 
 ! Ulf Andrae, SMHI, 2022
 !

#ifdef ALADIN

 USE glkind,           ONLY : jpim,jprb,jprd
 USE typez,            ONLY : geometry,grib_api_key
 USE fa_and_grib,      ONLY : init_trans
 USE grib_api_list,    ONLY : glist,lgribprint,memid,init_grib_api_key, &
                              clear_grib_api_head
 USE namelist_control, ONLY : input_format,printlev,init_naminterp, &
                              rmisval,output_format,pppkey,infile, &
                              outfile,readkey,output_type,outgeo
 USE timing

 IMPLICIT NONE

 ! External
 INTEGER(KIND=jpim) :: iargc

 ! Local
 
 INTEGER(KIND=jpim) :: numarg,ierr,i,ncid,msgid,tid

 REAL(KIND=jprb), ALLOCATABLE  :: cloud_base(:,:),msgdata(:,:,:)

 LOGICAL :: debug

 CHARACTER(LEN=200) :: flag = ' ', ncfile,msgfile

 TYPE(grib_api_key) :: key
 TYPE(grib_api_key), POINTER :: k => NULL()

 !------------------------------------------------------------
 
 ! Make sure Dr Hook does not call MPI init
 CALL c_drhook_not_mpi()

 ! Setup defaults and turn off warnings and diagnostics
 lgribprint = .FALSE.
 CALL init_naminterp
 CALL init_trans
 printlev = 0
 debug = .FALSE.

 ! Get the number of arguments
 numarg = iargc()

 IF ( numarg == 0 ) THEN
    WRITE(6,'(A)')'Usage: msg_combine -c CLOUD_BASE.nc -m MSGFILE.grib -b MXMIN.fa -o MXMIN_upate.fa [-d]'
    WRITE(6,'(A)')'       where -d increases the verbosity and outputs an update cloudfile'
    CALL abort
 ENDIF

 ! Set read_flags

 i = 0
 ARG_LOOP : DO WHILE ( i < numarg )

    i=i+1
    CALL getarg(i,flag)
    i=i+1
    SELECT CASE(TRIM(flag))
    CASE('-c')
       CALL getarg(i,ncfile)
    CASE('-m')
       CALL getarg(i,msgfile)
    CASE('-b')
       CALL getarg(i,infile)
    CASE('-o')
       CALL getarg(i,outfile)
    CASE('-d')
       debug = .TRUE.
       printlev = 1 
       lgribprint = .TRUE.
       i=i-1
    CASE DEFAULT
       CALL abort
    END SELECT

 ENDDO ARG_LOOP

 tid = 0
 CALL add_timing(tid,'Merge_clouds')

 ! Read the cloud analysis
 ncid = -1 
 CALL ncopen(ncid,ncfile)
 ALLOCATE(cloud_base(glist(ncid)%geo%nlon,glist(ncid)%geo%nlat))
 CALL ncread(ncid,glist(ncid)%geo%nlon,glist(ncid)%geo%nlat,glist(ncid)%key(1),cloud_base)
 CALL aclose(ncid,'NC','READ',ierr)

 ! Read the MSG data
 msgid = -1 
 CALL gropen(msgid,msgfile)
 ALLOCATE(msgdata(glist(msgid)%geo%nlon,glist(msgid)%geo%nlat,3))

 ! Perhaps we should change the parameter space in the grib file, but for now:
 ! FANAME      shortName indicatorOfParameter
 ! CLOUDMASK   ptend     2
 ! CLOUDTOP    pres      1
 ! CLOUDBASE   msl       3

 key           = glist(msgid)%key(1)
 key%shortname = '#'
 key%level     = 0
 key%levtype   = 'isobaricInhPa'

  key%pid = 2
 CALL gread(msgid,glist(msgid)%geo%nlon,glist(msgid)%geo%nlat,key,msgdata(:,:,1))
  key%pid = 1
 CALL gread(msgid,glist(msgid)%geo%nlon,glist(msgid)%geo%nlat,key,msgdata(:,:,2))
  key%pid = 3
 CALL gread(msgid,glist(msgid)%geo%nlon,glist(msgid)%geo%nlat,key,msgdata(:,:,3))

 CALL aclose(msgid,'GRIB','READ',ierr)

 ! Combine the data
 msgdata(1:glist(ncid)%geo%nlon,1:glist(ncid)%geo%nlat,3) = cloud_base
 ! The following cloudmasks cloud_base field
 WHERE (msgdata(:,:,1) < 0.5_jprb ) msgdata(:,:,3) = rmisval

 CALL acc_timing(tid,'Merge_clouds')

 IF ( debug ) THEN
   readkey(1:3) = glist(msgid)%key(1:3)
   readkey(1:3)%pos = (/1,2,3/)
   outgeo = glist(msgid)%geo
   CALL output_2_grib1(glist(msgid)%key(1),3,'msg_combine.grib1',msgdata)
 ENDIF

 ! Read the FA file into glist(memid)%fld and calculate pressure/height
 WRITE(6,'(A)')' Read FA file and compute Z,P for all levels'

 tid = 0
 CALL add_timing(tid,'GL_PP')
 output_format = 'MEMORY' 
 output_type   = 'NEW'
 input_format  = 'FA' 

 ! Fields to read
 readkey(1)%faname   = 'SPECSURFGEOPOTEN'
 readkey(2)%faname   = 'SURFPRESSION'
 readkey(3)%faname   = 'SNNNTEMPERATURE'
 readkey(4)%faname   = 'SNNNHUMI.SPECIFI'
 readkey(5)%faname   = 'SNNNLIQUID_WATER'
 readkey(6)%faname   = 'SNNNSOLID_WATER'
 readkey(7)%faname   = 'SNNNSNOW'
 readkey(8)%faname   = 'SNNNRAIN'
 readkey(9)%faname   = 'SNNNGRAUPEL'

 ! Ask for height and pressure
 pppkey(1)%shortname = 'pres'
 pppkey(1)%level     = -1
 pppkey(1)%levtype   = 'hybrid'
 pppkey(2)%shortname = 'z'
 pppkey(2)%level     = -1
 pppkey(2)%levtype   = 'hybrid'

 CALL any2any(infile,'#')
 CALL acc_timing(tid,'GL_PP')

 ! Update Q/T in the profile
 CALL msginit_wrapper(memid,msgdata)

 ! Clear some memory
 DEALLOCATE(msgdata)
 CALL clear_grib_api_head(glist(msgid))
 CALL clear_grib_api_head(glist(ncid))

 tid=0
 CALL add_timing(tid,'Output')

 ! Output T and Q
 key = glist(memid)%key(1)
 DO i=1,glist(memid)%nkey
   k => glist(memid)%key(i)
   IF (   k%levtype == 'hybrid' .AND. &
        ( k%shortname == 't'    .OR.  &
          k%shortname == 'q' )        ) THEN
     k%lwrite = .TRUE.
   ELSE
     k%lwrite = .FALSE.
   ENDIF
   readkey(i)= k
 ENDDO

 output_type   = 'APPEND'
 CALL output_2_fa(key,glist(memid)%nkey,outfile,.TRUE.,glist(memid)%fld, &
                  glist(memid)%geo%nlon,glist(memid)%geo%nlat,memid)

 CALL acc_timing(tid,'Output')
 CALL view_timing

 ! Cleanup 
 CALL clear_grib_api_head(glist(memid),memid)

 CONTAINS 

 SUBROUTINE msginit_wrapper(memid,msgdata)

  ! 
  ! Prepare fields for MSG
  ! Ulf Andrae, SMHI, 2022
  !

  USE glkind,        ONLY : jpim,jprb
  USE typez,         ONLY : grib_api_head
  USE grib_api_list, ONLY : soft_check_key,soft_check_key_name
  USE YOMCST,        ONLY : rg,rpi,rmv,rmd,rtt
  USE konstants,     ONLY : gravit,pi,gl_rmv => rmv ,gl_rmd => rmd, tzero, &
                            ini_constants

  IMPLICIT NONE

  INTEGER(KIND=jpim), INTENT(IN) :: memid
  REAL(KIND=jprb),    INTENT(IN) :: msgdata(glist(memid)%geo%nlon*glist(memid)%geo%nlat,3)

  INTEGER(KIND=jpim) :: nlev,npt
  REAL(KIND=jprb), POINTER, DIMENSION(:,:,:) :: t,q,p,z,cw,ci,rain,snow,graupel
  REAL(KIND=jprb), POINTER, DIMENSION(:,:,:) :: fld
  REAL(KIND=jprb), POINTER, DIMENSION(:,:)   :: phis

  TYPE(grib_api_key) :: key
  TYPE(grib_api_head), POINTER :: mem => NULL()

!#include "msginit.intfb.h"

  !---------------------------------------------------------
  mem => glist(memid)
  fld => mem%fld

  npt  = mem%geo%nlon * mem%geo%nlat 
  nlev = mem%geo%nlev

  CALL ini_constants

  rg  = gravit
  rpi = pi
  rmv = gl_rmv
  rmd = gl_rmd
  rtt = tzero

  key = glist(memid)%key(1)

  key%faname = 'SPECSURFGEOPOTEN'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  phis => fld(:,:,key%pos)

  key%faname = 'S001TEMPERATURE'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  t => fld(:,:,key%pos:key%pos+nlev-1)

  key%faname = 'S001HUMI.SPECIFI'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  q => fld(:,:,key%pos:key%pos+nlev-1)

  key%faname = 'S001LIQUID_WATER'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  cw => fld(:,:,key%pos:key%pos+nlev-1)

  key%faname = 'S001SOLID_WATER'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  ci => fld(:,:,key%pos:key%pos+nlev-1)

  key%faname = 'S001SNOW'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  snow => fld(:,:,key%pos:key%pos+nlev-1)

  key%faname = 'S001RAIN'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  rain => fld(:,:,key%pos:key%pos+nlev-1)

  key%faname = 'S001GRAUPEL'
  CALL soft_check_key_name(key,mem%key,mem%nkey,.TRUE.)
  graupel => fld(:,:,key%pos:key%pos+nlev-1)

  key%shortname = 'pres'
  key%level     = 1
  key%levtype   = 'hybrid'
  CALL soft_check_key(key,mem%key,mem%nkey,.TRUE.)
  p => fld(:,:,key%pos:key%pos+nlev-1)

  key%shortname = 'z'
  CALL soft_check_key(key,mem%key,mem%nkey,.TRUE.)
  z => fld(:,:,key%pos:key%pos+nlev-1)

  WRITE(6,*)'Update T/Q profile'

  tid = 0
  CALL add_timing(tid,'MSGINIT')

  CALL msginit(1,npt,npt,nlev,phis,       &
               p,t,q,cw,ci,          &
               rain,snow,graupel,z,  &
               msgdata(:,1),         &
               msgdata(:,2),         &
               msgdata(:,3))

  CALL acc_timing(tid,'MSGINIT')

  NULLIFY(phis,t,q,cw,ci,rain,snow,graupel,z,p)

  RETURN

 END SUBROUTINE msginit_wrapper

#endif
END PROGRAM msg_combine
