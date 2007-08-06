PROGRAM filediff
 
 ! 
 ! Calculate difference between two grib/fa/lfi files
 !
 ! Ulf Andrae, SMHI, 2006
 ! 
 
 ! Modules

 USE types
 USE filedump
 USE griblist,         ONLY : print_allkeys,print_gribkey,full_check_key, print_geo
 USE fa_and_grib,      ONLY : grib_text
 USE namelist_control, ONLY : lread_grib,lread_fa,lread_lfi

 IMPLICIT NONE

 ! External
 EXTERNAL getarg
 INTEGER, EXTERNAL :: iargc


 ! Local
 INTEGER           :: numarg,i,j
 REAL              :: rndim,bias,rms
 REAL, ALLOCATABLE :: tmp(:,:)
 CHARACTER(LEN=02) :: flag
 CHARACTER(LEN=50) :: txt
 !------------------------------------------------------------

 ! Set fa error messages to english
#ifdef ALADIN
 CALL lfifra(.FALSE.)
#endif

 ! Allocate general dump type
 ALLOCATE(dump(2))

 numarg = iargc()

 IF ( numarg < 2 .OR. numarg > 3) THEN 
    WRITE(6,*)'I expect two filenames and perhaps a flag, nothing less nothing more'
    STOP
 ENDIF

 ! Init options
 lread_grib = .TRUE.
 lread_fa   = .FALSE.
 lread_lfi  = .FALSE.

 ! Read filenames
 CALL getarg(1,dump(1)%file)
 CALL getarg(2,dump(2)%file)

 IF ( numarg == 3 ) CALL getarg(numarg,flag)

 SELECT CASE(flag)
    CASE('-f')
       lread_grib = .FALSE.
       lread_fa   = .TRUE.
       lread_lfi  = .FALSE.

    CASE('-l')
       lread_grib = .FALSE.
       lread_fa   = .FALSE.
       lread_lfi  = .TRUE.
 END SELECT

 ! Dump both files
 CALL dump_file(1)
 CALL dump_file(2)

 ! Check dimensions
 IF ( dump(1)%geo%nlon /= dump(2)%geo%nlon .OR.            &
      dump(1)%geo%nlat /= dump(2)%geo%nlat  ) THEN

    WRITE(6,*)'Dimensions differ'

    WRITE(6,*)'Field 1'
    CALL print_geo(dump(1)%geo)

    WRITE(6,*)'Field 2'
    WRITE(6,*)
    CALL print_geo(dump(2)%geo)

    STOP

 ENDIF

 ! Create some helpers
 rndim = 1./ ( dump(1)%geo%nlon * dump(1)%geo%nlat )
 ALLOCATE(tmp(dump(1)%geo%nlon , dump(1)%geo%nlat) )
 

 ! Calculate bias/rms for all fields

 WRITE(6,*) 'Evaluate ',TRIM(dump(1)%file),' - ',TRIM(dump(2)%file)
 WRITE(6,*)
 WRITE(6,'(3A4,A40,2A13)')'PAR','LEV','TYP','DESC','BIAS','RMSE'

 DO i=1,dump(1)%nkey

    CALL full_check_key(dump(1)%key(i),dump(2)%key,dump(2)%nkey)
 
    j = dump(1)%key(i)%pos
    IF ( j == -1 ) THEN
       CALL print_gribkey('Missing in file 2:',dump(1)%key(i))
    ELSE

       tmp  = (dump(1)%fld(:,:,i) - dump(2)%fld(:,:,j)) 
       bias = SUM(tmp) * rndim
       rms  = SQRT (SUM(tmp*tmp) * rndim ) 

       CALL grib_text(dump(1)%key(i),txt)
       WRITE(6,'(3(I4.3),A40,2en13.3e2)')   &
       dump(1)%key(i)%ppp,                  &
       dump(1)%key(i)%lll,                  &
       dump(1)%key(i)%ttt,                  &
       TRIM(txt),                           &
       bias,rms

       IF ( rms > 1.e-12 ) CALL print_gribkey('Difference',dump(1)%key(i))

!      CALL print_gribkey('File 1',dump(1)%key(i))
!      CALL print_gribkey('File 2',dump(2)%key(j))

    ENDIF

 ENDDO

 ! Check fields in file2 missing in file1
 DO i=1,dump(2)%nkey

    CALL full_check_key(dump(2)%key(i),dump(1)%key,dump(1)%nkey)
 
    j = dump(2)%key(i)%pos
    IF ( j == -1 ) THEN
       CALL print_gribkey('Missing in file 1:',dump(2)%key(i))
    ENDIF

 ENDDO

END PROGRAM filediff
