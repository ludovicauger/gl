PROGRAM domain_prop
 
 !
 ! Extract selected domain properties 
 ! 
 ! Usage :
 !
 ! domain_prop GRIB/FA/lfi [-f/-l] [-FLAG]
 !
 ! Where availabled FLAGs are defined in the 
 ! cases below
 ! 
 ! Use -f for FA files and -l for lfi files
 ! 
 ! Ulf Andrae, SMHI, 2009
 !

 USE types
 USE fa_and_grib
 USE griblist
 USE namelist_control
 USE interpol

 IMPLICIT NONE

 ! External
 INTEGER :: iargc

 ! Local

 INTEGER :: numarg,klun,ierr,     &
            iminlat,iminlon,      &
            imaxlat,imaxlon,      &
            ioption,i

 REAL :: minlat,minlon,maxlat,maxlon

 LOGICAL :: lget_nlev = .FALSE.

 CHARACTER(LEN=200) :: file = ' ',flag = ' '

 !------------------------------------------------------------

 lgribprint   = .false.
 input_format = 'GRIB'

 ioption = -1

 numarg = iargc()

 IF ( numarg == 0 ) THEN
    WRITE(6,*)'Please give a filename and some flags'
    CALL abort
 ENDIF

 ! Set read_flags

 DO i=1,numarg

    CALL getarg(i,flag)

    SELECT CASE(TRIM(flag))
       CASE('-MAX_EXT')
         ioption = 0 
       CASE('-NLEV')
         ioption = 1 
       CASE('-LOW_LEFT')
         ioption = 2 
       CASE('-DATE')
         ioption = 3 
       CASE('-f')
          input_format = 'FA'
       CASE('-l')
          input_format = 'LFI'
       CASE DEFAULT
          IF ( flag(1:1) == '-' ) THEN
             WRITE(6,*)'Unknown flag:',TRIM(flag)
          ELSE
             file = TRIM(flag)
          ENDIF
    END SELECT

 ENDDO

 ! Open GRIB/FA/lfi file
 CALL aopen(klun,file)
 
 SELECT CASE(ioption)
 
 CASE(0)

    ! Setup interpolation to get lat/lon field
    CALL setup_interpol(glist%geo,glist%geo)

    iminlat = FLOOR(MINVAL(lat))   - 1
    iminlon = FLOOR(MINVAL(lon))   - 1
    imaxlat = CEILING(MAXVAL(lat)) + 1
    imaxlon = CEILING(MAXVAL(lon)) + 1

    iminlat = MAX(iminlat, -90)
    iminlon = MAX(iminlon,-180)
    imaxlat = MIN(imaxlat,  90)
    imaxlon = MIN(imaxlon, 180)

    WRITE(6,'(I4.3)')iminlat
    WRITE(6,'(I4.3)')iminlon
    WRITE(6,'(I4.3)')imaxlat
    WRITE(6,'(I4.3)')imaxlon

    CALL clear_interpol
 
 CASE(1)

    WRITE(6,'(I3.3)')glist%geo%nlev

 CASE(2)

    WRITE(6,*)glist%geo%west
    WRITE(6,*)glist%geo%south

 CASE(3)

    i=1
    IF ( glist%key(2)%yy /= 0 ) i=2
    WRITE(6,'(A,I4.4)')'YEAR   ',glist%key(i)%yy
    WRITE(6,'(A,I2.2)')'MONTH  ',glist%key(i)%mm
    WRITE(6,'(A,I2.2)')'DAY    ',glist%key(i)%dd
    WRITE(6,'(A,I2.2)')'HOUR   ',glist%key(i)%hh
    WRITE(6,'(A,I2.2)')'MINUTE ',glist%key(i)%mn
    WRITE(6,'(A,I2.2)')'LL     ',glist%key(i)%ff

 CASE DEFAULT

    WRITE(6,*)'No such option in domain_prop',ioption
    CALL abort

 END SELECT

END 
