  MODULE MOD_RAD_BIAS_1C


  IMPLICIT NONE

  INTEGER, PARAMETER :: JPIL = SELECTED_REAL_KIND(9,99)

  INTEGER, PARAMETER :: max_t_levels=3, max_hum_levels=3
  INTEGER, PARAMETER :: max_channels=27, max_bias_section=16
  INTEGER, PARAMETER :: max_header=50

  INTEGER, PARAMETER :: max_len_fname = 132
  INTEGER, PARAMETER :: open_mode_len = 8
  INTEGER, PARAMETER :: max_buffer_size = 512

  INTEGER, PARAMETER :: cloudy = 8, n_star = 16, clear = 32

  INTEGER, PARAMETER :: start_header=1, end_header=50

  REAL, PARAMETER :: r_tol = .2  

  INTEGER, SAVE :: bias_unit = 20, nt_levels = max_t_levels, nh_levels = max_hum_levels

  REAL, SAVE :: t_levels(max_t_levels) =  (/ 0.10,    0.29,    0.69 /)                  
! REAL, SAVE :: t_levels(max_t_levels) =  (/ 0.10,    0.29,    0.69,   1.42,    2.61, &
!                                           4.41,    6.95,   10.37,  14.81,   20.40, &
!                                          27.26,   35.51,   45.29,  56.73,   69.97, &
!                                          85.18,  102.05,  122.04, 143.84,  167.95, &
!                                         194.36,  222.94,  253.71, 286.60,  321.50, &
!                                         358.28,  396.81,  436.95, 478.54,  521.46, &
!                                         565.54,  610.60,  656.43, 702.73,  749.12, &
!                                         795.09,  839.95,  882.80, 922.46,  957.44, &
!                                         985.88, 1005.43, 1013.25 /)

  REAL, SAVE :: h_levels(max_t_levels) =  (/ 0.10,    0.29,    0.69 /)                      
! REAL, SAVE :: h_levels(max_t_levels) =  (/ 0.10,    0.29,    0.69,   1.42,    2.61, &
!                                           4.41,    6.95,   10.37,  14.81,   20.40, &
!                                          27.26,   35.51,   45.29,  56.73,   69.97, &
!                                          85.18,  102.05,  122.04, 143.84,  167.95, &
!                                         194.36,  222.94,  253.71, 286.60,  321.50, &
!                                         358.28,  396.81,  436.95, 478.54,  521.46, &
!                                         565.54,  610.60,  656.43, 702.73,  749.12, &
!                                         795.09,  839.95,  882.80, 922.46,  957.44, &
!                                         985.88, 1005.43, 1013.25 /)

  TYPE BIAS
    INTEGER :: n_header, n_channels, n_temp_levels, n_hum_levels
    INTEGER :: sat_no
    INTEGER :: scan_pos
    INTEGER :: proc_flag
    INTEGER :: land
    INTEGER :: year, month, day, hour, min, sec
    REAL    :: sensor
    INTEGER :: dvar1_error
    REAL :: lat, long
    REAL :: header(max_header)
    REAL :: brig_temp(max_channels), deviation(max_channels), bias_corr(max_channels)
    REAL :: an_deviation(max_channels)
    REAL :: bias_section(max_bias_section)  
    REAL :: temp_levels(max_t_levels), mod_dry(max_t_levels)
    REAL :: P_surf, T2m, Q2m, T_skin
    REAL :: hum_levels(max_hum_levels), mod_hum(max_hum_levels)
  END TYPE BIAS

  CONTAINS

!-------------------------------------------------------------------------------
! Subroutine to print bias-structure information
!-------------------------------------------------------------------------------

    SUBROUTINE PRINT_BIAS(rads)

    IMPLICIT NONE

    TYPE(BIAS), INTENT(IN) :: rads

    INTEGER :: lev

    WRITE(6,*) rads%n_header
    WRITE(6,87) rads%header(1:rads%n_header)
    87 FORMAT(1X, /(1X,10F10.2))
    WRITE(6,*) ' '

    PRINT 70, 'Satellite Number :', rads%sat_no
    PRINT 70, 'Year :', rads%year
    PRINT 70, 'Month :', rads%month
    PRINT 70, 'Day :', rads%day
    PRINT 70, 'Hour :', rads%hour
    PRINT 70, 'Min :', rads%min
    PRINT 70, 'Sec :', rads%sec

    PRINT 71, 'Latitude :', rads%lat
    PRINT 71, 'Longitude :', rads%long

    PRINT 70, 'Scan Position  :', rads%scan_pos
    PRINT 70, 'Processing Flag :', rads%proc_flag
    PRINT 70, 'Land/Sea :', rads%land
    PRINT 71, 'Land elevation :', rads%header(21)

    PRINT 71, 'sensor             : ', rads%sensor
    PRINT 70, 'dvar1 error flag : ', rads%dvar1_error

    PRINT 71, 'P-surf or Z-angle :', rads%P_surf
    PRINT 71, '2M Temperature :', rads%T2m
    PRINT 72, '2M Humidity :', rads%Q2m
    PRINT 71, 'Skin Temperature :', rads%T_skin

    70 FORMAT (1X,A20,I8)
    71 FORMAT (1X,A20,F8.2)
    72 FORMAT (1X,A20,F8.4)
    73 FORMAT (1x,8F10.2)

    WRITE(6,*) rads%n_channels
    DO lev=1, rads%n_channels
      WRITE(6,88) lev, rads%brig_temp(lev), rads%deviation(lev), rads%bias_corr(lev),rads%an_deviation(lev)
    ENDDO
    88 FORMAT(1X,I4, F8.2, 3F6.2)
    WRITE(6,*) ' '
    WRITE(6,*)'IFS flags ',rads%header(22:21+rads%n_channels)

    WRITE(6,*)'mod dry profile or for GEOS: IR : %clear,cloudy,stdv'
    WRITE(6,*) rads%n_temp_levels
    DO lev=1, rads%n_temp_levels
      WRITE(6,89) rads%temp_levels(lev), rads%mod_dry(lev)
    ENDDO
    89 FORMAT(1X,F12.2,F8.2)
    WRITE(6,*) ' '

    WRITE(6,*)'mod hum profile or for GEOS: WV : %clear,cloudy,stdv'
    WRITE(6,*) rads%n_hum_levels
    DO lev=1, rads%n_hum_levels
      WRITE(6,90) rads%hum_levels(lev), rads%mod_hum(lev)
    ENDDO
    90 FORMAT(1X,F12.2,F18.8)
    PRINT 72, 'bias section     :'
    PRINT 73,  rads%bias_section
    WRITE(6,*) ' '

    RETURN
    END SUBROUTINE PRINT_BIAS

!-------------------------------------------------------------------------------
! Subroutine to open binary file with bias structure
!-------------------------------------------------------------------------------
    SUBROUTINE OPEN_BIAS(unit,name,mode,tmp_levels,hm_levels)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: unit

    REAL, INTENT(IN), OPTIONAL :: tmp_levels(:), hm_levels(:)

    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: mode, name

    CHARACTER(LEN=max_len_fname) :: file_name
    CHARACTER(LEN=open_mode_len) :: open_mode

    LOGICAL :: open_stat, name_stat, exists
    
    IF (PRESENT(mode)) THEN
      open_mode = mode
    ELSE
      open_mode = 'OLD'
    ENDIF

    INQUIRE(UNIT=unit,EXIST=exists,OPENED=open_stat,NAMED=name_stat,NAME=file_name)

    IF (open_stat) THEN
      PRINT *, 'UNIT ', unit, ' IS ALREADY OPEN!'
      STOP
    ENDIF

    IF (name_stat) THEN
      IF (.NOT. PRESENT(name)) THEN
        PRINT *, 'NAME MUST BE PROVIDED FOR UNIT ', unit
        STOP
      ELSEIF (file_name /= name) THEN
        PRINT *, 'NAME CONFLICT FOR UNIT ', unit
        STOP
      ENDIF
    ENDIF

    IF ( ((open_mode(1:6) == 'APPEND') .OR. (open_mode(1:3) == 'OLD')) .AND. &
         ( (PRESENT(tmp_levels)) .OR. (PRESENT(hm_levels)) ) ) THEN
      PRINT *, 'EXISTING FILE MUST NOT HAVE LEVELS SPECIFIED'
      STOP
    ENDIF

    IF (PRESENT(name)) THEN
      OPEN(UNIT=unit,FILE=name,FORM='UNFORMATTED')
    ELSE
      OPEN(UNIT=unit,FORM='UNFORMATTED')
    ENDIF

    IF (open_mode(1:3) == 'NEW') THEN
      IF (PRESENT(tmp_levels)) THEN
        nt_levels = SIZE(tmp_levels)
        t_levels(1:nt_levels) = tmp_levels(1:nt_levels)
      ENDIF
      IF (PRESENT(hm_levels)) THEN
        nh_levels = SIZE(hm_levels)
        h_levels(1:nh_levels) = hm_levels(1:nh_levels)
      ENDIF
      WRITE(unit) nt_levels, t_levels(1:nt_levels)
      WRITE(unit) nh_levels, h_levels(1:nh_levels)
    ENDIF
!ck reading of header records transferred to READ_BIAS
!ck    ELSE
!ck      READ(unit) nt_levels, t_levels(1:nt_levels)
!ck      READ(unit) nh_levels, h_levels(1:nh_levels)
!ck    ENDIF

    IF (open_mode(1:6) == 'APPEND') THEN
      CLOSE(unit)
      IF (PRESENT(name)) THEN
        OPEN(UNIT=unit,FILE=name,FORM='UNFORMATTED',STATUS='OLD',POSITION='APPEND')
      ELSE
        OPEN(UNIT=unit,FORM='UNFORMATTED',STATUS='OLD',POSITION='APPEND')
      ENDIF
    ENDIF

!   PRINT *, 'BIAS FILE OPENED : UNIT = ', unit
!   PRINT *, nt_levels, ' model temperature levels'
!   PRINT *, ' '
!   PRINT *, 'MODEL TEMPERTURE LEVELS : '
!   PRINT 20, t_levels(1:nt_levels)
!   PRINT *, nh_levels, ' model humidity levels'
!   PRINT *, ' '
!   PRINT *, 'MODEL HUMIDITY LEVELS : '
!   PRINT 20, h_levels(1:nh_levels)
!   PRINT *, ' '
    20 FORMAT(1X, /(1X, 8F8.2))

    bias_unit = unit

    RETURN
    END SUBROUTINE OPEN_BIAS

!-------------------------------------------------------------------------------
! Subroutine to rewind binary file with bias structure
!-------------------------------------------------------------------------------

    SUBROUTINE REWIND_BIAS(unit)

    IMPLICIT NONE

    INTEGER, INTENT(IN), OPTIONAL :: unit

    INTEGER :: temp_unit

    IF (PRESENT(unit)) THEN
      temp_unit = unit
    ELSE
      temp_unit = bias_unit
    ENDIF

    REWIND(temp_unit)
    READ(temp_unit) nt_levels, t_levels(1:nt_levels)
    READ(temp_unit) nh_levels, h_levels(1:nh_levels)

!   PRINT *, 'BIAS FILE REWOUND: UNIT = ', unit
!   PRINT *, nt_levels, ' model temperature levels'
!   PRINT *, ' '
!   PRINT *, 'MODEL TEMPERTURE LEVELS : '
!   PRINT 20, t_levels(1:nt_levels)
!   PRINT *, nh_levels, ' model humidity levels'
!   PRINT *, ' '
!   PRINT *, 'MODEL HUMIDITY LEVELS : '
!   PRINT 20, h_levels(1:nh_levels)
!   PRINT *, ' '
    20 FORMAT(1X, /(1X, 8F8.2))

    bias_unit = temp_unit

    RETURN
    END SUBROUTINE REWIND_BIAS

!-------------------------------------------------------------------------------
! Subroutine to close binary file with bias structure
!-------------------------------------------------------------------------------

    SUBROUTINE CLOSE_BIAS(unit)

    IMPLICIT NONE

    INTEGER, INTENT(IN), OPTIONAL :: unit

    INTEGER :: temp_unit
    LOGICAL :: open_stat, name_stat
    
    IF (PRESENT(unit)) THEN
      temp_unit = unit
    ELSE
      temp_unit = bias_unit
    ENDIF
    
    INQUIRE(UNIT=temp_unit,OPENED=open_stat)

    IF (.NOT. open_stat) THEN
      PRINT *, 'UNIT ', temp_unit, ' IS NOT OPEN!'
    ELSE
      CLOSE(temp_unit)
    ENDIF

    bias_unit = temp_unit

    RETURN
    END SUBROUTINE CLOSE_BIAS

!-------------------------------------------------------------------------------
! Subroutine to write binary file with bias structure
!-------------------------------------------------------------------------------

    SUBROUTINE WRITE_BIAS(rads,unit)

    IMPLICIT NONE

    TYPE(BIAS), INTENT(IN) :: rads

    INTEGER, INTENT(IN), OPTIONAL :: unit

    REAL :: data(max_buffer_size)         ! Data buffer for output

    INTEGER :: temp_unit
    LOGICAL :: open_stat
    INTEGER :: data_len, ierr

    IF (PRESENT(unit)) THEN
      temp_unit = unit
    ELSE
      temp_unit = bias_unit
    ENDIF

    INQUIRE(UNIT=temp_unit,OPENED=open_stat)

    IF (.NOT. open_stat) THEN
      PRINT *, 'UNIT ', temp_unit, ' NOT OPEN'
      CALL EXIT(1)
    ENDIF

    bias_unit = temp_unit

    CALL PACK_BIAS(rads,data,data_len,ierr)             ! Pack Buffer

    IF (ierr == 0) WRITE(bias_unit) data_len, data(1:data_len)

    RETURN

    END SUBROUTINE WRITE_BIAS
   
!-------------------------------------------------------------------------------
! Subroutine to read binary file with bias structure
!-------------------------------------------------------------------------------

    SUBROUTINE READ_BIAS(rads,unit,ierr)

    IMPLICIT NONE

    TYPE(BIAS), INTENT(OUT) :: rads

    INTEGER, INTENT(IN), OPTIONAL :: unit
    INTEGER, INTENT(OUT)          :: ierr

    REAL :: data(max_buffer_size)         ! Data buffer for input

    INTEGER :: temp_unit
    LOGICAL :: open_stat
    INTEGER :: data_len

    IF (PRESENT(unit)) THEN
      temp_unit = unit
    ELSE
      temp_unit = bias_unit
    ENDIF

    INQUIRE(UNIT=temp_unit,OPENED=open_stat)

    IF (.NOT. open_stat) THEN
      PRINT *, 'UNIT ', temp_unit, ' NOT OPEN'
      STOP
    ENDIF

    bias_unit = temp_unit

    READ(bias_unit,END=990,ERR=995) data_len, data(1:data_len)
! check if this is one of two header records: skip them
    IF (data_len == max_t_levels) THEN
      PRINT *,'skip 2 header records'
      READ(bias_unit,END=990,ERR=995) data_len, data(1:data_len)
      READ(bias_unit,END=990,ERR=995) data_len, data(1:data_len)
    ENDIF

    CALL UNPACK_BIAS(rads,data,data_len,ierr)             ! Pack Buffer
    ierr = 0
    RETURN

    990 CONTINUE
    ierr = 1
    RETURN

    995 CONTINUE
    ierr = 2
    RETURN
    END SUBROUTINE READ_BIAS

!-------------------------------------------------------------------------------
! Subroutine to pack bias structure
!-------------------------------------------------------------------------------
    SUBROUTINE PACK_BIAS(rads,data,data_len,ierr)

    TYPE(BIAS), INTENT(IN)  :: rads
    REAL,       INTENT(OUT) :: data(:)
    INTEGER,    INTENT(OUT) :: data_len
    INTEGER,    INTENT(OUT) :: ierr

    INTEGER :: n_head, n_chan, n_temp, n_hum
    INTEGER :: lev
    LOGICAL :: lmatch

    n_head = rads%n_header
    n_chan = rads%n_channels
    n_temp = rads%n_temp_levels
    n_hum  = rads%n_hum_levels

    data_len = 10+n_head+4*n_chan+n_temp+n_hum+max_bias_section

    IF (data_len > SIZE(data)) THEN
      PRINT *, 'PACKING ARRAY TOO SMALL IN PACK_BIAS'
      ierr = 1
    ENDIF

    lmatch = .TRUE.
    IF ((nt_levels /= n_temp) .OR. (nh_levels /= n_hum)) THEN
      lmatch = .FALSE.
    ELSE
      DO lev=1, nt_levels
        IF ((rads%temp_levels(lev) - t_levels(lev) > r_tol)) THEN
          lmatch = .FALSE.
          PRINT *, lev, rads%temp_levels(lev), t_levels(lev)
          EXIT
        ENDIF
      ENDDO
      DO lev=1, nh_levels
        IF ((rads%hum_levels(lev) - h_levels(lev) > r_tol)) THEN
          lmatch = .FALSE.
          PRINT *, lev, rads%hum_levels(lev), h_levels(lev)
          EXIT
        ENDIF
      ENDDO
    ENDIF

    IF (.NOT. lmatch) THEN
      PRINT *, 'LEVELS DO NOT MATCH OUTPUT LEVELS'
      PRINT *, 'nt_levels = ', nt_levels, '    n_temp = ', n_temp
      PRINT *, 'nh_levels = ', nh_levels, '    n_hum = ', n_hum
      ierr = 2
    ELSE

      ierr = 0
      data(1) = TRANSFER(n_head,1.0)                        ! Header size
      data(2:1+n_head) = rads%header(1:n_head)              ! Actual header
  
      data(2+n_head)                            = TRANSFER(n_chan,1.0)
      data(3+n_head         :2+n_head+  n_chan) = rads%brig_temp(1:n_chan)
      data(3+n_head+  n_chan:2+n_head+2*n_chan) = rads%deviation(1:n_chan)
      data(3+n_head+2*n_chan:2+n_head+3*n_chan) = rads%bias_corr(1:n_chan)
      data(3+n_head+3*n_chan:2+n_head+4*n_chan) = rads%an_deviation(1:n_chan)
  
      data(3+n_head+4*n_chan)                                 = TRANSFER(n_temp,1.0)
      data(4+n_head+4*n_chan       :3+n_head+4*n_chan+n_temp) = rads%mod_dry(1:n_temp)
      data(4+n_head+4*n_chan+n_temp)                          = rads%T2m
      data(5+n_head+4*n_chan+n_temp)                          = rads%T_skin
      data(6+n_head+4*n_chan+n_temp)                          = rads%P_surf

      data(7+n_head+4*n_chan+n_temp)                          = TRANSFER(n_hum,1.0)
      data(8+n_head+4*n_chan+n_temp      :7+n_head+4*n_chan+n_temp+n_hum) &
                                                              = rads%mod_hum(1:n_hum)
      data(8+n_head+4*n_chan+n_temp+n_hum)                    = rads%Q2m

      data( 9+n_head+4*n_chan+n_temp+n_hum) = (rads%sensor)
      data(10+n_head+4*n_chan+n_temp+n_hum) = TRANSFER(rads%dvar1_error,1.0)
      data(11+n_head+4*n_chan+n_temp+n_hum:10+n_head+4*n_chan+n_temp+n_hum+max_bias_section)&
                                                              = rads%bias_section(1:max_bias_section)
    ENDIF

    RETURN
    END SUBROUTINE PACK_BIAS

!-------------------------------------------------------------------------------
! Subroutine to unpack bias structure
!-------------------------------------------------------------------------------

    SUBROUTINE UNPACK_BIAS(rads,data,data_len,ierr)

    TYPE(BIAS), INTENT(OUT) :: rads
    REAL,       INTENT(IN)  :: data(:)
    INTEGER,    INTENT(IN)  :: data_len
    INTEGER,    INTENT(OUT) :: ierr

    INTEGER :: n_head, n_chan, n_temp, n_hum

    n_head                = TRANSFER(data(1),1)
    rads%header(1:n_head) = data(2:1+n_head)

    n_chan                   = TRANSFER(data(2+n_head),1)
    rads%brig_temp(1:n_chan) = data(3+n_head         :2+n_head+  n_chan)
    rads%deviation(1:n_chan) = data(3+n_head+  n_chan:2+n_head+2*n_chan)
    rads%bias_corr(1:n_chan) = data(3+n_head+2*n_chan:2+n_head+3*n_chan)
    rads%an_deviation(1:n_chan) = data(3+n_head+ 3*n_chan:2+n_head+4*n_chan)

    n_temp                     = TRANSFER(data(3+n_head+4*n_chan),1)

    IF (n_temp /= nt_levels) THEN
      PRINT *, 'ERROR - DIFFERENT NUMBER OF TEMP LEVELS'
      ierr = 2
      RETURN
    ENDIF

    rads%temp_levels(1:n_temp) = t_levels(1:n_temp)
    rads%mod_dry(1:n_temp)     = data(4+n_head+4*n_chan:3+n_head+4*n_chan+n_temp)
    rads%T2m                   = data(4+n_head+4*n_chan+n_temp)
    rads%T_skin                = data(5+n_head+4*n_chan+n_temp)
    rads%P_surf                = data(6+n_head+4*n_chan+n_temp)

    n_hum  = TRANSFER(data(7+n_head+4*n_chan+n_temp),1)

    IF (n_hum /= nh_levels) THEN
      PRINT *, 'ERROR - DIFFERENT NUMBER OF HUMIDITY LEVELS'
      ierr = 2
      RETURN
    ENDIF

    rads%hum_levels(1:n_hum) = h_levels(1:n_hum)
    rads%mod_hum(1:n_hum)    = data(8+n_head+4*n_chan+n_temp:7+n_head+4*n_chan+n_temp+n_hum)
    rads%Q2m                 = data(8+n_head+4*n_chan+n_temp+n_hum)

    rads%sensor     =  data(9+n_head+4*n_chan+n_temp+n_hum)  
    rads%dvar1_error = TRANSFER(data(10+n_head+4*n_chan+n_temp+n_hum),1)
   
    rads%bias_section(1:max_bias_section) = &
      data(11+n_head+4*n_chan+n_temp+n_hum:10+n_head+4*n_chan+n_temp+n_hum+max_bias_section)
   
    rads%n_header      = n_head
    rads%n_channels    = n_chan
    rads%n_temp_levels = n_temp
    rads%n_hum_levels  = n_hum

    IF (data_len /= 10+n_head+4*n_chan+n_temp+n_hum + max_bias_section) THEN
      PRINT *, 'DATA LENGTH ERROR IN UNPACK_BIAS'
      ierr = 1
    ELSE
      ierr = 0
    ENDIF

    rads%sat_no = NINT(rads%header(1))
    rads%year   = NINT(rads%header(2))
    rads%month  = NINT(rads%header(3))
    rads%day    = NINT(rads%header(4))
    rads%hour   = NINT(rads%header(5))
    rads%min    = NINT(rads%header(6))
    rads%sec    = NINT(rads%header(7))

    rads%lat    = rads%header(8)
    rads%long   = rads%header(9)

    rads%proc_flag = NINT(rads%header(12))

    if (rads%sensor == 0 .or. rads%sensor == 4 .or. rads%sensor == 6 .or. rads%sensor == 15 )then
        rads%scan_pos  = GET_SCAN_RTOVS(NINT(rads%header(13)),NINT(rads%sensor))
     else
        rads%scan_pos  = NINT(rads%header(13))
    endif

    rads%land      = NINT(rads%header(20))

    RETURN
    END SUBROUTINE UNPACK_BIAS

!-------------------------------------------------------------------------------
! Functions ....
!-------------------------------------------------------------------------------

    INTEGER FUNCTION GET_SCAN(minibox)

    INTEGER, INTENT(IN) :: minibox

    INTEGER :: box, mini

    box = MOD(minibox,1000)/10
    mini = MOD(minibox,10)
    GET_SCAN = 3*(MOD((box-1),6)) + MOD(mini-1,3) + 1

    RETURN
    END FUNCTION GET_SCAN

   INTEGER FUNCTION GET_SCAN_RTOVS(scan,sens)

    INTEGER, INTENT(IN) :: scan   ,sens


    SELECT CASE (sens)
    CASE(0)     ! HIRS
      IF ((scan > 56) .OR. (scan < 1)) THEN
        PRINT *, ' UNRECOGNIZED SCAN POSITION:ISCAN', scan
        GET_SCAN_RTOVS = 56
      ELSE
        GET_SCAN_RTOVS = MIN(1+(scan-2)/3,18)
      ENDIF

    CASE(4,15)    ! AMSUB/MHS
      IF ((scan > 90) .OR. (scan < 1)) THEN
        PRINT *, ' UNRECOGNIZED SCAN POSITION:ISCAN', scan
        GET_SCAN_RTOVS = 90
      ELSE

!       GET_SCAN_RTOVS = (scan+2)/3-2
        GET_SCAN_RTOVS = MAX(INT(scan/3),1)
      ENDIF

    CASE(3)    ! AMSUA
       GET_SCAN_RTOVS = scan

    CASE(6)     ! SSMI
      IF ((scan > 64) .OR. (scan < 1)) THEN
        PRINT *, ' UNRECOGNIZED SCAN POSITION:ISCAN', scan
        GET_SCAN_RTOVS = 64
      ELSE
        GET_SCAN_RTOVS = MIN(1+(scan-2)/5,13)
      ENDIF

    CASE DEFAULT
       PRINT *,'GET_SCAN_RTOVS : sensor not defined, sensor=',sens
       CALL EXIT(1)
    END SELECT

    RETURN
    END FUNCTION GET_SCAN_RTOVS
  SUBROUTINE MASK(PLAT,PLONG,LMASK)

! ROUTINE TO ACCESS RADIOSONDE MASK:
! RETURNS LMASK=.TRUE. IF PLAT,PLONG CLOSE TO RADIOSONDE
! LOCATION.  DISTANCE DEFINED IN CREATION OF MASK.

  IMPLICIT NONE

  REAL,    INTENT(INOUT)  :: PLAT, PLONG
  LOGICAL, INTENT(OUT) :: LMASK

  INTEGER :: IMASK(360,181) = 0
  INTEGER :: IERR, ICL, ILEN
! INTEGER :: CRAYOPEN, CRAYREAD, CRAYCLOSE
  INTEGER :: IUMASK = 39, LOOP = 0 

  INTEGER, SAVE :: INIT = 0 
  INTEGER :: IX, IY

  CHARACTER(LEN=1) :: C(600000)

  IF (INIT == 0) THEN

    INIT = 1
    open(169,FILE='mask_asc')
    print * ,' open radiosonde mask file mask_asc '
    read(169,99)imask
    99 FORMAT (1X,90I1)
    close(169)

  ENDIF

  LOOP = LOOP + 1
  IF (PLONG < 0.0) PLONG = PLONG + 360.0
  IX = MOD(NINT(PLONG),360) + 1
  IY = NINT(90.0-PLAT) + 1
  IF (IMASK(IX,IY) == 1) THEN
    LMASK = .TRUE.
  ELSE
    LMASK = .FALSE.
  ENDIF

! IF (LOOP.LE.100) WRITE(6,*) LOOP,PLAT,PLONG,IX,IY,IMASK(IX,IY),LMASK

  RETURN
  END SUBROUTINE MASK

  END MODULE MOD_RAD_BIAS_1C
