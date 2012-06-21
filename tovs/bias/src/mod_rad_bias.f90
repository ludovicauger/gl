  MODULE RAD_BIAS

  IMPLICIT NONE

  INTEGER, PARAMETER :: LONG = SELECTED_REAL_KIND(9,99)

  INTEGER, PARAMETER :: max_t_levels=40, max_hum_levels=40
  INTEGER, PARAMETER :: max_channels=27
  INTEGER, PARAMETER :: max_header=50

  INTEGER, PARAMETER :: max_len_fname = 132
  INTEGER, PARAMETER :: open_mode_len = 8
  INTEGER, PARAMETER :: max_buffer_size = 512

  INTEGER, PARAMETER :: cloudy = 8, n_star = 16, clear = 32

  INTEGER, PARAMETER :: start_header=7, end_header=29

  REAL, PARAMETER :: r_tol = 1e-6

  INTEGER, SAVE :: bias_unit = 20, nt_levels = max_t_levels, nh_levels = max_hum_levels

  REAL, SAVE :: t_levels(max_t_levels) = (/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0, &
                                              10.0,15.0,20.0,25.0,30.0,50.0,60.0,70.0,85.0,100.0, &
                                              115.0,135.0,150.0,200.0,250.0,300.0,350.0, &
                                              400.0,430.0,475.0,500.0,570.0,620.0,670.0, &
                                              700.0,780.0,850.0,920.0,950.0,1000.0/)
  REAL, SAVE :: h_levels(max_t_levels) = (/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0, &
                                              10.0,15.0,20.0,25.0,30.0,50.0,60.0,70.0,85.0,100.0, &
                                              115.0,135.0,150.0,200.0,250.0,300.0,350.0, &
                                              400.0,430.0,475.0,500.0,570.0,620.0,670.0, &
                                              700.0,780.0,850.0,920.0,950.0,1000.0/)

  TYPE BIAS
    INTEGER :: n_header, n_channels, n_temp_levels, n_hum_levels
    INTEGER :: sat_no
    INTEGER :: scan_pos
    INTEGER :: proc_flag
    INTEGER :: land
    INTEGER :: year, month, day, hour, min, sec
    INTEGER :: dvar1_iter, dvar1_error
    REAL :: lat, long
    REAL :: header(max_header)
    REAL :: brig_temp(max_channels), deviation(max_channels), bias_corr(max_channels)
    REAL :: temp_levels(max_t_levels), mod_dry(max_t_levels)
    REAL :: P_surf, T2m, Q2m, T_skin
    REAL :: hum_levels(max_hum_levels), mod_hum(max_hum_levels)
  END TYPE BIAS

  CONTAINS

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

    PRINT 70, 'Scan Position :', rads%scan_pos
    PRINT 70, 'Processing Flag :', rads%proc_flag
    PRINT 70, 'Land/Sea :', rads%land

    PRINT 70, 'dvar1 iteration no : ', rads%dvar1_iter
    PRINT 70, 'dvar1 error flag : ', rads%dvar1_error

    PRINT 71, 'Surface Pressure :', rads%P_surf
    PRINT 71, '2M Temperature :', rads%T2m
    PRINT 72, '2M Humidity :', rads%Q2m
    PRINT 71, 'Skin Temperature :', rads%T_skin

    70 FORMAT (1X,A20,I8)
    71 FORMAT (1X,A20,F8.2)
    72 FORMAT (1X,A20,F8.4)

    WRITE(6,*) rads%n_channels
    DO lev=1, rads%n_channels
      WRITE(6,88) lev, rads%brig_temp(lev), rads%deviation(lev), rads%bias_corr(lev)
    ENDDO
    88 FORMAT(1X,I4, F8.2, 2F6.2)
    WRITE(6,*) ' '

    WRITE(6,*) rads%n_temp_levels
    DO lev=1, rads%n_temp_levels
      WRITE(6,89) rads%temp_levels(lev), rads%mod_dry(lev)
    ENDDO
    89 FORMAT(1X,F12.2,F8.2)
    WRITE(6,*) ' '

    WRITE(6,*) rads%n_hum_levels
    DO lev=1, rads%n_hum_levels
      WRITE(6,90) rads%hum_levels(lev), rads%mod_hum(lev)
    ENDDO
    90 FORMAT(1X,F12.2,F18.8)
    WRITE(6,*) ' '

    RETURN
    END SUBROUTINE PRINT_BIAS


    FUNCTION UNBUFR_BIAS(rad_start,rad_end,mod_start,mod_end,klen,vals)

    IMPLICIT NONE

    TYPE(BIAS) :: UNBUFR_BIAS

    INTEGER, INTENT(IN) :: rad_start, rad_end, mod_start, mod_end, klen

    REAL, INTENT(IN) :: vals(:)

    unbufr_bias%n_header = end_header - start_header + 1
    unbufr_bias%header(1:unbufr_bias%n_header) = vals(start_header:end_header)

    unbufr_bias%sat_no = NINT(unbufr_bias%header(1))
    unbufr_bias%year   = NINT(unbufr_bias%header(2))
    unbufr_bias%month  = NINT(unbufr_bias%header(3))
    unbufr_bias%day    = NINT(unbufr_bias%header(4))
    unbufr_bias%hour   = NINT(unbufr_bias%header(5))
    unbufr_bias%min    = NINT(unbufr_bias%header(6))
    unbufr_bias%sec    = NINT(unbufr_bias%header(7))

    unbufr_bias%lat    = unbufr_bias%header(8)
    unbufr_bias%long   = unbufr_bias%header(9)

    unbufr_bias%proc_flag = NINT(unbufr_bias%header(12))
    unbufr_bias%scan_pos  = GET_SCAN(NINT(unbufr_bias%header(13)))
    unbufr_bias%land      = NINT(unbufr_bias%header(20))

!   Add (undo) previous bias correction on radiances and deviations.

    unbufr_bias%n_channels = rad_end - rad_start + 1
    unbufr_bias%brig_temp(1:unbufr_bias%n_channels) = vals(rad_start:rad_end)
    unbufr_bias%deviation(1:unbufr_bias%n_channels) = vals(klen+rad_start:klen+rad_end) &
                                                    + vals(2*klen+rad_start:2*klen+rad_end)
    unbufr_bias%bias_corr(1:unbufr_bias%n_channels) = vals(2*klen+rad_start:2*klen+rad_end)

    unbufr_bias%n_temp_levels = (mod_end - mod_start)/5 - 1
    unbufr_bias%temp_levels(1:unbufr_bias%n_temp_levels) = vals(mod_start-1:mod_end-11:5)/100.0
    unbufr_bias%P_surf = vals(mod_end-6)/100.0
    unbufr_bias%mod_dry(1:unbufr_bias%n_temp_levels) = vals(mod_start:mod_end-10:5)
    unbufr_bias%T2m = vals(mod_end-5)
    unbufr_bias%T_skin = vals(mod_end)

    unbufr_bias%n_hum_levels = unbufr_bias%n_temp_levels
    unbufr_bias%hum_levels(1:unbufr_bias%n_hum_levels) = vals(mod_start-1:mod_end-11:5)/100.0
    unbufr_bias%mod_hum(1:unbufr_bias%n_hum_levels) = vals(mod_start+2:mod_end-8:5)
    unbufr_bias%Q2m = vals(mod_end-3)

    unbufr_bias%dvar1_iter = NINT(vals(mod_end+31))
    unbufr_bias%dvar1_error = NINT(vals(mod_end+32))

    RETURN
    END FUNCTION UNBUFR_BIAS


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

    IF ((open_mode(1:3) == 'OLD') .AND. ((PRESENT(tmp_levels)) .OR. (PRESENT(hm_levels)))) THEN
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
    ELSE
      READ(unit) nt_levels, t_levels(1:nt_levels)
      READ(unit) nh_levels, h_levels(1:nh_levels)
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
      STOP
    ENDIF

    bias_unit = temp_unit

    CALL PACK_BIAS(rads,data,data_len,ierr)             ! Pack Buffer

    IF (ierr == 0) WRITE(bias_unit) data_len, data(1:data_len)

    RETURN
    END SUBROUTINE WRITE_BIAS
   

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

    data_len = 10+n_head+3*n_chan+n_temp+n_hum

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
  
      data(3+n_head+3*n_chan)                                 = TRANSFER(n_temp,1.0)
      data(4+n_head+3*n_chan       :3+n_head+3*n_chan+n_temp) = rads%mod_dry(1:n_temp)
      data(4+n_head+3*n_chan+n_temp)                          = rads%T2m
      data(5+n_head+3*n_chan+n_temp)                          = rads%T_skin
      data(6+n_head+3*n_chan+n_temp)                          = rads%P_surf

      data(7+n_head+3*n_chan+n_temp)                          = TRANSFER(n_hum,1.0)
      data(8+n_head+3*n_chan+n_temp      :7+n_head+3*n_chan+n_temp+n_hum) &
                                                              = rads%mod_hum(1:n_hum)
      data(8+n_head+3*n_chan+n_temp+n_hum)                    = rads%Q2m

      data( 9+n_head+3*n_chan+n_temp+n_hum) = TRANSFER(rads%dvar1_iter,1.0)
      data(10+n_head+3*n_chan+n_temp+n_hum) = TRANSFER(rads%dvar1_error,1.0)
    ENDIF

    RETURN
    END SUBROUTINE PACK_BIAS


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

    n_temp                     = TRANSFER(data(3+n_head+3*n_chan),1)

    IF (n_temp /= nt_levels) THEN
      PRINT *, 'ERROR - DIFFERENT NUMBER OF TEMP LEVELS'
      ierr = 2
      RETURN
    ENDIF

    rads%temp_levels(1:n_temp) = t_levels(1:n_temp)
    rads%mod_dry(1:n_temp)     = data(4+n_head+3*n_chan:3+n_head+3*n_chan+n_temp)
    rads%T2m                   = data(4+n_head+3*n_chan+n_temp)
    rads%T_skin                = data(5+n_head+3*n_chan+n_temp)
    rads%P_surf                = data(6+n_head+3*n_chan+n_temp)

    n_hum  = TRANSFER(data(7+n_head+3*n_chan+n_temp),1)

    IF (n_hum /= nh_levels) THEN
      PRINT *, 'ERROR - DIFFERENT NUMBER OF HUMIDITY LEVELS'
      ierr = 2
      RETURN
    ENDIF

    rads%hum_levels(1:n_hum) = h_levels(1:n_hum)
    rads%mod_hum(1:n_hum)    = data(8+n_head+3*n_chan+n_temp:7+n_head+3*n_chan+n_temp+n_hum)
    rads%Q2m                 = data(8+n_head+3*n_chan+n_temp+n_hum)

    rads%dvar1_iter = TRANSFER(data(9+n_head+3*n_chan+n_temp+n_hum),1)  
    rads%dvar1_error = TRANSFER(data(10+n_head+3*n_chan+n_temp+n_hum),1)

    rads%n_header      = n_head
    rads%n_channels    = n_chan
    rads%n_temp_levels = n_temp
    rads%n_hum_levels  = n_hum

    IF (data_len /= 10+n_head+3*n_chan+n_temp+n_hum ) THEN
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
    rads%scan_pos  = GET_SCAN(NINT(rads%header(13)))
    rads%land      = NINT(rads%header(20))

    RETURN
    END SUBROUTINE UNPACK_BIAS


    INTEGER FUNCTION GET_SCAN(minibox)

    INTEGER, INTENT(IN) :: minibox

    INTEGER :: box, mini

    box = MOD(minibox,1000)/10
    mini = MOD(minibox,10)
    GET_SCAN = 3*(MOD((box-1),6)) + MOD(mini-1,3) + 1

    RETURN
    END FUNCTION GET_SCAN

    FUNCTION UNBUFR_RTOVS(rad_start,rad_end,mod_start,mod_end,klen,vals)

    IMPLICIT NONE

    TYPE(BIAS) :: unbufr_rtovs

    INTEGER, INTENT(IN) :: rad_start, rad_end, mod_start, mod_end, klen

    REAL, INTENT(IN) :: vals(:)

    unbufr_rtovs%n_header = end_header - start_header + 1
    unbufr_rtovs%header(1:unbufr_rtovs%n_header) = vals(start_header:end_header)

    unbufr_rtovs%sat_no = NINT(unbufr_rtovs%header(1))
    unbufr_rtovs%year   = NINT(unbufr_rtovs%header(2))
    unbufr_rtovs%month  = NINT(unbufr_rtovs%header(3))
    unbufr_rtovs%day    = NINT(unbufr_rtovs%header(4))
    unbufr_rtovs%hour   = NINT(unbufr_rtovs%header(5))
    unbufr_rtovs%min    = NINT(unbufr_rtovs%header(6))
    unbufr_rtovs%sec    = NINT(unbufr_rtovs%header(7))

    unbufr_rtovs%lat    = unbufr_rtovs%header(8)
    unbufr_rtovs%long   = unbufr_rtovs%header(9)

    unbufr_rtovs%proc_flag = NINT(unbufr_rtovs%header(12))
    unbufr_rtovs%scan_pos  = GET_SCAN_RTOVS(NINT(unbufr_rtovs%header(13)))
    unbufr_rtovs%land      = NINT(unbufr_rtovs%header(20))

!   Add (undo) previous bias correction on radiances and deviations.

    unbufr_rtovs%n_channels = rad_end - rad_start + 1
    unbufr_rtovs%brig_temp(1:unbufr_rtovs%n_channels) = vals(rad_start:rad_end)
    unbufr_rtovs%deviation(1:unbufr_rtovs%n_channels) = vals(klen+rad_start:klen+rad_end) &
                                                    + vals(2*klen+rad_start:2*klen+rad_end)
    unbufr_rtovs%bias_corr(1:unbufr_rtovs%n_channels) = vals(2*klen+rad_start:2*klen+rad_end)

    unbufr_rtovs%n_temp_levels = (mod_end - mod_start)/5 - 1
    unbufr_rtovs%temp_levels(1:unbufr_rtovs%n_temp_levels) = vals(mod_start-1:mod_end-11:5)/100.0
    unbufr_rtovs%P_surf = vals(mod_end-6)/100.0
    unbufr_rtovs%mod_dry(1:unbufr_rtovs%n_temp_levels) = vals(mod_start:mod_end-10:5)
    unbufr_rtovs%T2m = vals(mod_end-5)
    unbufr_rtovs%T_skin = vals(mod_end)

    unbufr_rtovs%n_hum_levels = unbufr_rtovs%n_temp_levels
    unbufr_rtovs%hum_levels(1:unbufr_rtovs%n_hum_levels) = vals(mod_start-1:mod_end-11:5)/100.0
    unbufr_rtovs%mod_hum(1:unbufr_rtovs%n_hum_levels) = vals(mod_start+2:mod_end-8:5)
    unbufr_rtovs%Q2m = vals(mod_end-3)

    unbufr_rtovs%dvar1_iter = NINT(vals(mod_end+31))
    unbufr_rtovs%dvar1_error = NINT(vals(mod_end+32))

    RETURN
    END FUNCTION UNBUFR_RTOVS

    INTEGER FUNCTION GET_SCAN_RTOVS(minibox)

    INTEGER, INTENT(IN) :: minibox

    INTEGER :: scan

    scan = MOD(minibox,100)
    IF ((scan > 56) .OR. (scan < 1)) THEN
      PRINT *, ' UNRECOGNIZED SCAN POSITION:ISCAN', scan
      GET_SCAN_RTOVS = 10
    ELSE
      GET_SCAN_RTOVS = MIN(1+(scan-2)/3,18)
    ENDIF
    RETURN
    END FUNCTION GET_SCAN_RTOVS

  END MODULE RAD_BIAS

