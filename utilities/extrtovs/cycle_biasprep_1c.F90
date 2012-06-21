!--------------------------------------------------------------------------

  PROGRAM BIASPREP

  USE DECO_BUFR_1C_UTI
  USE EXTR_MODULE_1C

  IMPLICIT NONE

! ACCUMULATE STATS FROM FEEDBACK FILES FOR BIAS CORRECTION PROGS
!--------------------------------------------------------------------------

! IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)

  INTEGER, PARAMETER :: JSUP=9, JSEC0=3, JSEC1=40, JSEC2=64, JSEC3=4, JSEC4=2, &
                        JELEM=20000,   JBUFL=100000, &
                        JBPW=32,    &
                        JWORK=350000, JBYTE=80000

  INTEGER, PARAMETER :: MAX_PROF=1500000
  INTEGER, PARAMETER :: KELEM=20000
  INTEGER, PARAMETER :: KVALS=350000

  INTEGER, PARAMETER :: KNBMOCMA=40000
  INTEGER, PARAMETER :: KVALSUTI=1000



  INTEGER :: KBUFF(JBUFL)
  INTEGER :: KSUP(JSUP), KSEC0(JSEC0), KSEC1(JSEC1)
  INTEGER :: KSEC2(JSEC2), KSEC3(JSEC3), KSEC4(JSEC4)
  INTEGER :: KTDLST(JELEM), KTDEXP(JELEM)
  INTEGER :: KBOXR(JELEM*4)
  INTEGER :: IROWBT(54), kbox11
  
  REAL ::  VALS(KVALS)
  REAL :: VALUES(KVALS)

  CHARACTER(LEN=64)  :: CNAMES(KELEM), CBOXN(JELEM*4)
  CHARACTER(LEN=24)  :: CUNITS(KELEM), CBOXU(JELEM*4)
  CHARACTER(LEN=80)  :: CVALS(KVALS)
  INTEGER             :: OUTUNIT,outunit_h,ih,iband


  REAL :: ROBUTI(KNBMOCMA,KVALSUTI)
  INTEGER :: KCRD,ISAT,J
  INTEGER :: INUMSAT,ISENSOR,ICHAN
  INTEGER :: JO,INB

! ---------------------------------------------------------------------------

  INTEGER :: IERR
  INTEGER :: IDYMON(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  INTEGER :: JYEAR, JMON, JDAY, ILFN
  INTEGER :: ITIM, IUNIT, ICODE, IST, IEND, IK
  INTEGER :: IROW, ICOL, ICOL1, IIST1, IIST3, IIEND1, IIEND3
  INTEGER :: ICOLST(5)
  INTEGER :: KPMISS, KPRUS, KBUFL, KEL, KTDLEN, KTDEXL
  INTEGER :: KBOX, KAPP, KLEN
  INTEGER :: NRECF1, NRECF2, NREC
  INTEGER :: je
  INTEGER :: ILSM = 163
  INTEGER :: IORO = 164
  INTEGER :: ITSK = 165
  INTEGER :: IT2M = 168
  INTEGER :: ITBS = 200
  INTEGER :: IBIA = 300
  INTEGER :: IDFG = 400
  INTEGER :: IDAN = 500
  INTEGER :: ISEC = 600

  CHARACTER(LEN=80) :: YPFTABB
! CHARACTER(LEN=80) :: YPARMS, YPFTABB, YDEL
! CHARACTER(LEN=8)  :: YTABB
! CHARACTER(LEN=2)  :: YTIM(4) = (/'00','06','12','18'/)

  CHARACTER(LEN=20) :: DBNAME = 'ECMA'
  INTEGER :: INFO,IRET 
  REAL :: ZINFO

  TYPE(BIAS) :: input_tovs

  INTEGER :: count = 1

  LOGICAL :: OPRT, OENC

!---------------------------------------------------------------------------
! INITIALIZE CONSTANTS AND VARIABLES.

  INTEGER :: nbytpw = jbpw/8
  INTEGER :: nvind = 2147483647
  INTEGER :: iobs = 0
  INTEGER :: npack = 0, n = 0
  INTEGER :: NR = 150
  INTEGER :: IZCOUNT1 = 0, IZCOUNT2 = 0
  REAL    :: RVIND = 1.7E38
  REAL    :: lwp
  LOGICAL :: lfirst = .TRUE.
  LOGICAL :: found_3d , found_4d
  LOGICAL ::    LL4DVAR

  INTEGER  :: icount_bl = 0
  INTEGER  :: icount_act = 0
  INTEGER  :: icount_used = 0
  INTEGER  :: ifsflag(max_channels),obs_date,obs_time,isecx
!---------------------------------------------------------------------------
! NAMELIST INPUT

! namelist input including iprepan, iesuite for fetching FB file from ECFS
! INTEGER ::  IVARQC, IMCIDAS, IESUITE, IPREPAN, &              ! Namelist 
!            IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &  ! Variables
!              JX,JTIM,ITIM0
! CHARACTER(LEN=4) :: CEXPT
! NAMELIST /INPUTS/ IVARQC, IMCIDAS, IESUITE, IPREPAN, CEXPT, &
!                   IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &
!                     RTOVS,JTIM,ITIM0,SATS,IRTYPES,LL4dvar

  LOGICAL :: RTOVS = .FALSE.

  INTEGER :: SATS(20),IRTYPES(20),INBCHAN(20),IHOURLY(20),I,IFLG
  INTEGER ::  IVARQC, IMCIDAS, NUMSATS,                           & ! Namelist
              IYEAR0, IMON0, IDAY0, ITIM0,                        & ! start date
              IYEARZ, IMONZ, IDAYZ, ITIMZ,                        & ! end date
              JX

  NAMELIST /INPUTS/ IVARQC, IMCIDAS, NUMSATS,                &
                    IYEAR0, IMON0, IDAY0, ITIM0, IHOURLY,    &
                    IYEARZ, IMONZ, IDAYZ, ITIMZ,             &
                    RTOVS,SATS,IRTYPES,INBCHAN,LL4DVAR,YPFTABB

!---------------------------------------------------------------------------
! BEGIN MAIN PROGRAM

! read namelist input
!---------------------------------------------------------------------------
  LL4DVAR=.TRUE.      
  READ(5,INPUTS,END=100)
  100  CONTINUE
  print * ,' namelist inputs'
  WRITE(6,INPUTS  )

  DO i=1,numsats
   CALL OPEN_BIAS(UNIT=200+(i-1),MODE='NEW')
  ENDDO

  OPEN(UNIT=7,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=8,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=9,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=10,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=11,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=12,STATUS='UNKNOWN',POSITION='APPEND')

!---------------------------------------------------------------------------
 NREC=0
 NRECF1=0
 NRECF2=0
 ifsflag(:)=0

 ISECX=MAX_BIAS_SECTION



!---------------------------------------------------------------------------

 CALL EXTR_INIT_1C_0
 CALL EXTR_NAMELIST_1C(KCRD)
 CALL OPENDB(DBNAME,'READONLY',INFO,0)
 CALL EXTR_INIT_1C_1
 INFO=0
 IRET=0
 CALL GETDB('CYCLE_BIASPREP',0,IRET,INFO,0,ZINFO,0,-1,-1,-1,-1,-1,-1)
 INBOBS=IRET
 CALL EXTR_INIT_1C_2
 DO ISAT=1,NUMSATS
   INUMSAT=SATS(ISAT)
   ISENSOR=IRTYPES(ISAT) 
   ICHAN=INBCHAN(ISAT)
   CALL EXTR_INIT_1C_3(KNBMOCMA,KVALSUTI,ROBUTI)
   CALL EXTR_LEC_1C(INUMSAT,ISENSOR,ISECX,ROBUTI,KCRD)
   IF (KCRD /= 0) WRITE(6,*) 'KCRD= ',KCRD
   IF (KCRD == 2) STOP 2
   OUTUNIT= 199 + ISAT

   DO JO=1,NBTOVS
     INPUT_TOVS = UNBUFR_BIAS(ITBS,ITBS+ICHAN-1,   &
                              IBIA,IBIA+ICHAN-1,   &
                              IDFG,IDFG+ICHAN-1,   &
                              IDAN,IDAN+ICHAN-1,   &
                              ILSM,IORO,ITSK,IT2M, &
                              ISEC,ISEC+ISECX-1,   ROBUTI(JO,:) )
     DO JX=1,ICHAN
       INPUT_TOVS%HEADER(21+JX)=0.    ! temporary solution
                                      ! should be ifsflag
     ENDDO

     obs_date=mod(input_tovs%year*10000+input_tovs%month*100+input_tovs%day,1000000)
     obs_time=input_tovs%hour*10000+input_tovs%min  *100+input_tovs%sec
     if(obs_time .le. 0)obs_time=0
 

!    set missing data and bad data to missing
     DO jx=1,ichan   
       IF(input_tovs%sensor == 6) THEN          !    for ssmi
         IF(input_tovs%brig_temp(jx) < 50. .or. input_tovs%brig_temp(jx) > 350. ) THEN
           input_tovs%brig_temp(jx)    = RVIND
           input_tovs%deviation(jx)    = RVIND
           input_tovs%an_deviation(jx) = RVIND
           input_tovs%bias_corr(jx)    = RVIND
         ENDIF
       ELSE                                     !    for other sensors
         IF(input_tovs%brig_temp(jx) < 150. .or. input_tovs%brig_temp(jx) > 400. ) THEN
           input_tovs%brig_temp(jx)    = RVIND
           input_tovs%deviation(jx)    = RVIND
           input_tovs%an_deviation(jx) = RVIND
           input_tovs%bias_corr(jx)    = RVIND
         ENDIF
       ENDIF
     ENDDO

     IF(input_tovs%sensor == 6) THEN
       lwp = 99.
       IF (input_tovs%brig_temp(3) < 280.0 .and. input_tovs%brig_temp(4) < 280.0) THEN
         lwp = 4.2993 + 0.399635 * log(280.0 - input_tovs%brig_temp(3)) &
                      - 1.406920 * log(280.0 - input_tovs%brig_temp(4))
         IF (lwp .gt. 0.01) THEN
!           print*,'--> report rejected'
            DO jx=1,ichan
              input_tovs%brig_temp(jx) = RVIND
              input_tovs%deviation(jx) = RVIND
              input_tovs%an_deviation(jx) = RVIND
              input_tovs%bias_corr(jx) = RVIND
            ENDDO
         ENDIF
       ENDIF
       IF ((input_tovs%brig_temp(4)-input_tovs%brig_temp(5)) < 40.0) THEN
         DO jx=1,ichan
           input_tovs%brig_temp(jx) = RVIND
           input_tovs%deviation(jx) = RVIND
           input_tovs%an_deviation(jx) = RVIND
           input_tovs%bias_corr(jx) = RVIND
         ENDDO
       ENDIF
     ENDIF

     IF (JO == 1 ) CALL PRINT_BIAS(input_tovs)

     IZCOUNT1=IZCOUNT1+1

     CALL WRITE_BIAS(UNIT=OUTUNIT,RADS=input_tovs)
     
   ENDDO

 ENDDO

 CALL PUTDB('CYCLE_BIASPREP',0,IRET,INFO,0,ZINFO,0)
 CALL CLOSEDB(.FALSE.)

 IF (IZCOUNT1 == 0) THEN
   WRITE(6,*) 'no data in cmafoc file, update history files with missing data line !'
   DO I=1,NUMSATS
     JYEAR=IYEAR0
     JMON =IMON0
     JDAY =IDAY0
     ITIM=ITIM0
     IF (IHOURLY(I) == 1) THEN
       ITIM=ITIM0+2
       IF (ITIM >= 24) THEN
         JYEAR=IYEARZ
         JMON =IMONZ
         JDAY =IDAYZ
         ITIM =00
       ENDIF
     ENDIF

     OPEN(UNIT=699+I,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
     OPEN(UNIT=799+I,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
     DO IBAND=1,6
       WRITE(699+I,1001) JYEAR,JMON,JDAY,ITIM      ,&
                         IRTYPES(I),SATS(I),IBAND,-9999,-9999,0
       WRITE(799+I,1001) JYEAR,JMON,JDAY,ITIM      ,&
                         IRTYPES(I),SATS(I),IBAND,-9999,-9999,0
     ENDDO
1001 FORMAT(4i6,i3,i5,i3,i9,i9,i4)
     CLOSE(699+i)
     CLOSE(799+I)

   ENDDO
!  write error message to standard error file/standard output file
   WRITE(0,*) 'no output records, input data file empty ?! IZCOUNT1= ',&
              IZCOUNT1

 ENDIF

 STOP
 END
