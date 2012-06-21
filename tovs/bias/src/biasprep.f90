  PROGRAM BIASPREP

  USE RAD_BIAS

  IMPLICIT NONE

! ACCUMULATE STATS FROM FEEDBACK FILES FOR BIAS CORRECTION PROGS
!--------------------------------------------------------------------------

! IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)

  INTEGER, PARAMETER :: JSUP=9, JSEC0=3, JSEC1=40, JSEC2=64, JSEC3=4, JSEC4=2, &
                        JELEM=20000, JSUBS=400, JCVAL=150, JBUFL=8192, &
                        JBPW=32, JTAB=1000, JCTAB=120, JCTST=1800, JCTEXT=1200, &
                        JWORK=80000, JKEY=46, JBYTE=80000

  INTEGER, PARAMETER :: MAX_PROF=1500000
  INTEGER, PARAMETER :: KELEM=20000
  INTEGER, PARAMETER :: KVALS=80000

  INTEGER, PARAMETER :: dry_bulb=12001

  INTEGER, PARAMETER :: nlevs=max_t_levels
  INTEGER, PARAMETER :: max_temps=2*nlevs+5

  INTEGER :: KBUFF(JBUFL), KBUFR(JBUFL)
  INTEGER :: KSUP(JSUP), KSEC0(JSEC0), KSEC1(JSEC1)
  INTEGER :: KSEC2(JSEC2), KSEC3(JSEC3), KSEC4(JSEC4)
  INTEGER :: KEY(JKEY), KREQ(2) = 0
  INTEGER :: KTDLST(JELEM), KTDEXP(JELEM), KRQ(KELEM) 
  INTEGER :: KDATA(200),KBOXR(JELEM*4)
  INTEGER :: IROWBT(54), IROWDT(max_temps)
  
  REAL :: RQV(KELEM), VALS(KVALS)
  REAL :: VALUES(KVALS), VALUE(KVALS) 

  CHARACTER(LEN=256) :: CF, cout, carg(4)
  CHARACTER(LEN=64)  :: CNAMES(KELEM), CBOXN(JELEM*4)
  CHARACTER(LEN=24)  :: CUNITS(KELEM), CBOXU(JELEM*4)
  CHARACTER(LEN=80)  :: CVALS(KVALS)
  CHARACTER(LEN=80)  :: CVAL(KVALS)
  CHARACTER(LEN=80)  :: YENC

! ---------------------------------------------------------------------------

  INTEGER :: IDDR(100), IARRAY2
  INTEGER :: IERR, ICF, ILEN, FAIL1(50), FAIL2(50)
  INTEGER :: CRAYOPEN, CRAYREAD, CRAYCLOSE
  INTEGER :: IDYMON(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  INTEGER :: JYEAR, JMON, JDAY, ILFN, ILFNZ, IDAY
  INTEGER :: I1DVAR1, I1DVAR1_CL, I1DVAR1_Ns, I1DVAR1_CLD
  INTEGER :: I1DVAR2, I1DVAR2_CL, I1DVAR2_Ns, I1DVAR2_CLD
  INTEGER :: I3DVAR1, I3DVAR2
  INTEGER :: ITIM, IRET, IRSN, IUNIT, ICODE, IST, IEND, IK
  INTEGER :: iistmd, iiendmd
  INTEGER :: IROW, ICOL, ICOL1, IIST1, IIST3, IIEND1, IIEND3
  INTEGER :: ICOLST(5), IFAIL, I
  INTEGER :: KERR, KPMISS, KPRUS, KBUFL, KEL, KTDLEN, KTDEXL
  INTEGER :: KBOX, KAPP, KLEN, KN
  INTEGER :: NRECF1, NRECF2, NREC, NFAIL
  INTEGER :: lev

  CHARACTER(LEN=80) :: YPARMS, YPFTABB, YDEL
  CHARACTER(LEN=8)  :: YTABB
  CHARACTER(LEN=2)  :: YTIM(4) = (/'00','06','12','18'/)
  CHARACTER(LEN=1)  :: C(80000)
  CHARACTER(LEN=80) :: FILE

  TYPE(BIAS) :: input_tovs

  REAL :: ARRAY3(327),P1(18),P2(18)
  REAL :: RDAY

  INTEGER :: count = 1

  LOGICAL :: OPRT, OENC

!---------------------------------------------------------------------------
! INITIALIZE CONSTANTS AND VARIABLES.

  INTEGER :: nbytpw = jbpw/8
  INTEGER :: nvind = 2147483647
  INTEGER :: iobs = 0
  INTEGER :: npack = 0, n = 0, n3dvar = 0
  INTEGER :: NR = 150
  INTEGER :: IZCOUNT1 = 0, IZCOUNT2 = 0
  REAL    :: RVIND = 1.7E38
  REAL    :: eps = 10.0E-10
  LOGICAL :: lra = .FALSE.,  oo = .FALSE., lfirst = .TRUE.
  LOGICAL :: found_3d , found_4d

!---------------------------------------------------------------------------
! NAMELIST INPUT

  INTEGER :: ISAT1, ISAT2, IRTYPE, IRADDEP, IESUITE, IPREPAN, &              ! Namelist 
             IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &  ! Variables
             LOOP2, PROCID1, PROCID2
  LOGICAL :: RTOVS = .FALSE.

  CHARACTER(LEN=4) :: CEXPT

  NAMELIST /INPUTS/ ISAT1, ISAT2, IRTYPE, IRADDEP, IESUITE, IPREPAN, CEXPT, &
                    IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &
                    LOOP2, PROCID1, PROCID2, RTOVS

!---------------------------------------------------------------------------
! BEGIN MAIN PROGRAM

  READ(5,INPUTS,END=100)

  100  CONTINUE

! OPEN OUTPUT FILES

  CALL OPEN_BIAS(UNIT=20,MODE='NEW')
  CALL OPEN_BIAS(UNIT=21,MODE='NEW')

  OPEN(UNIT=7,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=8,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=9,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=10,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=11,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=12,STATUS='UNKNOWN',POSITION='APPEND')

  IF (IRADDEP == 1) THEN
    lra = .TRUE.
    OPEN(22, FORM='UNFORMATTED')
  ENDIF
!---------------------------------------------------------------------------

  WRITE (7,200) ISAT1,IRTYPE
  WRITE (8,200) ISAT2,IRTYPE
  200 FORMAT(/1X,'   SAT I/D  RET TYPE'/1X,2I10)

  WRITE (7,201) IYEAR0,IMON0,IDAY0,IYEARZ,IMONZ,IDAYZ,IDYINC
  WRITE (8,201) IYEAR0,IMON0,IDAY0,IYEARZ,IMONZ,IDAYZ,IDYINC
  201 FORMAT (/1X,' START  YEAR MONTH   DAY   END  YEAR MONTH   DAY', &
              '  DAY INCREMENT'/1X,5X,3I6,6X,3I6,6X,I6)

  JYEAR = IYEAR0
  JMON = IMON0
  JDAY = IDAY0
  ILFN = JYEAR*10000 + JMON*100 + JDAY
  WRITE (7,*) 'START DATE         ',ILFN
  WRITE (8,*) 'START DATE         ',ILFN
  ILFNZ = IYEARZ*10000 + IMONZ*100 + IDAYZ
  WRITE (7,*) 'END DATE           ',ILFNZ
  WRITE (8,*) 'END DATE           ',ILFNZ

mainloop:&
  DO IDAY=1, 100, 1

innerloop:&
    DO ITIM=1, 4

      I1DVAR1 = 0
      I1DVAR1_CL = 0
      I1DVAR1_Ns = 0
      I1DVAR1_CLD = 0
      I1DVAR2 = 0
      I1DVAR2_CL = 0
      I1DVAR2_Ns = 0
      I1DVAR2_CLD = 0
      I3DVAR1 = 0
      I3DVAR2 = 0
      FAIL1 = 0
      FAIL2 = 0

      WRITE (YTABB,'(i8)') ILFN
      YPFTABB = 'prss'//YTABB//YTIM(ITIM)
!---------------------------------------------------------------------------
!     GET FEEDBACK FILES

      IF (IESUITE == 1) THEN
        YPARMS = 'ecfile -da -p/emos/an/'//CEXPT//'/'//YTABB//YTIM(ITIM)// &
                 '/fbtovs get '//YPFTABB                                ! esuite
      ELSE IF (IPREPAN == 1) THEN
        YPARMS = 'ENV=$HOME/.kshrc ksh ecp ec:/prepan/'//CEXPT//'/' &   ! prepan
                  //YTABB//YTIM(ITIM)//'/fbtovs '//YPFTABB
      ELSE
        YPARMS = 'ecfile -da -p/emos/an/0001/'//YTABB//YTIM(ITIM)// &
                 '/fbtovs get '//YPFTABB                                ! ops
      ENDIF
 
      YDEL = 'rm '//YPFTABB
 
      PRINT * ,' ECFILE IN    ',YPARMS
      CALL SYSTEM(YPARMS)
      PRINT * ,' ECFILE PARMS ',NFAIL,IRSN,YPARMS
!---------------------------------------------------------------------------
!     OPEN FILE CONTAINING BUFR DATA.

      IRET = 0
      PRINT * ,' OPENING FILE ',YPFTABB
      CALL PBOPEN(IUNIT,YPFTABB,'r',IRET)
      IF (IRET == -1) PRINT *,'open failed'
      IF (IRET == -2) PRINT *,'Invalid file name'
      IF (IRET == -3) PRINT *,'Invalid open mode specified'
!---------------------------------------------------------------------------
!     SET REQUEST FOR EXPANSION.

      OPRT = .FALSE.
      OENC = .FALSE.
      OPRT = .TRUE.
      ICODE = 0
      NR = 1
      kerr = 0
      KPMISS = 1         ! Set variable to pack big values as missing value indicator
      KPRUS = 0
!---------------------------------------------------------------------------
!     READ BUFR MESSAGE.
      NRECF1 = 0
      NRECF2 = 0
      NREC = 0

 300  CONTINUE

      IF ((IRET /= -1) .AND. (IRET /= -2) .AND. (IRET /= -3)) THEN

readloop:&
        DO
  
          NREC = NREC+1
          IERR = 0
          KBUFL = 0
          IRET = 0
          CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
          IF (IRET == -1) THEN
!           PRINT *,'NUMBER OF SUBSETS     ',iobs
!           PRINT *,'NUMBER OF MESSAGES    ',n
!           PRINT *,'NUMBER OF SELECTIONS  ',isamp
            EXIT readloop
          ENDIF
          IF (IRET == -2) STOP 'File handling problem'
          IF (IRET == -3) STOP 'Array too small for product'
  
          N = N+1
          KBUFL = KBUFL/nbytpw + 1
          IF (N < NR) CYCLE readloop
!---------------------------------------------------------------------------
!         EXPAND BUFR MESSAGE.
   400    CONTINUE
  
          CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
          IF (KERR /= 0) THEN
            PRINT *,'Error in BUS012: ',KERR
            PRINT *,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
            KERR = 0
            CYCLE readloop
          ENDIF
          IF (KSUP(6) > 1) THEN
            KEL = JWORK/KSUP(6)
            CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
                        KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
          ELSE
            KEL = KELEM
            CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
                        KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
          ENDIF
          IF (IERR /= 0) THEN
            IF (ierr == 45) CYCLE readloop
            IF (ierr == 2) ierr = 0
            CALL EXIT(2)
          ENDIF
          iobs = iobs + ksec3(3)
          npack = npack + 1
          CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
          IF (KERR /= 0) CALL EXIT(2)
!---------------------------------------------------------------------------
!         FIRST GET DATA DESCRIPTORS
  
          CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
          IF (KERR /= 0) CALL EXIT(2)
!---------------------------------------------------------------------------
!         4.6 PRINT SECTION 4 (DATA).
   
          IST = 1
          IEND = 52
          ICODE = 0                                   ! Print data
          IF (iend > ksec3(3)) iend = ksec3(3)        ! Resolve bit maps
  
getdata:&
          DO IK=IST, IEND
  
            CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES, &
                       KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU,IERR)
  
!           CALL BUPRTBOX(KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU)
  
            IF (LFIRST) THEN                      ! First get pointers to radiances
              LFIRST = .FALSE.
  
              kn = 0
              DO IROW = 1, KLEN                   ! Get row pointers to
                IF (KBOXR(IROW) == 12062) THEN    ! brightness temperature
                  kn = kn +1
                  IROWBT(kn) = IROW
                ENDIF
              ENDDO
  
              kn = 0
              DO IROW =1, KLEN
                IF (KBOXR(IROW) == dry_bulb) THEN    ! Dry Bulb Temperature
                  kn = kn + 1
                  IF (kn > max_temps) THEN
                    WRITE(6,*) 'Too Many Dry Bulb Reports', kn, irow
                    EXIT
                  ENDIF
                  IROWDT(kn) = IROW
                ENDIF
              ENDDO
   
              iist1 = irowbt(1)                   ! Get 1dvar/3dvar pointers       
              iiend1 = irowbt(27)
              iist3 = irowbt(28)
              iiend3 = irowbt(54)
              iistmd = irowdt(2)
              iiendmd = irowdt(max_temps-1)
              WRITE(6,*)' 1DVAR start end rows=',iist1,iiend1
              WRITE(6,*)' 3DVAR start end rows=',iist3,iiend3
              WRITE(6,*)' Background start end rows=',iistmd,iiendmd
              found_3d = .FALSE.
              found_4d = .FALSE.
   
colloop3d:&
              DO ICOL = 1,KAPP                    ! Now see if 3DVAR columns.......       
                 IF((VALS(1+(ICOL-1)*KLEN) == 225000.0) .AND. &
                    (VALS(3+(ICOL-1)*KLEN) == 61.0) .AND. &
                    (VALS(4+(ICOL-1)*KLEN) == 32.0)) THEN
                  DO IROW = iist3 , iiend3
                    IF (KBOXR(IROW+(ICOL-1)*KLEN) == 225255) THEN
                      WRITE(6,*) ICOL,IROW
                      ICOLST(1) = ICOL-1            ! 3dvar column offsets
                      ICOLST(2) = ICOL
                      ICOLST(3) = ICOL+1
                      ICOLST(4) = ICOL+2
                      ICOLST(5) = ICOL+3
                      found_3d = .TRUE.
                      EXIT colloop3d
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO colloop3d
             IF(.NOT.found_3d)THEN            ! See if 4DVAR
colloop4d:&
              DO ICOL = 1,KAPP                    ! Now see if 4DVAR columns.......       
                 IF((VALS(1+(ICOL-1)*KLEN) == 225000.0) .AND. &
                    (VALS(3+(ICOL-1)*KLEN) == 65.0) .AND. &
                    (VALS(4+(ICOL-1)*KLEN) == 32.0)) THEN
                  DO IROW = iist3 , iiend3
                    IF (KBOXR(IROW+(ICOL-1)*KLEN) == 225255) THEN
                      WRITE(6,*) ICOL,IROW
                      ICOLST(1) = ICOL-1
                      found_4d = .TRUE.
col4dvar:&                      
                      DO ICOL1 = ICOLST(1)+1,KAPP               
                        IF((VALS(1+(ICOL1)*KLEN) == 225000.0) .AND. &
                          (VALS(3+(ICOL1)*KLEN) == 65.0) .AND. &
                          (VALS(4+(ICOL1)*KLEN) == 33.0) .AND. &
                          (VALS(5+(ICOL1)*KLEN) == 1.0) .AND. &
                          (VALS(6+(ICOL1)*KLEN) == 1001.0)) THEN
                          ICOLST(2) = ICOL1
                          ICOLST(3) = ICOL1+1
!                        
                        ELSEIF ((VALS(1+(ICOL1)*KLEN) == 225000.0) .AND. &
                          (VALS(3+(ICOL1)*KLEN) == 65.0) .AND. &
                          (VALS(4+(ICOL1)*KLEN) == 33.0) .AND. &
                          (VALS(5+(ICOL1)*KLEN) == 2.0) .AND. &
                          (VALS(6+(ICOL1)*KLEN) == 999.0)) THEN
                          ICOLST(4) = ICOL1
!                        
                        ELSEIF ((VALS(1+(ICOL1)*KLEN) == 225000.0) .AND. &
                          (VALS(3+(ICOL1)*KLEN) == 65.0) .AND. &
                          (VALS(4+(ICOL1)*KLEN) == 33.0) .AND. &
                          (VALS(5+(ICOL1)*KLEN) == 9.0) .AND. &
                          (VALS(6+(ICOL1)*KLEN) == 999.0)) THEN
                          ICOLST(5) = ICOL1
                        ENDIF
                      ENDDO col4dvar
                      EXIT colloop4d
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO colloop4d
             ENDIF
!               
             IF (.NOT. found_3d .or. .NOT. found_4d) THEN
!               WRITE(6,*)' Warning no 3DVAR or 4DVAR column offsets not found'
             ENDIF
             IF(FOUND_3D)WRITE(6,*)' 3DVAR FEEDBACK FILE'
             IF(FOUND_4D)WRITE(6,*)' 4DVAR FEEDBACK FILE'
             WRITE(6,*)' COLUMN OFFSETS ',ICOLST(1),ICOLST(2),ICOLST(3),ICOLST(4) &
                ,ICOLST(5)
            ENDIF
!------------------------------------------------------------------------------     
   
            IF (RTOVS) THEN
              input_tovs = UNBUFR_RTOVS(iist1,iiend1,iistmd,iiendmd,klen,vals)
            ELSE
              input_tovs = UNBUFR_BIAS(iist1,iiend1,iistmd,iiendmd,klen,vals)
            ENDIF
  
            IF ((vals(357) > 0.0) .AND. (vals(357) < 1000.0) .AND. &
                (vals(357) /= 55.0) .AND. (vals(357) /= 66.0)) THEN
              ifail = 1+ INT(vals(357)/100.0)     ! get 1DVAR failure code
            ELSE
              ifail = 0
            ENDIF
   
!---------------------------------------------------------------------------
!          TO ALLOW FOR CHANGED DEFINITION OF NESDIS PATHS OF 28 APRIIL 92
!          IF (ILFN.GE.920428) array1(18)=array1(18)-64.
!
!          Note that whitin the feedback files the old convention to label 32
!          the clear soundings is retained
!---------------------------------------------------------------------------
  
!           IF (count < 100) THEN
!             CALL PRINT_BIAS(input_tovs)
!             count = count + 1
!           ENDIF
  
            IF (LOOP2 == 1) THEN
              IF (input_tovs%sat_no == ISAT1) THEN
                NRECF1=NRECF1+1
                IF (IZCOUNT1 == MAX_PROF) THEN
                  WRITE(6,*)' ***Warning number of profiles exceeded MAX_PROF **'
                  WRITE(6,*)' ***stopped collecting data **'
                  EXIT readloop
                ENDIF
                IZCOUNT1 = IZCOUNT1 + 1
                CALL WRITE_BIAS(UNIT=20,RADS=input_tovs)
!               WRITE(20) (array1(i),i=7,16), array1(19), array1(18), &
!                         (array1(i),i=20,28), (array1(i),i=iist1,iiend1), &
!                         (array1(i)+array1(i+klen),i=klen+iist1,klen+iiend1) !&
!                          ,p1,p2
  
                CALL RADDEP(vals,iist3,iiend3,icolst,KBOXR,klen,n3dvar,lra)
                IF (n3dvar > 0) i3dvar1 = i3dvar1 + 1
                IF (ifail == 0) THEN
                  i1dvar1 = i1dvar1 + 1
                  SELECT CASE (input_tovs%proc_flag)
                    CASE (clear)
                      i1dvar1_CL = i1dvar1_CL + 1
                    CASE (N_star)
                      i1dvar1_Ns = i1dvar1_Ns + 1
                    CASE (cloudy)
                      i1dvar1_CLD = i1dvar1_CLD + 1
                  END SELECT
                ELSE
                  fail1(ifail) = fail1(ifail) + 1
                ENDIF
              ENDIF
              IF (input_tovs%sat_no == ISAT2) THEN
                NRECF2 = NRECF2 + 1
                IF (IZCOUNT2 == MAX_PROF) THEN
                  WRITE(6,*) ' ***Warning number of profiles exceeded MAX_PROF **'
                  WRITE(6,*) ' ***stopped collecting data **'
                  EXIT readloop
                ENDIF
                IZCOUNT2 = IZCOUNT2 + 1
                CALL WRITE_BIAS(UNIT=21,RADS=input_tovs)
!               WRITE(21) (array1(i),i=7,16), array1(19), array1(18), &
!                         (array1(i),i=20,28), (array1(i),i=iist1,iiend1), &
!                         (array1(i)+array1(i+klen),i=klen+iist1,klen+iiend1) !&
!                          ,p1,p2
                CALL RADDEP(vals,iist3,iiend3,icolst,KBOXR,klen,n3dvar,lra)
                IF (n3dvar > 0) i3dvar2 = i3dvar2 + 1
                IF (ifail == 0) THEN
                  i1dvar2 = i1dvar2 + 1
                  SELECT CASE (input_tovs%proc_flag)
                    CASE (clear)
                      i1dvar2_CL = i1dvar2_CL + 1
                    CASE (N_star)
                      i1dvar2_Ns = i1dvar2_Ns + 1
                    CASE (cloudy)
                      i1dvar2_CLD = i1dvar2_CLD + 1
                  END SELECT
                ELSE
                  fail2(ifail) = fail2(ifail) + 1
                ENDIF
              ENDIF
            ELSEIF ((LOOP2 == 0) .AND. (PROCID1 == 1)) THEN
              IF (input_tovs%sat_no == ISAT1) THEN
                NRECF1 = NRECF1 + 1
                IF (IZCOUNT1 == MAX_PROF) THEN
                  WRITE(6,*) ' ***Warning number of profiles exceeded MAX_PROF **'
                  WRITE(6,*) ' ***stopped collecting data **'
                  EXIT readloop
                ENDIF
                IZCOUNT1 = IZCOUNT1 + 1
                CALL WRITE_BIAS(UNIT=20,RADS=input_tovs)
!               WRITE(20) (array1(i),i=7,16),array1(19),array1(18), &
!                         (array1(i),i=20,28), (array1(i),i=iist1,iiend1), &
!                         (array1(i)+array1(i+klen),i=klen+iist1,klen+iiend1) !&
!                          ,p1,p2
                CALL RADDEP(vals,iist3,iiend3,icolst,KBOXR,klen,n3dvar,lra)
                IF (n3dvar > 0) i3dvar1 = i3dvar1 + 1
                IF (ifail == 0) THEN
                  i1dvar1 = i1dvar1 + 1
                  SELECT CASE (input_tovs%proc_flag)
                    CASE (clear)
                      i1dvar1_CL = i1dvar1_CL + 1
                    CASE (N_star)
                      i1dvar1_Ns = i1dvar1_Ns + 1
                    CASE (cloudy)
                      i1dvar1_CLD = i1dvar1_CLD + 1
                  END SELECT
                ELSE
                  fail1(ifail) = fail1(ifail) + 1
                ENDIF
              ENDIF
            ELSEIF ((LOOP2 == 0) .AND. (PROCID2 == 1)) THEN
              IF (input_tovs%sat_no == ISAT2) THEN
                NRECF2 = NRECF2 + 1
                IF (IZCOUNT2 == MAX_PROF) THEN
                  WRITE(6,*) ' ***Warning number of profiles exceeded MAX_PROF **'
                  WRITE(6,*) ' ***stopped collecting data **'
                  EXIT readloop
                ENDIF
                IZCOUNT2 = IZCOUNT2 + 1
                CALL WRITE_BIAS(UNIT=21,RADS=input_tovs)
!               WRITE(21) (array1(i),i=7,16), array1(19), array1(18), &
!                         (array1(i),i=20,28), (array1(i),i=iist1,iiend1), &
!                         (array1(i)+array1(i+klen),i=klen+iist1,klen+iiend1) !&
!                          ,p1,p2
                CALL RADDEP(vals,iist3,iiend3,icolst,KBOXR,klen,n3dvar,lra)
                IF (n3dvar > 0) i3dvar2 = i3dvar2 + 1
                IF (ifail == 0) THEN
                  i1dvar2 = i1dvar2 + 1
                  SELECT CASE (input_tovs%proc_flag)
                    CASE (clear)
                      i1dvar2_CL = i1dvar2_CL + 1
                    CASE (N_star)
                      i1dvar2_Ns = i1dvar2_Ns + 1
                    CASE (cloudy)
                      i1dvar2_CLD = i1dvar2_CLD + 1
                  END SELECT
                ELSE
                  fail2(ifail) = fail2(ifail) + 1
                ENDIF
              ENDIF
            ENDIF
          ENDDO getdata
        ENDDO readloop

        CALL PBCLOSE(IUNIT,IRET)
        CALL SYSTEM(YDEL)

      ENDIF

!---------------------------------------------------------------------------

      WRITE (7,*) 'NUMBER OF RECORDS READ (INC HEADER)    ',NREC
      WRITE (7,*) 'NUMBER OF RECORDS SELECTED             ',NRECF1
      WRITE (7,*) 'TOTAL NUMBER OF RECORDS OUTPUT         ',IZCOUNT1
      WRITE (7,*) ' '
      WRITE (8,*) 'NUMBER OF RECORDS READ (INC HEADER)    ',NREC
      WRITE (8,*) 'NUMBER OF RECORDS SELECTED             ',NRECF2
      WRITE (8,*) 'TOTAL NUMBER OF RECORDS OUTPUT         ',IZCOUNT2
      WRITE (8,*) ' '
      RDAY = FLOAT(IDAY-1) + FLOAT(ITIM-1)/4.0
      WRITE(9,710) RDAY, NRECF1, I1DVAR1, I3DVAR1, (FAIL1(I),I=1,10)
      WRITE(10,710)RDAY, NRECF2, I1DVAR2, I3DVAR2, (FAIL2(I),I=1,10)
      WRITE(11,710) RDAY, I1DVAR1_CL, I1DVAR1_Ns, I1DVAR1_CLD
      WRITE(12,710) RDAY, I1DVAR2_CL, I1DVAR2_Ns, I1DVAR2_CLD
 710  FORMAT(1X,F5.2,1X,13I8)
      WRITE(6,*)' TOTAL NUMBER OF 3DVAR OBS ', i3dvar1+i3dvar2
      WRITE(6,*)' TOTAL NUMBER OF 1DVAR OBS ', i1dvar1+i1dvar2
    ENDDO innerloop

    JDAY = JDAY + IDYINC
    IF (JDAY > IDYMON(JMON)) THEN
      JDAY = 1
      JMON = JMON + 1
      IF (JMON > 12) THEN
        JMON = 1
        JYEAR = JYEAR + 1
      ENDIF
    ENDIF
    ILFN = JYEAR*10000 + JMON*100 + JDAY
    WRITE (7,*) 'NEW DATE           ', ILFN
    WRITE (8,*) 'NEW DATE           ', ILFN
    IF (ILFN > ILFNZ) EXIT mainloop
  ENDDO mainloop

  STOP
  END

!-------------------------------------------------------------------      

  SUBROUTINE RADDEP(VALS,IIST,IIEND,ICOL,KBOXR,KLEN,N3DVAR,LR)

! Routine to extract 3/4DVAR radiance departures from feedback
! and write values to file.

!-------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER, PARAMETER :: KVALS=80000

  REAL,    INTENT(INOUT)  :: VALS(KVALS)
  INTEGER, INTENT(IN)     :: IIST, IIEND, ICOL(5)
  INTEGER, INTENT(IN)     :: KBOXR(KVALS), KLEN
  INTEGER, INTENT(OUT)    :: N3DVAR
  LOGICAL, INTENT(IN)     :: LR

  INTEGER :: JCOL, IROW, N, I
  INTEGER :: IANDSTF, IACTBIT, IPASBIT, IREJBIT

  INTEGER :: IUSED(27) 

  REAL :: OBUF(176) = 0.0

  N3DVAR = 0
  IUSED(:) = 0
  
jcolloop:&
  DO JCOL=1, ICOL(2)                    ! First see if used in 3/4DVAR
    IF (VALS(3+(JCOL-1)*KLEN) == 63.0 .OR. &
        VALS(3+(JCOL-1)*KLEN) == 67.0) THEN

rowloop:&
      DO IROW=1, KLEN
        IF (KBOXR(IROW+(JCOL-1)*KLEN) == 33234) THEN
          IF ((IROW >= IIST) .AND. (IROW <= IIEND)) THEN
            IANDSTF = NINT(VALS(IROW+(JCOL-1)*KLEN))
            IACTBIT = IBITS(IANDSTF,1,1)
            IPASBIT = IBITS(IANDSTF,2,1)
            IREJBIT = IBITS(IANDSTF,3,1)
            IF (IACTBIT /= 1) CYCLE rowloop
            IF (IPASBIT /= 0) CYCLE rowloop
            IF (IREJBIT /= 0) CYCLE rowloop
            N3DVAR = 1
            IUSED(IROW-IIST+1)=1
          ENDIF
        ENDIF
      ENDDO rowloop
      IF (N3DVAR == 1) EXIT jcolloop
    ENDIF
  ENDDO jcolloop

  IF (N3DVAR == 1) THEN                 ! Construct output array
   
    obuf(1) = float(n3dvar)             ! 3DVAR FLAG
    obuf(2) = vals(7)                   ! sat id
    obuf(3) = vals(14)                  ! lat
    obuf(4) = vals(15)                  ! long
    obuf(5) = vals(8)                   ! year
    obuf(6) = vals(9)                   ! month
    obuf(7) = vals(10)                  ! day
    obuf(8) = vals(11)                  ! hr
    obuf(9) = vals(12)                  ! min
    obuf(10) = vals(13)                 ! sec
    obuf(11) = vals(19)                 ! sat location (nadir angle)
    obuf(12) = vals(18)                 ! clear/cloudy
    obuf(13) = vals(26)                 ! land/sea
    obuf(14) = vals(28)                 ! skin temp
    n = 0

!...write out 3DVAR array         
!...clean up bufr array         

    DO IROW=IIST, IIEND
      DO I=0, 4
        IF (ABS(VALS(IROW+ICOL(I+1)*KLEN))>100.0) VALS(IROW+ICOL(I+1)*KLEN) = -99.0
        IF ((I > 0) .AND. (IUSED(IROW-IIST+1) < 1))VALS(IROW+ICOL(I+1)*KLEN) = -99.0
      ENDDO
    ENDDO

!.. transfer radiances + departures to output array

    DO IROW=IIST, IIEND
      n = n + 1
      obuf(n+14) = VALS(IROW)                ! radiances
    ENDDO
    DO I=0, 4
      DO IROW = IIST , IIEND
        n = n + 1
        obuf(n+14) = VALS(IROW+ICOL(I+1)*KLEN)  ! radiance departures
      ENDDO
    ENDDO

!..write out array         

    IF (LR) WRITE(22) obuf

  ENDIF
  RETURN
  END      
