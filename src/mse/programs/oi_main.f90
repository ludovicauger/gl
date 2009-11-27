PROGRAM OI_MAIN
! ------------------------------------------------------------------------------------
!  **********************************************************************************
!
!  Program to perform within SURFEX 
!  a soil analysis for water content and temperature 
!  using the Meteo-France optimum interpolation technique of Giard and Bazile (2000)
!
!  Derived from CANARI subroutines externalized by Lora Taseva (Dec. 2007)
!
!  Author : Jean-Francois Mahfouf (01/2008)
!
!  Modifications : The I/O of this version follow the newly available LFI format
!                  in SURFEX (05/2008) 
!
! ***********************************************************************************
! ------------------------------------------------------------------------------------
 USE MODD_TYPE_DATE_SURF
 USE MODI_READ_SURF
 USE MODI_SUNPOS
 USE MODI_WRITE_SURF
 USE MODI_OL_ALLOC_ATM
 USE MODD_OL_FILEID
 USE MODI_INIT_IO_SURF_n
 USE MODI_END_IO_SURF_n
 USE MODI_OPEN_NAMELIST
 USE MODI_CLOSE_NAMELIST
 USE MODI_TEST_NAM_VAR_SURF
 USE MODE_POS_SURF
 USE MODD_IO_SURF_LFI,ONLY : CFILEIN_LFI, CFILEOUT_LFI
 USE MODD_CSTS,       ONLY : XDAY
 USE MODI_CONVERT_COVER_FRAC
 USE MODI_GET_SIZE_FULL_n
 USE MODI_READ_COVER_n
 USE MODD_SURF_ATM_n,      ONLY :  CSEA,      CWATER,      CTOWN,      CNATURE, &
                                   XSEA,      XWATER,      XTOWN,      XNATURE,&
                                   NSIZE_SEA, NSIZE_WATER, NSIZE_TOWN, NSIZE_NATURE, &
                                   NR_SEA,    NR_WATER,    NR_TOWN,&
                                   NR_NATURE, XCOVER, NDIM_FULL, NSIZE_FULL, &
                                   NDIM_NATURE, NDIM_SEA, NDIM_WATER, NDIM_TOWN
!
! -------------------------------------------------------------------------------------
!
 IMPLICIT NONE
 INTEGER                                  :: IDAT, NSSSSS
 CHARACTER(LEN=28)                        :: YNAMELIST = 'OPTIONS.nam                 '
!
!    Declarations of local variables
!
 CHARACTER(LEN=3), PARAMETER              :: YINIT     = 'ALL'
 CHARACTER(LEN=6)                         :: YPROGRAM  = 'LFI   '
 INTEGER                                  :: IYEAR                      ! current year (UTC)
 INTEGER                                  :: IMONTH                     ! current month (UTC)
 INTEGER                                  :: IDAY                       ! current day (UTC)
 INTEGER                                  :: IHOUR                      ! current day (UTC)
 REAL                                     :: ZTIME                      ! current time since start of the run (s)
 REAL                                     :: PTSTEP_OUTPUT,PTSTEP_FORC  ! OUPUT step, Duration and FORCING Step
 INTEGER                                  :: IRESP,PATCH_NUMBER         ! return code
 INTEGER                                  :: ILOBS                      ! Namelist unit number
 TYPE (DATE_TIME)                         :: TTIME                      ! Current date and time
 INTEGER                                  :: INB_FORC                   ! NB Forcing step
 INTEGER                                  :: NBOUTPUT                   ! Number of time step
 INTEGER                                  :: ISTEP                      ! 
 INTEGER                                  :: IND                 
 REAL                                     :: ZTS
!
! Arrays for soil OI analysis
!
 REAL, DIMENSION (:), ALLOCATABLE         :: PWS
 REAL, DIMENSION (:), ALLOCATABLE         :: PWP
 REAL, DIMENSION (:), ALLOCATABLE         :: PTS
 REAL, DIMENSION (:), ALLOCATABLE         :: PTP
 REAL, DIMENSION (:), ALLOCATABLE         :: PTL
 REAL, DIMENSION (:), ALLOCATABLE         :: PSNS
 REAL, DIMENSION (:), ALLOCATABLE         :: PLAI
 REAL, DIMENSION (:), ALLOCATABLE         :: PVEG
 REAL, DIMENSION (:), ALLOCATABLE         :: PRSMIN
 REAL, DIMENSION (:), ALLOCATABLE         :: PD2
 REAL, DIMENSION (:), ALLOCATABLE         :: PSAB
 REAL, DIMENSION (:), ALLOCATABLE         :: PARG
 REAL, DIMENSION (:), ALLOCATABLE         :: PLAT
 REAL, DIMENSION (:), ALLOCATABLE         :: PLON
 REAL, DIMENSION (:), ALLOCATABLE         :: PTSUN
 REAL, DIMENSION (:), ALLOCATABLE         :: PZENITH
 REAL, DIMENSION (:), ALLOCATABLE         :: PAZIMSOL
 REAL, DIMENSION (:), ALLOCATABLE         :: PTCLS
 REAL, DIMENSION (:), ALLOCATABLE         :: PHCLS
 REAL, DIMENSION (:,:), ALLOCATABLE       :: PRAIN
 REAL, DIMENSION (:,:), ALLOCATABLE       :: PSNOW
 REAL, DIMENSION (:,:), ALLOCATABLE       :: PWIND
 REAL, DIMENSION (:,:), ALLOCATABLE       :: PSWD
 REAL, DIMENSION (:,:), ALLOCATABLE       :: PSWS
 REAL, DIMENSION (:), ALLOCATABLE         :: PUCLS
 REAL, DIMENSION (:), ALLOCATABLE         :: PVCLS
 REAL, DIMENSION (:), ALLOCATABLE         :: PEVAP
 REAL, DIMENSION (:), ALLOCATABLE         :: PEVAPTR
 REAL, DIMENSION (:), ALLOCATABLE         :: PT2M_O
 REAL, DIMENSION (:), ALLOCATABLE         :: PHU2M_O
 REAL, DIMENSION (:), ALLOCATABLE         :: ZT2INC
 REAL, DIMENSION (:), ALLOCATABLE         :: ZH2INC
!
 REAL, DIMENSION (:), ALLOCATABLE         :: ZWS
 REAL, DIMENSION (:), ALLOCATABLE         :: ZWP
 REAL, DIMENSION (:), ALLOCATABLE         :: ZTL
 REAL, DIMENSION (:), ALLOCATABLE         :: ZTCLS
 REAL, DIMENSION (:), ALLOCATABLE         :: ZHCLS
 REAL, DIMENSION (:), ALLOCATABLE         :: ZUCLS
 REAL, DIMENSION (:), ALLOCATABLE         :: ZVCLS
 REAL, DIMENSION (:), ALLOCATABLE         :: PSSTC
 REAL, DIMENSION (:), ALLOCATABLE         :: PWPINC1
 REAL, DIMENSION (:), ALLOCATABLE         :: PWPINC2
 REAL, DIMENSION (:), ALLOCATABLE         :: PWPINC3
 REAL, DIMENSION (:), ALLOCATABLE         :: PT2MBIAS
 REAL, DIMENSION (:), ALLOCATABLE         :: PH2MBIAS
 REAL, DIMENSION (:), ALLOCATABLE         :: PRRCN
 REAL, DIMENSION (:), ALLOCATABLE         :: PRRCL
 REAL, DIMENSION (:), ALLOCATABLE         :: PRRSN
 REAL, DIMENSION (:), ALLOCATABLE         :: PRRSL
 REAL, DIMENSION (:), ALLOCATABLE         :: PATMNEB
 REAL, DIMENSION (:), ALLOCATABLE         :: PITM
 REAL, DIMENSION (:), ALLOCATABLE         :: PALBF
 REAL, DIMENSION (:), ALLOCATABLE         :: PEMISF
 REAL, DIMENSION (:), ALLOCATABLE         :: PZ0F
 REAL, DIMENSION (:), ALLOCATABLE         :: PIVEG
 REAL, DIMENSION (:), ALLOCATABLE         :: PZ0H
 REAL, DIMENSION (:), ALLOCATABLE         :: PTSC
 REAL, DIMENSION (:), ALLOCATABLE         :: PTPC
 REAL, DIMENSION (:), ALLOCATABLE         :: PWSC
 REAL, DIMENSION (:), ALLOCATABLE         :: PWPC
 REAL, DIMENSION (:), ALLOCATABLE         :: PSNC
 REAL, DIMENSION (:), ALLOCATABLE         :: ZEVAP
 REAL, DIMENSION (:), ALLOCATABLE         :: ZEVAPTR
 REAL, DIMENSION (:), ALLOCATABLE         :: PGELAT
 REAL, DIMENSION (:), ALLOCATABLE         :: PGELAM
 REAL, DIMENSION (:), ALLOCATABLE         :: PGEMU
 REAL, DIMENSION (:), ALLOCATABLE         :: ZTEMP
!
 INTEGER                                  :: I,J
 CHARACTER(LEN=3)                         :: YVAR    ! Name of the control variable (syntax of surfex in PREP.txt file )
 CHARACTER(LEN=100)                       :: YPREFIX !The prefix of the control variable (in PREP.txt file)
 INTEGER                                  :: ILUOUT                    ! ascii output unit number
 INTEGER                                  :: ILUNAM                    ! namelist unit number
 LOGICAL                                  :: GFOUND
 LOGICAL                                  :: LPRINT
 REAL                                     :: TPRT, GCONV, RD1, RPI, RG, RLV
 REAL                                     :: ZWS_06, ZWS_07, ZTS_06, ZTS_07, ZTP_06, ZTP_07, ZWP_06, ZWP_07, ZFRAC
 REAL                                     :: ZWS_08, ZTS_08, ZTP_08, ZWP_08
!
! -----------------------------------------------------------------------
!
 print *,'--------------'
 print *,'start oi_assim'
 print *,'--------------'
!
 CALL GOTO_SURFEX(1)
!
!       1.    Initializations
!
 GCONV=1.0E3
 RD1=0.01
 RPI=2.*ASIN(1.0)
 RG=9.80665
 RLV=2.5E+6
 LPRINT=.TRUE.
!
 CALL INI_CSTS
!
 CALL INI_DATA_COVER(YPROGRAM)
!
!   File handling definition
!
 CFILEIN_LFI = 'PREP'        ! output of PREP
!
!   Read grid dimension for allocation
!
 CALL INIT_IO_SURF_n(YPROGRAM,'FULL  ','SURF  ','READ ')
!
!   Find current time
!
 CALL READ_SURF(YPROGRAM,'DTCUR',TTIME,IRESP)
!
!   Time initialization 
!
 IYEAR  = TTIME%TDATE%YEAR
 IMONTH = TTIME%TDATE%MONTH
 IDAY   = TTIME%TDATE%DAY
 ZTIME  = TTIME%TIME
 NSSSSS = ZTIME 
 IF (NSSSSS > 86400) NSSSSS = NSSSSS - 86400
!
!   Reading grid characteristics to perform nature mask
!
 CALL READ_SURF(YPROGRAM,'SEA   ',CSEA   ,IRESP)
 CALL READ_SURF(YPROGRAM,'WATER ',CWATER ,IRESP)
 CALL READ_SURF(YPROGRAM,'NATURE',CNATURE,IRESP)
 CALL READ_SURF(YPROGRAM,'TOWN  ',CTOWN  ,IRESP)
!
 CALL READ_SURF(YPROGRAM,'DIM_FULL  ',NDIM_FULL,  IRESP)
 CALL READ_SURF(YPROGRAM,'DIM_SEA   ',NDIM_SEA,   IRESP)
 CALL READ_SURF(YPROGRAM,'DIM_NATURE',NDIM_NATURE,IRESP)
 CALL READ_SURF(YPROGRAM,'DIM_WATER ',NDIM_WATER, IRESP)
 CALL READ_SURF(YPROGRAM,'DIM_TOWN  ',NDIM_TOWN,  IRESP)
!
!   Get number of points on this proc
!
 CALL GET_SIZE_FULL_n(YPROGRAM,NDIM_FULL,NSIZE_FULL)
 CALL READ_COVER_n(YPROGRAM)
 CALL END_IO_SURF_n(YPROGRAM)
 CALL IO_BUFF_CLEAN_n
!
!   Perform masks (only nature used)
!
 ALLOCATE(XSEA   (NDIM_FULL))
 ALLOCATE(XNATURE(NDIM_FULL))
 ALLOCATE(XWATER (NDIM_FULL))
 ALLOCATE(XTOWN  (NDIM_FULL))
!
 CALL CONVERT_COVER_FRAC(XCOVER,XSEA,XNATURE,XTOWN,XWATER)
!
 NSIZE_NATURE = COUNT(XNATURE(:) > 0.0)
 NSIZE_TOWN   = COUNT(XTOWN(:)   > 0.0)
 NSIZE_WATER  = COUNT(XWATER(:)  > 0.0)
 NSIZE_SEA    = COUNT(XSEA(:)    > 0.0)
!
 ALLOCATE(NR_NATURE (NSIZE_NATURE))
 ALLOCATE(NR_TOWN   (NSIZE_TOWN  ))
 ALLOCATE(NR_WATER  (NSIZE_WATER ))
 ALLOCATE(NR_SEA    (NSIZE_SEA   ))
!
 CALL GET_1D_MASK( NSIZE_SEA,    NDIM_FULL, XSEA   , NR_SEA   )
 CALL GET_1D_MASK( NSIZE_WATER,  NDIM_FULL, XWATER , NR_WATER )
 CALL GET_1D_MASK( NSIZE_TOWN,   NDIM_FULL, XTOWN  , NR_TOWN  )
 CALL GET_1D_MASK( NSIZE_NATURE, NDIM_FULL, XNATURE, NR_NATURE)
!
!   Read number of patches and stop if not one
!
 CALL INIT_IO_SURF_n(YPROGRAM,'NATURE','ISBA  ','READ ')
!
 ALLOCATE(PWS(NDIM_FULL))
 ALLOCATE(PWP(NDIM_FULL))
 ALLOCATE(PTS(NDIM_FULL))
 ALLOCATE(PTP(NDIM_FULL))
 ALLOCATE(PTL(NDIM_FULL))
 ALLOCATE(PSNS(NDIM_FULL))
 ALLOCATE(PLAI(NDIM_FULL))
 ALLOCATE(PVEG(NDIM_FULL))
 ALLOCATE(PRSMIN(NDIM_FULL))
 ALLOCATE(PD2(NDIM_FULL))
 ALLOCATE(PSAB(NDIM_FULL))
 ALLOCATE(PARG(NDIM_FULL))
 ALLOCATE(ZTEMP(NSIZE_NATURE))
!
!  Read control variables and surface properties
!
 CALL READ_SURF(YPROGRAM,'WG1',ZTEMP,IRESP)
 PWS(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
    J = J + 1
    PWS(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'WG2',ZTEMP,IRESP)
 PWP(:) = 999.0
 J = 0 
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PWP(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'TG1',ZTEMP,IRESP)
 PTS(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PTS(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'TG2',ZTEMP,IRESP)
 PTP(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PTP(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'WGI2',ZTEMP,IRESP)
 PTL(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PTL(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'WSNOW_VEG1',ZTEMP,IRESP)
 PSNS(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PSNS(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'D_LAI_T07',ZTEMP,IRESP)
 PLAI(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PLAI(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'D_VEG_T07',ZTEMP,IRESP)
 PVEG(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PVEG(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'D_RSMIN',ZTEMP,IRESP)
 PRSMIN(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1 
     PRSMIN(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'D_DG2',ZTEMP,IRESP)
 PD2(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PD2(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'SAND',ZTEMP,IRESP)
 PSAB(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PSAB(I) = ZTEMP(J)
   ENDIF
 ENDDO
 CALL READ_SURF(YPROGRAM,'CLAY',ZTEMP,IRESP)
 PARG(:) = 999.0
 J = 0
 DO I=1,NDIM_FULL
   IF (XNATURE(I) > 0.0) THEN
     J = J + 1
     PARG(I) = ZTEMP(J)
   ENDIF
 ENDDO

 IF (LPRINT) THEN
  J = NR_NATURE(1000)
  print *,'content of WG1',PWS(j)
  print *,'content of WG2',PWP(j)
  print *,'content of TG1',PTS(j)
  print *,'content of TG2',PTP(j)
  print *,'content of WGI2',PTL(j)
  print *,'content of WSNOW_VEG1',PSNS(j)
  print *,'content of LAI',PLAI(j)
  print *,'content of VEG',PVEG(j)
  print *,'content of RSMIN',PRSMIN(j)
  print *,'content of DATA_DG2',PD2(j)
  print *,'content of SAND',PSAB(j)
  print *,'content of CLAY',PARG(j)
 ENDIF
!
 CALL END_IO_SURF_n(YPROGRAM)
 CALL IO_BUFF_CLEAN_n
!
!  Interface (allocate arrays)
!
 ALLOCATE(PLAT(NDIM_FULL))
 ALLOCATE(PLON(NDIM_FULL))
 ALLOCATE(PTCLS(NDIM_FULL))
 ALLOCATE(PHCLS(NDIM_FULL))
 ALLOCATE(PUCLS(NDIM_FULL))
 ALLOCATE(PVCLS(NDIM_FULL))
 ALLOCATE(PEVAP(NDIM_FULL))
 ALLOCATE(PEVAPTR(NDIM_FULL))
 ALLOCATE (ZWP(NDIM_FULL))
 ALLOCATE (ZWS(NDIM_FULL))
 ALLOCATE (ZTL(NDIM_FULL))
 ALLOCATE (ZTCLS(NDIM_FULL))
 ALLOCATE (ZHCLS(NDIM_FULL))
 ALLOCATE (ZUCLS(NDIM_FULL))
 ALLOCATE (ZVCLS(NDIM_FULL))
 ALLOCATE (PSSTC(NDIM_FULL))
 ALLOCATE (PWPINC1(NDIM_FULL))
 ALLOCATE (PWPINC2(NDIM_FULL))
 ALLOCATE (PWPINC3(NDIM_FULL))
 ALLOCATE (PT2MBIAS(NDIM_FULL))
 ALLOCATE (PH2MBIAS(NDIM_FULL))
 ALLOCATE (PRRCN(NDIM_FULL))
 ALLOCATE (PRRCL(NDIM_FULL))
 ALLOCATE (PRRSN(NDIM_FULL))
 ALLOCATE (PRRSL(NDIM_FULL))
 ALLOCATE (PATMNEB(NDIM_FULL))
 ALLOCATE (PITM(NDIM_FULL))
 ALLOCATE (PALBF(NDIM_FULL))
 ALLOCATE (PEMISF(NDIM_FULL))
 ALLOCATE (PZ0F(NDIM_FULL))
 ALLOCATE (PIVEG(NDIM_FULL))
 ALLOCATE (PZ0H(NDIM_FULL))
 ALLOCATE (PTSC(NDIM_FULL))
 ALLOCATE (PTPC(NDIM_FULL))
 ALLOCATE (PWSC(NDIM_FULL))
 ALLOCATE (PWPC(NDIM_FULL)) 
 ALLOCATE (PSNC(NDIM_FULL))
 ALLOCATE (ZEVAP(NDIM_FULL))
 ALLOCATE (ZEVAPTR(NDIM_FULL))
 ALLOCATE (PGELAT(NDIM_FULL))
 ALLOCATE (PGELAM(NDIM_FULL))
 ALLOCATE (PGEMU(NDIM_FULL))
 ALLOCATE (PT2M_O(NDIM_FULL))
 ALLOCATE (PHU2M_O(NDIM_FULL))
!
! Read atmospheric forecast fields from FA files 
!
 OPEN (UNIT=111,FILE='ICMSHALAD.dat',FORM='FORMATTED',STATUS='OLD')
 DO I=1,NDIM_FULL
   READ (111,*) PLON(I),PLAT(I),PRRCL(I),PRRSL(I),PRRCN(I),PRRCL(I),PATMNEB(I),PIVEG(I),PITM(I)
 ENDDO
 CLOSE (UNIT=111)
 print *,'read ICMSHALAD OK'
!
 OPEN (UNIT=111,FILE='ICMSHALAD2.dat',FORM='FORMATTED',STATUS='OLD')
 DO I=1,NDIM_FULL
   READ (111,*) PLON(I),PLAT(I),PTCLS(I),PHCLS(I),PUCLS(I),PVCLS(I),PEVAP(I),PEVAPTR(I)
 ENDDO
 CLOSE (UNIT=111)
 print *,'read ICMSHALAD2 OK'
!
 OPEN(UNIT=111,FILE='SURFANAL.dat',FORM='FORMATTED',STATUS='OLD')
 DO I=1,NDIM_FULL
   READ (111,*) PLON(I),PLAT(I),PT2M_O(I),PHU2M_O(I),ZTS
   IF (PITM(I) == 0.0) THEN
     PTS(I) = ZTS
     PTP(I) = ZTS
   ENDIF
 ENDDO
 CLOSE(111)
 print *,'read SURFANAL OK'
!
! Read climatological fields for relaxation in analysis
!
 OPEN(UNIT=111,FILE='SURFCLIM_06.dat',FORM='FORMATTED',STATUS='OLD')
 OPEN(UNIT=112,FILE='SURFCLIM_07.dat',FORM='FORMATTED',STATUS='OLD')
 OPEN(UNIT=113,FILE='SURFCLIM_08.dat',FORM='FORMATTED',STATUS='OLD')
 DO I=1,NDIM_FULL
   READ (111,*) PLON(I),PLAT(I),ZTS_06,ZTP_06,ZWS_06,ZWP_06
   READ (112,*) PLON(I),PLAT(I),ZTS_07,ZTP_07,ZWS_07,ZWP_07
   READ (113,*) PLON(I),PLAT(I),ZTS_08,ZTP_08,ZWS_08,ZWP_08
   IF (IDAY <= 15) THEN
     ZFRAC = (15.0 + REAL(IDAY))/30.0
     PWSC(I) = (ZWS_07*ZFRAC + ZWS_06*(1.-ZFRAC))
     PWPC(I) = (ZWP_07*ZFRAC + ZWP_06*(1.-ZFRAC))
     PTSC(I) = (ZTS_07*ZFRAC + ZTS_06*(1.-ZFRAC))
     PTPC(I) = (ZTP_07*ZFRAC + ZTP_06*(1.-ZFRAC))
   ELSE
     ZFRAC = (REAL(IDAY) - 15.0)/30.0
     PWSC(I) = (ZWS_08*ZFRAC + ZWS_07*(1.-ZFRAC))
     PWPC(I) = (ZWP_08*ZFRAC + ZWP_07*(1.-ZFRAC))
     PTSC(I) = (ZTS_08*ZFRAC + ZTS_07*(1.-ZFRAC))
     PTPC(I) = (ZTP_08*ZFRAC + ZTP_07*(1.-ZFRAC))
   ENDIF
 ENDDO
 CLOSE(113)
 CLOSE(112)
 CLOSE(111)
 print *,'read SURFCLIM OK'
!
!   Select NATURE indices in global arrays to produce 2m analysis increments  
!
 ALLOCATE (ZT2INC(NDIM_FULL))
 ALLOCATE (ZH2INC(NDIM_FULL))
!
 DO I=1,NDIM_FULL
   ZT2INC(I) = PT2M_O(I) - PTCLS(I)
   ZH2INC(I) = PHU2M_O(I) - PHCLS(I)
 ENDDO
 print *,'Mean T2m increments  ',SUM(ZT2INC)/SIZE(ZT2INC)
 print *,'Mean HU2m increments ',SUM(ZH2INC)/SIZE(ZH2INC)
!
! Interface (define arrays and perform unit conversions)
!
 PARG(:)     = PARG(:)*100.0
 PSAB(:)     = PSAB(:)*100.0
 ZWS(:)      = PWS(:)*RD1*GCONV    ! conversion of m3/m3 -> mm
 ZWP(:)      = PWP(:)*PD2(:)*GCONV
 ZTL(:)      = PTL(:)*PD2(:)*GCONV
 ZTCLS(:)    = PTCLS(:)
 ZHCLS(:)    = PHCLS(:)
 ZUCLS(:)    = PUCLS(:)
 ZVCLS(:)    = PVCLS(:)
 PSSTC(:)    = 300.0
 PWPINC1(:)  = 0.0
 PWPINC2(:)  = 0.0
 PWPINC3(:)  = 0.0
 PT2MBIAS(:) = 0.0
 PH2MBIAS(:) = 0.0
 PATMNEB(:)  = PATMNEB(:)*21600.0
 PALBF(:)    = 0.2
 PEMISF(:)   = 0.97
 PZ0F(:)     = 0.01*RG
 PZ0H(:)     = 0.001*RG
 PSNC(:)     = -999.0
! 
 DO I=1,NDIM_FULL
   PGELAT(I)   = PLAT(I) !*RPI/180.0 -- only valid with tsl2
   PGELAM(I)   = PLON(I) !*RPI/180.0 -- only valid with tsl2
   PGEMU(I)    = SIN(PLAT(I)*RPI/180.)
 ENDDO
!
 DO I=1,NDIM_FULL
     ZEVAP(I)   = -5.0 !PEVAP(I)/RLV*86400.0
     ZEVAPTR(I) = -3.0 !PEVAPTR(I)/RLV*86400.0
 ENDDO
!
 IDAT = IYEAR*10000. + IMONTH*100. + IDAY
!
!  Call CANARI soil analysis 
!
 CALL OI_CACSTS(NDIM_FULL,ZT2INC,ZH2INC,                 &
& IDAT,NSSSSS,                                           &
& PTP,ZWP,ZTL,PSNS,PTS,ZWS,                              &
& ZTCLS,ZHCLS,ZUCLS,ZVCLS,PSSTC,PWPINC1,PWPINC2,PWPINC3, &
& PT2MBIAS,PH2MBIAS,                                     &
& PRRCL,PRRSL,PRRCN,PRRSN,PATMNEB,ZEVAP,ZEVAPTR,         &
& PITM,PVEG,PALBF,PEMISF,PZ0F,                           &
& PIVEG,PARG,PD2,PSAB,PLAI,PRSMIN,PZ0H,                  &
& PTSC,PTPC,PWSC,PWPC,PSNC,                              &
& PGELAT,PGELAM,PGEMU)
!
 PWS(:) = ZWS(:)/(RD1*GCONV)
 PWP(:) = ZWP(:)/(PD2(:)*GCONV)
 PTL(:) = PTL(:)/(PD2(:)*GCONV)
!
!   Write analysis in LFI file PREP
!
!   over sea - SST climatological relaxation 
!   one should write the SEA-ICE parameters albedo, emissivity, roughness in this file
!
 CFILEOUT_LFI='PREP'
 CALL INIT_IO_SURF_n(YPROGRAM,'FULL  ','SURF  ','WRITE')
!
 YVAR='WG1'
 YPREFIX='X_Y_WG1 (m3/m3)                                   '
 CALL WRITE_SURF(YPROGRAM,YVAR,PWS,IRESP,HCOMMENT=YPREFIX)
 YVAR='WG2'
 YPREFIX='X_Y_WG2 (m3/m3)                                   '
 CALL WRITE_SURF(YPROGRAM,YVAR,PWP,IRESP,HCOMMENT=YPREFIX)
 YVAR='WGI2'
 YPREFIX='X_Y_WGI2 (m3/m3)                                  '
 CALL WRITE_SURF(YPROGRAM,YVAR,PTL,IRESP,HCOMMENT=YPREFIX)
 YVAR='TG1'
 YPREFIX='X_Y_TG1 (m3/m3)                                   '
 CALL WRITE_SURF(YPROGRAM,YVAR,PTS,IRESP,HCOMMENT=YPREFIX)
 YVAR='TG2'
 YPREFIX='X_Y_TG2 (m3/m3)                                   '
 CALL WRITE_SURF(YPROGRAM,YVAR,PTP,IRESP,HCOMMENT=YPREFIX)

 CALL END_IO_SURF_n(YPROGRAM)
 CALL IO_BUFF_CLEAN_n
!
!   Deallocate arrays
!
 DEALLOCATE(PWS)
 DEALLOCATE(PWP)
 DEALLOCATE(PTS)
 DEALLOCATE(PTP)
 DEALLOCATE(PTL)
 DEALLOCATE(PSNS)
 DEALLOCATE(PLAI)
 DEALLOCATE(PVEG)
 DEALLOCATE(PRSMIN)
 DEALLOCATE(PD2)
 DEALLOCATE(PSAB)
 DEALLOCATE(PARG)
 DEALLOCATE(PLAT)
 DEALLOCATE(PLON)
 DEALLOCATE(PTCLS)
 DEALLOCATE(PHCLS)
 DEALLOCATE(PUCLS)
 DEALLOCATE(PVCLS)
 DEALLOCATE(PEVAP)
 DEALLOCATE(PEVAPTR)
 DEALLOCATE(PT2M_O)
 DEALLOCATE(PHU2M_O)
 DEALLOCATE(ZT2INC)
 DEALLOCATE(ZH2INC)
 DEALLOCATE(ZWS)
 DEALLOCATE(ZWP)
 DEALLOCATE(ZTL)
 DEALLOCATE(ZTCLS)
 DEALLOCATE(ZHCLS)
 DEALLOCATE(ZUCLS)
 DEALLOCATE(ZVCLS)
 DEALLOCATE(PSSTC)
 DEALLOCATE(PWPINC1)
 DEALLOCATE(PWPINC2)
 DEALLOCATE(PWPINC3)
 DEALLOCATE(PT2MBIAS)
 DEALLOCATE(PH2MBIAS)
 DEALLOCATE(PRRCN)
 DEALLOCATE(PRRCL)
 DEALLOCATE(PRRSN)
 DEALLOCATE(PRRSL)
 DEALLOCATE(PATMNEB)
 DEALLOCATE(PITM)
 DEALLOCATE(PALBF)
 DEALLOCATE(PEMISF)
 DEALLOCATE(PZ0F)
 DEALLOCATE(PIVEG)
 DEALLOCATE(PZ0H)
 DEALLOCATE(PTSC)
 DEALLOCATE(PTPC)
 DEALLOCATE(PWSC)
 DEALLOCATE(PWPC)
 DEALLOCATE(PSNC)
 DEALLOCATE(ZEVAP)
 DEALLOCATE(ZEVAPTR)
 DEALLOCATE(PGELAT)
 DEALLOCATE(PGELAM)
 DEALLOCATE(PGEMU)
 DEALLOCATE(ZTEMP)
!
 END PROGRAM OI_MAIN
