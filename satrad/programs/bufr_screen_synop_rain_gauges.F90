      PROGRAM BUFR_SCREEN_SYNOP_RAIN_GAUGES        
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
!      USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE
      USE GRIB_API

      IMPLICIT NONE

!
!     PURPOSE.
!     --------
!     Pre-screen and superob input SYNOP rain gauges for direct 4D-Var assimilation.
!
!     METHOD
!     ------
!     This program: 
!
!        * decodes input SYNOP BUFR files (two per 6h time slot), 
!        * applies some screening (rugged terrain, snowfall, strong wind), 
!        * computes a wind-induced error bias correction,
!        * averages onto model Gaussian grid (superobbing),
!        * computes representativity error, 
!        * writes out superobs to new BUFR files (one per 6h time slot).
!
!     Only SYNOP observations whose altitude is within +/-300 meters of model's 
!     orography are kept.
!     Snowfall events are screen out based on minimum 2-metre temperature over 
!     accumulation period.
!
!     Wind-induced error bias correction is applied following Lopez (2012)
!     (see ECMWF Tech. Memo. 661).
!
!     Representativity error is defined according to Lopez et al. (2011)
!     (see ECMWF Tech. Memo. 647).
!
!     Multiple accumulation lengths can be handled, but longer accumulations 
!     overlapping with shorter ones are discarded.
!
!     EXTERNALS.
!     ----------
!
!     CALL BUS012
!     CALL BUSEL
!     CALL BUFREX
!     CALL BUFREN
!
!     ORIGINAL
!     --------   
!  
!     AUTHOR:   P. Lopez, ECMWF, October 2010.
!
!     MODS
!     ----     
!       
!     P. Lopez, ECMWF, May 2011 : Added representativity error to BUFR output.
!     P. Lopez, ECMWF, Jul 2011 : Added wind-induced bias estimation.
!     P. Lopez, ECMWF, Jan 2012 : Accumulation over any time length (multiple of 6 hours).
!                                 Revision of representativity error (single point variance).
!     P. Lopez, ECMWF, Feb 2012 : Use of actual rain intensity estimate in wind-induced error BC.
!     P. Lopez, ECMWF, Apr 2012 : Handling of multiple accumulation lengths.
!
!================================================================================================

      INTEGER (KIND=JPIM) :: IUNIT, IUNIT2, I_MESSAGE, I_SUBSET, IEL, IK
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLENG, NPT
! Maximum number of WMO SYNOP stations 
      INTEGER (KIND=JPIM), PARAMETER :: NPTX = 100000
! Maximum number of rain gauges per model grid box
      INTEGER (KIND=JPIM) :: NRGMAX
! Minimum and maximum number of sub-boxes per model grid box in latitude or longitude direction
      INTEGER (KIND=JPIM), PARAMETER :: NSBOXMIN = 7, NSBOXMAX = 20
! Maximum number of sub-boxes per model grid box (2D)
      INTEGER (KIND=JPIM), PARAMETER :: NSBOXMAX2 = NSBOXMAX**2
! Maximum number of accumulation lengths
      INTEGER (KIND=JPIM), PARAMETER :: NACCL = 3

      INTEGER (KIND=JPIM)              :: IDGL, ILENP, IFILE, ISLOT, JCOUNT
      INTEGER (KIND=JPIM) ,ALLOCATABLE :: ILOEN(:), ILAT_PTR(:)
      INTEGER (KIND=JPIM)              :: I_GRID_PTR, JLON, JLAT, &
      	                                & KLEN_ONE_FIELD, NPTGG, KP
      INTEGER(KIND=JPIM)               :: IGRIB, IGRBCODE

      REAL (KIND=JPRB) ,ALLOCATABLE  :: ZALAT(:), ZARESOL(:), Z1DX(:)
      REAL (KIND=JPRB) ,ALLOCATABLE  :: ZLATLON(:,:), ZDLAT(:) 
      REAL (KIND=JPRB)               :: ZPI, ZPI180, ZPIS2, ZRDTODG, ZZLON, ZCONV
      REAL (KIND=JPRB)               :: ZMISSING, ZLON, ZG, ZREARTH
      REAL (KIND=JPRB)               :: ZB, ZC, ZHEMIS, ZSIG0, ZDIST, ZFACT
      REAL (KIND=JPRB)               :: ZWSRG, ZHRG, ZA1, ZA2, Z0, ZRRMEAN, ZRRINT
      REAL (KIND=JPRB)               :: RSH1, RSH2
      REAL (KIND=JPRB)               :: Z1, Z2, Z3, Z4, ZLONI, ZLATI, ZLONJ, ZLATJ
      REAL (KIND=JPRB)               :: ZDISTX_MIN, ZDISTY_MIN, ZDXSBOX, ZDYSBOX

      REAL (KIND=JPRB), DIMENSION(2,NACCL) :: RSIG0, RDSIG
      REAL (KIND=JPRB), DIMENSION(2,NACCL) :: RB0, RDB, RDMB, RMB
      REAL (KIND=JPRB), DIMENSION(2,NACCL) :: RC0, RDC, RDMC, RMC
      REAL (KIND=JPRB), DIMENSION(3)       :: RA11, RA12, RA21, RA22
      REAL (KIND=JPRB), DIMENSION(NACCL)   :: RALPHAI, RBETAI

      REAL (KIND=JPRB), ALLOCATABLE  :: ZRAIN6(:), ZHOUR6(:), ZRAINOUT(:), ZRAINOUT_UNC(:), ZOROG(:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZRAIN12(:), ZHOUR12(:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZLATIN(:), ZLONIN(:), ZRAININ(:), ZALTIN(:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZT2M(:), ZWS10M(:), ZWDBSIN(:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZLATIN_TMP(:,:), ZLONIN_TMP(:,:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZRAININ_TMP(:,:), ZALTIN_TMP(:,:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZT2M_TMP(:,:), ZWS10M_TMP(:,:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZLATX(:), ZLONX(:), ZALTX(:), ZRAINOBS(:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZRPERR(:), ZRAINUNC(:)
      REAL (KIND=JPRB), ALLOCATABLE  :: ZCORREL(:,:), ZDELTA(:)

      INTEGER(KIND=JPIM) :: NRGOBS, NFILES, NSLOTS, NRGOUT, NDAYS_OF_MONTH(12), IACCL, NSMAX
      INTEGER(KIND=JPIM) :: IREG, IOBS, IIOBS, JOBS, JJOBS, IBOX, JBOX, IX, IY, JX, JY, II0
      INTEGER(KIND=JPIM) :: NSBOX, NXSBOX, NYSBOX, KDOY, II_BEG, II_LOC
      INTEGER(KIND=JPIM) :: I, II, J, JJ, INEW, IPT, JPT, IT2M, IALT, ILON, ILAT, IW10M
      INTEGER(KIND=JPIM) :: ISTTYP, IRR6, IRR12, IRR24, IWMOBK, IWMOSN, IRGTYP, idum
      INTEGER(KIND=JPIM) :: IYEAR, IMONTH, IDAY, IHOUR, IMINUT
      INTEGER(KIND=JPIM) :: NSUBS, NPACK, KERR, ILEN, IMESSAGE
      INTEGER(KIND=JPIM) :: IACCMIN, KDATE0, KDATE1, KDATE2, KDATEC, KDATE_NEW, NHOURS, ITIME
      INTEGER(KIND=JPIM) :: KDATEOLD, KDATELIM
      INTEGER(KIND=JPIM) :: KDATEMIN(NACCL), KACCL(NACCL)

      INTEGER(KIND=JPIM), ALLOCATABLE :: KYEAR(:), KMONTH(:), KDAY(:), KHOUR(:), KDATE(:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: KYEARO(:), KMONTHO(:), KDAYO(:), KHOURO(:), KDATEO(:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: KYEAR_TMP(:,:), KMONTH_TMP(:,:), KDAY_TMP(:,:), KHOUR_TMP(:,:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: NPTOK(:), NOBSOK(:), IRGMAP(:,:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: IWMOID(:), IWMOIN(:), IWMOOUT(:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: IWMOIN_TMP(:,:), IACCLEN_TMP(:,:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: IACCLEN(:), IOBSACCL(:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: KDATE_SLOT_START(:), KDATE_SLOT_END(:), KDSLOT1(:), KDSLOT2(:)

      LOGICAL LLFOUND, LLSHIELD, LLGUESSH, LLFIRST_SLOT, LLDATE_OK
      LOGICAL, ALLOCATABLE :: LUSED(:)

      CHARACTER :: CFILENAME*120, CFILEOUT*80, CDTYPRG*7, cfiledum*80

! Sigma-parameters in representativity error parametrization (Mid-lat. and tropics)
! ---------------------------------------------------------------------------------
! Revised formulation independent of model resolution (single point variance).
! Values for 6, 12 and 24h accumulations (extratropics and tropics).
      DATA RSIG0 / 0.220_JPRB,  0.310_JPRB, &   !  6h accum.
                 & 0.200_JPRB,  0.290_JPRB, &   ! 12h accum.
                 & 0.170_JPRB,  0.250_JPRB/     ! 24h accum.

      DATA RDSIG / 0.060_JPRB,  0.000_JPRB, &   !  6h accum.
                 & 0.055_JPRB,  0.000_JPRB, &   ! 12h accum.
                 & 0.050_JPRB,  0.000_JPRB/     ! 24h accum.

! Spatial correlation function parameters.
! ----------------------------------------
! B-parameters in spatial correlation parametrization (Mid-lat. and tropics)
      DATA RB0   / -0.056_JPRB, -0.164_JPRB, &   !  6h accum.
                 & -0.067_JPRB, -0.173_JPRB, &   ! 12h accum.
                 & -0.081_JPRB, -0.171_JPRB /    ! 24h accum.

      DATA RDB   / -0.036_JPRB,  0.000_JPRB, &   !  6h accum.
                 & -0.049_JPRB,  0.000_JPRB, &   ! 12h accum.
                 & -0.066_JPRB,  0.000_JPRB /    ! 24h accum.

      DATA RMB   /  4.803_JPRB,  4.803_JPRB, &   !  6h accum.
                 &  4.729_JPRB,  4.729_JPRB, &   ! 12h accum.
                 &  4.771_JPRB,  4.771_JPRB /    ! 24h accum.

      DATA RDMB  /  2.481_JPRB,  2.481_JPRB, &   !  6h accum.
                 &  2.526_JPRB,  2.526_JPRB, &   ! 12h accum. 
                 &  2.508_JPRB,  2.508_JPRB /    ! 24h accum. 
 
! C-parameters in spatial correlation parametrization (Mid-lat. and tropics)
      DATA RC0   / 0.672_JPRB,  0.623_JPRB, &   !  6h accum.
                 & 0.634_JPRB,  0.599_JPRB, &   ! 12h accum.
                 & 0.602_JPRB,  0.596_JPRB /    ! 24h accum.

      DATA RDC   / -0.078_JPRB,  0.000_JPRB, &   !  6h accum.
                 & -0.094_JPRB,  0.000_JPRB, &   ! 12h accum.
                 & -0.110_JPRB,  0.000_JPRB /    ! 24h accum.

      DATA RMC   /  4.711_JPRB,  4.711_JPRB, &   !  6h accum.
                 &  4.578_JPRB,  4.578_JPRB, &   ! 12h accum.
                 &  4.585_JPRB,  4.585_JPRB /    ! 24h accum.

      DATA RDMC  /  2.548_JPRB,  2.548_JPRB, &   !  6h accum.
                 &  2.536_JPRB,  2.536_JPRB, &   ! 12h accum. 
                 &  2.613_JPRB,  2.613_JPRB /    ! 24h accum. 

! Coefficients for fit of wind-induced relative error to rain rate and wind speed
! for three rain gauge types: Mk2 (UK), Hellmann (Germany) and ASTA (Switzerland).
! --------------------------------------------------------------------------------
      DATA RA11  /-0.031_JPRB, -0.030_JPRB, -0.039_JPRB/
      DATA RA12  / 0.547_JPRB,  0.733_JPRB,  0.720_JPRB/
      DATA RA21  /-0.640_JPRB, -0.631_JPRB, -0.618_JPRB/
      DATA RA22  /-0.085_JPRB, -0.091_JPRB, -0.065_JPRB/

! Coefficients for shielding influence on wind-induced error bias.
      DATA RSH1, RSH2 /0.9631_JPRB, 0.7784_JPRB/ 

! Coefficients for estimation of actual precipitation intensity from mean intensity 
! over accumulation period (to be used in wind-induced error bias correction).
! Various accumulation lengths are considered.
! ---------------------------------------------------------------------------------
      DATA RALPHAI / 0.569_JPRB, 0.622_JPRB, 0.566_JPRB /   ! 6, 12 and 24h accum.
      DATA RBETAI  / 0.171_JPRB, 0.378_JPRB, 0.434_JPRB /   ! 6, 12 and 24h accum.

!====================================================================================
      CALL BUFR_ALLOC

! Constants
      ZPI      = 4.0_JPRB * ATAN(1.0_JPRB)
      ZPIS2    = ZPI * 0.5_JPRB
      ZPI180   = ZPI / 180._JPRB
      ZRDTODG  = 180._JPRB / ZPI
      ZMISSING = -999._JPRB
      ZG       = 9.80665_JPRB
      ZREARTH  = 6371229._JPRB

      NDAYS_OF_MONTH = (/31,28,31,30,31,30,31,31,30,31,30,31/)

! List of possible rain gauge accumulation lengths (in hours)
      KACCL(1:NACCL) = (/6, 12, 24/)

! Read from standard input:
!     NFILES : Number of input BUFR files per time slot (2, usually).
!     KDATE0 : Date of beginning of first 6-hour time slot (YYYYMMDDHH).
!     KDATE1 : Date of beginning of 4D-Var window (YYYYMMDDHH).
!     KDATE2 : Date of end of 4D-Var window (YYYYMMDDHH).
!     NHOURS : Length of 4D-Var window (in hours).
!     NSMAX  : Experiment spectral resolution.
      READ(5,*) NFILES, NSLOTS, KDATE0, KDATE1, KDATE2, NHOURS, NSMAX

! Maximum number of rain gauges per model grid box (function of spectral resolution).
      NRGMAX = NINT(10 * 511._JPRB / REAL(NSMAX,JPRB))
      PRINT*,'Maximum number of rain gauges allowed in a model grid box:',NRGMAX

      PRINT*,'Number of input BUFR files per time slot:',NFILES
      PRINT*,'Number of 6h time slots:',NSLOTS
      PRINT*,'Start date of first 6h time slot:',KDATE0
      PRINT*,'Start date of 4D-Var window:',KDATE1
      PRINT*,'End date of 4D-Var window:',KDATE2
      PRINT*,'Length of 4D-Var window:',NHOURS

! Start and end dates of each 6-hour time slot
      ALLOCATE(KDATE_SLOT_START (NSLOTS))
      ALLOCATE(KDATE_SLOT_END   (NSLOTS))
      ALLOCATE(KDSLOT1 (NSLOTS))
      ALLOCATE(KDSLOT2 (NSLOTS))
      DO ISLOT = 1, NSLOTS
        KDSLOT1 (ISLOT) = 6 * (ISLOT-1)
        KDSLOT2 (ISLOT) = 6 * ISLOT
      ENDDO
      CALL DATEINCR (KDATE0, KDSLOT1, NSLOTS, KDATE_SLOT_START)
      CALL DATEINCR (KDATE0, KDSLOT2, NSLOTS, KDATE_SLOT_END)
      PRINT*,'KDATE_SLOT_START=',KDATE_SLOT_START
      PRINT*,'KDATE_SLOT_END  =',KDATE_SLOT_END

! Dates for testing validity of accumulation periods w.r.t. 4D-Var window.
      CALL DATEINCR (KDATE1, KACCL, NACCL, KDATEMIN)

!----------------------------
! Read input SYNOP BUFR files
! ---------------------------

      ALLOCATE(ZRAININ_TMP (NPTX,NSLOTS))
      ALLOCATE(ZLONIN_TMP  (NPTX,NSLOTS))
      ALLOCATE(ZLATIN_TMP  (NPTX,NSLOTS))
      ALLOCATE(ZALTIN_TMP  (NPTX,NSLOTS))
      ALLOCATE(ZWS10M_TMP  (NPTX,NSLOTS))
      ALLOCATE(IWMOIN_TMP  (NPTX,NSLOTS))
      ALLOCATE(ZT2M_TMP    (NPTX,NSLOTS))
      ALLOCATE(KYEAR_TMP   (NPTX,NSLOTS))
      ALLOCATE(KMONTH_TMP  (NPTX,NSLOTS))
      ALLOCATE(KDAY_TMP    (NPTX,NSLOTS))
      ALLOCATE(KHOUR_TMP   (NPTX,NSLOTS))
      ALLOCATE(IACCLEN_TMP (NPTX,NSLOTS))
      ALLOCATE(ZRAIN6      (NPTX))
      ALLOCATE(ZHOUR6      (NPTX))
      ALLOCATE(ZRAIN12     (NPTX))
      ALLOCATE(ZHOUR12     (NPTX))

! Initializations
      ZRAININ_TMP (:,:) = ZMISSING
      ZWS10M_TMP  (:,:) = ZMISSING
      ZLONIN_TMP  (:,:) = ZMISSING
      ZLATIN_TMP  (:,:) = ZMISSING
      ZALTIN_TMP  (:,:) = ZMISSING
      ZT2M_TMP    (:,:) = ZMISSING
      IWMOIN_TMP  (:,:) = -1
      IACCLEN_TMP (:,:) = 9999

      LLFIRST_SLOT = .TRUE.

      ZRAIN6(:) = ZMISSING
      ZHOUR6(:) = ZMISSING
      ZRAIN12(:) = ZMISSING
      ZHOUR12(:) = ZMISSING

! Loop over 6h time slots
      LOOP_ISLOT: DO ISLOT = 1, NSLOTS

        IF (KDATE_SLOT_END(ISLOT) >= KDATEMIN(1)) THEN
          ! Useful rain gauge accumulations possibly present in current 6h time slot file. 

! Loop over two files for each time slots (t and t-6h)
          LOOP_IFILE: DO IFILE = 1, NFILES
    
            CFILENAME='synop_bufr _ ' 
            WRITE(CFILENAME(11:11),'(I1)') ISLOT
            WRITE(CFILENAME(13:13),'(I1)') IFILE
            PRINT*,'Reading ',CFILENAME
    
            IRET=0
!* open file containing original bufr data.
            CALL PBOPEN (IUNIT,CFILENAME,'R',IRET)
    
            IF(IRET == -1) STOP 'OPEN FAILED'
            IF(IRET == -2) STOP 'Invalid file name'
            IF(IRET == -3) STOP 'Invalid open mode specified'
            
            I_MESSAGE = 0
            IRET      = 0
                  
            DO WHILE (IRET /= -1) 
              KBUFL = 0
              CALL PBBUFR (IUNIT, KBUFF, JBYTE, KBUFL, IRET) 
     
              IF (IRET == 0) THEN
    
!* expand bufr message
                JERR = 0
                CALL BUS012 (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, JERR)
    
                I_MESSAGE = I_MESSAGE + 1
                 
                IF (JERR == 0) THEN
                      
                  IF (KSUP(6) > 1) THEN
                    IEL = KVALS / KSUP(6)
                  ELSE
                    IEL = KELEM
                  ENDIF
    
                  CALL BUFREX (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                             & IEL, CNAMES, CUNITS, KVALS, VALUES, CVALS, IERR)
                  IF (IERR /= 0) CALL EXIT(2)
             
    
                  CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)
                  IF (JERR /= 0) CALL EXIT (2)
    
                  DO IK = 1, KSUP (6)
    
                     IT2M=-1
                     IW10M=-1
                     IRR6=-1
                     IRR12=-1
                     IRR24=-1
                     
                     DO I=1,KTDEXL
                       IF (KTDEXP(I) == 01001) THEN
                         IWMOBK=I
                       ELSEIF (KTDEXP(I) == 01002) THEN
                         IWMOSN=I
                       ELSEIF (KTDEXP(I) == 02001) THEN
                         ISTTYP=I
                       ELSEIF (KTDEXP(I) == 12004) THEN
                         IT2M=I
                       ELSEIF (KTDEXP(I) == 04001) THEN
                         IYEAR=I
                       ELSEIF (KTDEXP(I) == 04002) THEN
                         IMONTH=I
                       ELSEIF (KTDEXP(I) == 04003) THEN
                         IDAY=I
                       ELSEIF (KTDEXP(I) == 04004) THEN
                         IHOUR=I
                       ELSEIF (KTDEXP(I) == 04005) THEN
                         IMINUT=I
                       ELSEIF (KTDEXP(I) == 05001) THEN
                         ILAT=I
                       ELSEIF (KTDEXP(I) == 06001) THEN
                         ILON=I
                       ELSEIF (KTDEXP(I) == 07001) THEN
                         IALT=I
                       ELSEIF (KTDEXP(I) == 13021) THEN
                         IRR6=I
                       ELSEIF (KTDEXP(I) == 13022) THEN
                         IRR12=I
                       ELSEIF (KTDEXP(I) == 13023) THEN
                         IRR24=I
                       ELSEIF (KTDEXP(I) == 11012) THEN
                         IW10M=I
                       ENDIF
                    ENDDO
    
                    ! Index IPT is WMO station ID
                    IPT = INT(VALUES (IWMOBK)* 1000 + VALUES (IWMOSN))
    
                    ! Current obs date
                    KDATEC = VALUES(IYEAR)*1000000 + VALUES(IMONTH)*10000 + VALUES(IDAY)*100 &
                         & + MOD(NINT((VALUES(IHOUR)*60._JPRB + VALUES(IMINUT))/60._JPRB),24)

                    ! Pre-screening of SYNOP data (altitude, 2m temperature and 10m wind OK 
                    ! and at least one type of rain gauge accumulation available).
                    IF (IT2M /= -1 .AND. IALT /= -1 .AND. IW10M /= -1 .AND. &
                     &  (IRR6 /= -1 .OR. IRR12 /= -1 .OR. IRR24 /= -1) .AND. &
                     ! Only retain observations valid at 00, 06, 12 or 18Z.
                     &  ( MOD(NINT(VALUES(IHOUR)),6) == 0 .OR. &
                     ! Special case of India (03, 09, 15Z)
                     &   (MOD(NINT(VALUES(IHOUR)),6) == 3 .AND. ANY(VALUES(IWMOBK) == (/42,43/))) .OR. &
                     ! Special case of Australia (01, 04, 05, 07, 10, 11, 13, 16, 17, 19, 22 or 23Z)
                     &   (ANY(MOD(NINT(VALUES(IHOUR)),6) == (/1,4,5/)) .AND. ANY(VALUES(IWMOBK) == (/94,95/))) ) &
                     & ) THEN

                      IF (VALUES(IALT)  >= -500._JPRB .AND. VALUES(IALT)  <= 9000.0_JPRB .AND. &
                       &  VALUES(IT2M)  >=  175._JPRB .AND. VALUES(IT2M)  <= 340.0_JPRB  .AND. &
                       &  VALUES(IW10M) >=  0.0_JPRB  .AND. VALUES(IW10M) <= 20.0_JPRB) THEN

                        IF (IFILE == 1) THEN
    
                          IF (IRR6 /= -1) THEN
                          ! 6h precip is present in t-6h file (to be subtracted from 12h accumulation
                          ! in order to retrieve 6h rainfall info over some regions, e.g. Europe).
                            IF (VALUES(IRR6) < 300._JPRB .AND. VALUES(IRR6) >= 0.0_JPRB) THEN
                              ZRAIN6 (IPT) = VALUES (IRR6)
                              ZHOUR6 (IPT) = VALUES (IHOUR)
                            ENDIF

                          ELSEIF (IRR12 /= -1) THEN
                          ! 12h precip is present in t-6h file (to be subtracted from 24h accumulation
                          ! in order to retrieve 6h rainfall info over some regions, e.g. Australia).
                            IF (VALUES(IRR12) < 300._JPRB .AND. VALUES(IRR12) >= 0.0_JPRB) THEN
                              ZRAIN12 (IPT) = VALUES (IRR12)
                              ZHOUR12 (IPT) = VALUES (IHOUR)
                            ENDIF
                          ENDIF
    
                        ELSEIF (IFILE == 2) THEN
  
                          ! Except for first valid time slot, reject data at exact beginning of time slot 
                          ! since these have already been extracted from previous time slot.
                          ! Also make sure that data date does not exceed the end of the 4D-Var window. 
                          LLDATE_OK = ((KDATEC > KDATE_SLOT_START(ISLOT) .OR. LLFIRST_SLOT) .AND. &
                                    &   KDATEC <= KDATE2)
  
                          LLFOUND = .FALSE.

                          IF (IRR6 /= -1) THEN
                             ! 6h precip is present.
                            IF (VALUES(IRR6) < 300._JPRB .AND. VALUES(IRR6) >= 0.0_JPRB .AND. &
                              & KDATEC >= KDATEMIN(1) .AND. LLDATE_OK) THEN
                              ZRAININ_TMP (IPT,ISLOT) = VALUES (IRR6)
                              IACCLEN_TMP (IPT,ISLOT) = 6
                              LLFOUND = .TRUE.
                           ENDIF

                          ELSEIF (IRR12 /= -1 .AND. IRR6 == -1) THEN
                            ! 12h precip is present, but not 6h precip.
                            IF (VALUES(IRR12) < 300._JPRB .AND. VALUES(IRR12) >= 0.0_JPRB) THEN
                              IF (ZRAIN6(IPT) /= ZMISSING .AND. VALUES(IRR12) >= ZRAIN6(IPT) .AND. &
                                & MOD(INT(VALUES(IHOUR)-ZHOUR6(IPT)),6) == 0 .AND. &
                                & KDATEC >= KDATEMIN(1) .AND. LLDATE_OK) THEN
                                ! 6h precip is available from previous time slot --> RR6 = RR12 - RR6_prev.
                                ZRAININ_TMP (IPT,ISLOT) = VALUES (IRR12) - ZRAIN6(IPT) 
                                IACCLEN_TMP (IPT,ISLOT) = 6
                                LLFOUND = .TRUE.
                                ZRAIN6 (IPT) = ZMISSING
                                ZHOUR6 (IPT) = ZMISSING
                              ELSEIF (ZRAIN6(IPT) == ZMISSING .AND. &
                                    & KDATEC >= KDATEMIN(2) .AND. LLDATE_OK) THEN
                                ! 6h precip not available from previous time slot --> 12h accumulation
                                ZRAININ_TMP (IPT,ISLOT) = VALUES (IRR12)
                                IACCLEN_TMP (IPT,ISLOT) = 12
                                LLFOUND = .TRUE.
                              ENDIF
                            ENDIF

                          ELSEIF (IRR24 /= -1 .AND. IRR6 == -1 .AND. IRR12 == -1) THEN
                            ! 24h precip is present, but neither 12h nor 6h precip.
                            IF (VALUES(IRR24) < 300._JPRB .AND. VALUES(IRR24) >= 0.0_JPRB) THEN
                              IF (ZRAIN12(IPT) /= ZMISSING .AND. VALUES(IRR24) >= ZRAIN12(IPT) .AND. &
                                & MOD(INT(VALUES(IHOUR)-ZHOUR12(IPT)),12) == 0 .AND. &
                                & KDATEC >= KDATEMIN(2) .AND. LLDATE_OK) THEN
                                ! 12h precip is available from previous time slot --> RR12 = RR24 - RR12_prev.
                                ZRAININ_TMP (IPT,ISLOT) = VALUES (IRR24) - ZRAIN12(IPT) 
                                IACCLEN_TMP (IPT,ISLOT) = 12
                                LLFOUND = .TRUE.
                                ZRAIN12 (IPT) = ZMISSING
                                ZHOUR12 (IPT) = ZMISSING
                              ELSEIF (ZRAIN12(IPT) == ZMISSING .AND. &
                                    & KDATEC >= KDATEMIN(3) .AND. LLDATE_OK) THEN
                                ZRAININ_TMP (IPT,ISLOT) = VALUES (IRR24)
                                IACCLEN_TMP (IPT,ISLOT) = 24
                                LLFOUND = .TRUE.
                              ENDIF
                            ENDIF
                          ENDIF

                          IF (LLFOUND) THEN
                            ! Save ancillary data.
                            IWMOIN_TMP (IPT,ISLOT) = IPT
                            ZLATIN_TMP (IPT,ISLOT) = BUFR_ROUND(VALUES (ILAT))
                            ZLONIN_TMP (IPT,ISLOT) = BUFR_ROUND(VALUES (ILON)) 
                            ZALTIN_TMP (IPT,ISLOT) = VALUES (IALT) 
                            ZT2M_TMP   (IPT,ISLOT) = VALUES (IT2M)
                            ZWS10M_TMP (IPT,ISLOT) = VALUES (IW10M) 
                            KYEAR_TMP  (IPT,ISLOT) = VALUES (IYEAR)
                            KMONTH_TMP (IPT,ISLOT) = VALUES (IMONTH)
                            KDAY_TMP   (IPT,ISLOT) = VALUES (IDAY)
                            ! Compute round hour from actual hour and minutes
                            KHOUR_TMP  (IPT,ISLOT) = MOD(NINT((VALUES(IHOUR)*60._JPRB &
                                                 & + VALUES(IMINUT))/60._JPRB),24)
                          ENDIF

                        ENDIF

                      ENDIF

                    ENDIF

                  ! Loop over subsets (only 1 for SYNOP data).
                  ENDDO
    
                ELSE
                  WRITE (*,*) 'Error in BUS012: ', JERR
                  WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
                ENDIF
              ENDIF
            ENDDO
    
            CALL PBCLOSE(IUNIT,IRET)

          ENDDO LOOP_IFILE

          LLFIRST_SLOT = .FALSE.
    
        ELSE
          ! No useful rain gauge accumulations in current 6h time slot file. 
          PRINT*,'Skipping time slot number ',islot
        ENDIF

      ENDDO LOOP_ISLOT

      DEALLOCATE(ZRAIN6, ZHOUR6, ZRAIN12, ZHOUR12)
      DEALLOCATE(KDSLOT1, KDSLOT2)

      DO I = 1, NHOURS
        CALL DATEINCR (KDATE1, I, 1, IDUM)
        II=0
        DO J = 1, NSLOTS
          DO JJ = 1, NPTX
            IF ( (KYEAR_TMP(JJ,J)*1000000 + KMONTH_TMP(JJ,J)*10000 + KDAY_TMP(JJ,J)*100 + KHOUR_TMP(JJ,J)) &
               &  == IDUM .AND. ZRAININ_TMP(JJ,J) >= 0.0_JPRB ) II=II+1
          ENDDO
        ENDDO
        PRINT*,'DATE ',IDUM,'  N=',II
      ENDDO

      NPT = MAXVAL(IWMOIN_TMP)

! First check on number of observations
      IF (NPT > 0) THEN

! Re-order input rain gauge data after rejection of overlapping accumulations.
        ALLOCATE(ZRAININ (NPT))
        ALLOCATE(ZLONIN  (NPT))
        ALLOCATE(ZLATIN  (NPT))
        ALLOCATE(ZALTIN  (NPT))
        ALLOCATE(ZWS10M  (NPT))
        ALLOCATE(IWMOIN  (NPT))
        ALLOCATE(ZT2M    (NPT))
        ALLOCATE(KYEAR   (NPT))
        ALLOCATE(KMONTH  (NPT))
        ALLOCATE(KDAY    (NPT))
        ALLOCATE(KHOUR   (NPT))
        ALLOCATE(KDATE   (NPT))
        ALLOCATE(IACCLEN (NPT))

        JPT = 0
        DO IPT = 1, NPT
          KDATEOLD = KDATE1
          DO ISLOT = 1, NSLOTS
            ! Current obs date.
            KDATEC = KYEAR_TMP(IPT,ISLOT)*1000000 + KMONTH_TMP(IPT,ISLOT)*10000 &
                 & + KDAY_TMP(IPT,ISLOT)*100 + KHOUR_TMP(IPT,ISLOT)

            IF (ZRAININ_TMP(IPT,ISLOT) >= 0.0_JPRB) THEN
              ! Limit date to detect overlapping of accumulations in time.
              CALL DATEINCR (KDATEOLD, IACCLEN_TMP(IPT,ISLOT), 1, KDATELIM)
              IF (KDATEC >= KDATELIM) THEN
                JPT = JPT + 1
                IWMOIN  (JPT) = IWMOIN_TMP  (IPT,ISLOT)
                ZLATIN  (JPT) = ZLATIN_TMP  (IPT,ISLOT)
                ZLONIN  (JPT) = ZLONIN_TMP  (IPT,ISLOT)
                ZALTIN  (JPT) = ZALTIN_TMP  (IPT,ISLOT)
                ZT2M    (JPT) = ZT2M_TMP    (IPT,ISLOT)
                ZWS10M  (JPT) = ZWS10M_TMP  (IPT,ISLOT)
                KYEAR   (JPT) = KYEAR_TMP   (IPT,ISLOT)
                KMONTH  (JPT) = KMONTH_TMP  (IPT,ISLOT)
                KDAY    (JPT) = KDAY_TMP    (IPT,ISLOT)
                KHOUR   (JPT) = KHOUR_TMP   (IPT,ISLOT)
                ZRAININ (JPT) = ZRAININ_TMP (IPT,ISLOT)
                IACCLEN (JPT) = IACCLEN_TMP (IPT,ISLOT)
                KDATE   (JPT) = KDATEC
                ! Store date for overlapping check.
                KDATEOLD = KDATEC
              ENDIF
            ENDIF
          ENDDO
        ENDDO

        NRGOBS=JPT
        PRINT*,'Total number of selected rain gauge observations=',NRGOBS

! Second check on number of observations.
        IF (NRGOBS > 0) THEN

        PRINT*,'Min/Max input SYNOP hour :',&
              & MINVAL(KHOUR(1:NRGOBS)),MAXVAL(KHOUR(1:NRGOBS))
        PRINT*,'Min/Max input SYNOP latitude :',&
              & MINVAL(ZLATIN(1:NRGOBS)),MAXVAL(ZLATIN(1:NRGOBS))
        PRINT*,'Min/Max input SYNOP longitude :',&
              & MINVAL(ZLONIN(1:NRGOBS)),MAXVAL(ZLONIN(1:NRGOBS))
        PRINT*,'Min/Max input SYNOP altitude :',&
              & MINVAL(ZALTIN(1:NRGOBS)),MAXVAL(ZALTIN(1:NRGOBS))
        PRINT*,'Min/Max input SYNOP 2m temperature (K) :',&
              & MINVAL(ZT2M(1:NRGOBS)),MAXVAL(ZT2M(1:NRGOBS))
        PRINT*,'Min/Max input SYNOP 10m wind speed (m/s) :',&
              & MINVAL(ZWS10M(1:NRGOBS)),MAXVAL(ZWS10M(1:NRGOBS))
        PRINT*,'Min/Max input SYNOP accumulation length (h) :',&
              & MINVAL(IACCLEN(1:NRGOBS)),MAXVAL(IACCLEN(1:NRGOBS))
        PRINT*,'Min/Max input SYNOP precipitation (mm) :',&
              & MINVAL(ZRAININ(1:NRGOBS)),MAXVAL(ZRAININ(1:NRGOBS))

!-------------------------------------------------------------------
! Compute wind-induced rain gauge error using a simplified 
! version (curve fit) of Nespor and Sevruk (1999; NS99) formulation.
! It is assumed here that rain drop size distribution follows
! Marshall-Palmer (kappa=0 in NS99) and that turbulence is present.
! 
! The relative error k = RR_true / RR_obs is parametrized as:
!
!                    k = 1.0 - a1 * RR_obs^a2
!
!        where a1 = a11 * ws^a12 and a2 = a21 * ws^a22
!
!        in which RR_obs is in mm/h
!             and ws is the wind speed at gauge level (in m/s).
!
! Coefficients a11, a12, a21, and a22 are gauge-type dependent.
! Gauge level wind speed is computed from 10m wind speed, assuming 
! a logarithmic vertical profile.
! ------------------------------------------------------------------

        ALLOCATE(ZWDBSIN(NRGOBS))  ! Wind-induced obs bias
        ZWDBSIN(:)=ZMISSING

        ! Specify typical roughness length around gauge (short grass; in m)
        Z0=0.02_JPRB

        DO I=1,NRGOBS
          IF (ZWS10M(I) > 0.0_JPRB .AND. ZRAININ(I) > 0.0_JPRB) THEN
            SELECT CASE (IACCLEN(I))
              CASE (6)
                IACCL = 1
              CASE (12)
                IACCL = 2
              CASE (24)
                IACCL = 3
            END SELECT
            ! Height of gauge orifice above ground (meters; country-dependent)
            CALL GET_META (IWMOIN(I), ZHRG, CDTYPRG, LLSHIELD, LLGUESSH)
            ! Gauge type (put together types with similar shapes and dimensions) 
            ! Default
            IRGTYP=2
            ! Mk2-like gauge
            IF (ANY(CDTYPRG == (/'13-15-C','40-14-P','32-07-G','20-22-P','40-13-S','20-24-G'/))) THEN
              IRGTYP=1
            ! Hellmann-like gauge
            ELSEIF (ANY(CDTYPRG == (/'20-27-G','32-20-C','31-22-G'/))) THEN
              IRGTYP=2
            ENDIF
            ! Wind speed at level of gauge orifice (m/s)
            ZWSRG = ZWS10M(I) * LOG(ZHRG/Z0) / LOG(10.0_JPRB/Z0)
            ZA1 = RA11(IRGTYP) * ZWSRG**RA12(IRGTYP)
            ZA2 = RA21(IRGTYP) * ZWSRG**RA22(IRGTYP)
            ! Actual rain intensity estimated from mean rain intensity over accumulation period
            ! (all expressed in units mm/h).
            ZRRMEAN = MAX( 0.001_JPRB, ZRAININ(I)/FLOAT(IACCLEN(I)) )
            ZRRINT = 10._JPRB**( RALPHAI(IACCL) * LOG10(ZRRMEAN) + RBETAI(IACCL) )
            ZRRINT = MAX(ZRRINT, ZRRMEAN)
            ! Wind-induced relative error bias (Note: rain is first converted to mm/h).
            ZWDBSIN(I) = 1.0_JPRB - ZA1 * ZRRINT**ZA2
            ! Reduction of wind-induced error when gauge is equipped with shield.
            ZWDBSIN(I) = ZWDBSIN(I) * MAX(1.0_JPRB, (1.0_JPRB-RSH1)/ZPIS2*ATAN(RSH2/ZWS10M(I)) + RSH1)
          ELSE
            ZWDBSIN(I) = 1.0_JPRB
          ENDIF
        ENDDO

        PRINT*,'Min/Max wind-induced relative error (unitless) :',MINVAL(ZWDBSIN),MAXVAL(ZWDBSIN)

!----------------------------------------------------------
! Read template GRIB file to get Gaussian Grid information
! ---------------------------------------------------------
        IFILE=8
        JCOUNT=0
      
        CFILENAME='template_gg.grb'
        PRINT*,'Reading template GRIB file ',CFILENAME
       
        CALL GRIB_OPEN_FILE(IFILE,CFILENAME,'R')
      
! Loop on all the messages in a file.
      
        CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
      
        DO WHILE (IRET /= GRIB_END_OF_FILE)
          JCOUNT=JCOUNT+1
          PRINT*, "===== Message #",JCOUNT
          CALL GRIB_GET(IGRIB,'indicatorOfParameter',IGRBCODE)

          IF (IGRBCODE == 172) THEN
            ! Model land/sea mask
            CALL GRIB_GET(IGRIB,'numberOfPoints',NPTGG)
            CALL GRIB_GET(IGRIB,'PLPresent',KP)
            PRINT*,'KP = ',KP

            IF (KP == 1) THEN
              CALL GRIB_GET_SIZE(IGRIB,'pl',IDGL)
              PRINT*,'There are ", IDGL, " Gaussian latitudes'
              ALLOCATE(ILOEN(0:IDGL+1))
! Get number of points on each Gaussian latitude circle
              CALL GRIB_GET(IGRIB,'pl',ILOEN(1:IDGL))
              ILOEN(0)      = ILOEN(2)
              ILOEN(IDGL+1) = ILOEN(IDGL-1)
!            PRINT*,'ILOEN = ',ILOEN

              ALLOCATE(ILAT_PTR(IDGL))
              ALLOCATE(ZARESOL(0:IDGL+1))
              ALLOCATE(Z1DX(IDGL))
              ALLOCATE(ZDLAT(IDGL-1))
              
              I_GRID_PTR = 1
              DO JJ = 1,IDGL
                ILAT_PTR(JJ) = I_GRID_PTR
                ZARESOL(JJ)   = 360.0D0/ILOEN(JJ)
!--   Note the longitudal wrap around
                I_GRID_PTR   = I_GRID_PTR + ILOEN(JJ)  
              ENDDO
                    
              KLEN_ONE_FIELD = 0
              DO JJ= 1,IDGL
                KLEN_ONE_FIELD = KLEN_ONE_FIELD + ILOEN(JJ)
              ENDDO 
                                
              WRITE(*,*)'IDGL  =',IDGL
              WRITE(*,*)'FIELD LENGTH : ',&
                KLEN_ONE_FIELD,' (AS IN GRIB-FILE)'  
                  
              ALLOCATE(ZALAT(0:IDGL+1))
              ALLOCATE(ZLATLON(2,KLEN_ONE_FIELD))
              ALLOCATE(ZOROG(KLEN_ONE_FIELD))
                  
!*    -- COMPUTE GAUSSIAN LATITUDES --
            
              CALL GAULAT(ZALAT(1:IDGL),IDGL)   
              ZALAT(1:IDGL) = ASIN(ZALAT(1:IDGL)) * ZRDTODG
                 
              ZALAT(0)      =   180._JPRB - ZALAT(1)
              ZALAT(IDGL+1) = -(180._JPRB + ZALAT(IDGL))
            
              DO JLAT = 1,IDGL
                I_GRID_PTR = ILAT_PTR(JLAT)
                DO JLON = 1,ILOEN(JLAT)
                  J = I_GRID_PTR + JLON - 1
                  ZLATLON(1, J) = ZALAT(JLAT)
                  ZLON = (JLON-1)*ZARESOL(JLAT)
                  IF (ZLON > 180.0_JPRB) ZLON = ZLON - 360._JPRB
                  ZLATLON(2, J) = ZLON
                ENDDO
                Z1DX(JLAT) = FLOAT(ILOEN(JLAT))/360._JPRB
              ENDDO

              DO JLAT=1,IDGL-1
                ZDLAT(JLAT)=(ZALAT(JLAT)-ZALAT(JLAT+1))
              ENDDO

              PRINT*,MINVAL(ZLATLON(1,:)),MAXVAL(ZLATLON(1,:))
              PRINT*,MINVAL(ZLATLON(2,:)),MAXVAL(ZLATLON(2,:))

            ELSE
               PRINT*,'There are no PL values in your GRIB message'
            ENDIF

          ELSEIF (IGRBCODE == 129) THEN
            ! Model orography (convert into meters)
            CALL GRIB_GET(IGRIB,'values',ZOROG)
            ZOROG(:)=ZOROG(:)/ZG
          ENDIF

          CALL GRIB_RELEASE(IGRIB)
          CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
      
        ENDDO 
      
        CALL GRIB_CLOSE_FILE(IFILE)

110     CONTINUE

! --------------------------------------------------------------
! Superobbing of SYNOP precipitation data onto Gaussian gridbox.
! --------------------------------------------------------------
        ILENP=NPTGG
        ALLOCATE(ZRAINOUT_UNC(ILENP))
        ALLOCATE(ZRAINOUT(ILENP))
        ALLOCATE(NPTOK   (ILENP))
        ALLOCATE(IWMOOUT (ILENP))
        ALLOCATE(IRGMAP  (ILENP,NRGMAX))

! Output arrays to be BUFR encoded
        ALLOCATE(ZLONX   (NRGOBS))  ! Central longitude of model grid box
        ALLOCATE(ZLATX   (NRGOBS))  ! Central latitude of model grid box
        ALLOCATE(ZALTX   (NRGOBS))  ! Model orography (in meters)
        ALLOCATE(ZRAINOBS(NRGOBS))  ! Average precip value over model grid box (wind bias-corrected)
        ALLOCATE(ZRAINUNC(NRGOBS))  ! Average precip value over model grid box (uncorrected)
        ALLOCATE(ZRPERR  (NRGOBS))  ! Representativity error of average rain gauge precip
        ALLOCATE(NOBSOK  (NRGOBS))  ! Number of valid rain gauges inside model grid box
        ALLOCATE(IWMOID  (NRGOBS))  ! WMO block number of last rain gauge
        ALLOCATE(IOBSACCL(NRGOBS))  ! Rain gauge accumulation length
        ALLOCATE(LUSED   (NRGOBS))  ! Flag for obs already used in averaging procedure
        ALLOCATE(KYEARO  (NRGOBS))
        ALLOCATE(KMONTHO (NRGOBS))
        ALLOCATE(KDAYO   (NRGOBS))
        ALLOCATE(KHOURO  (NRGOBS))
        ALLOCATE(KDATEO  (NRGOBS))

! Local arrays for representativity error computations.
        ALLOCATE(ZCORREL(NSBOXMAX2,NSBOXMAX2))
        ALLOCATE(ZDELTA(NSBOXMAX2))

        II=0
        NOBSOK(:)=0
        IWMOID(:)=0
        LUSED (:)=.FALSE.
        ZRAINOBS(:)=ZMISSING
        ZRAINUNC(:)=ZMISSING
        ZRPERR  (:)=ZMISSING

        ! Compute current day of the year from date of first SYNOP observation available.
        KDOY=0
        DO I = 1, KMONTH(1)-1
          IF (I == 2 .AND. MOD(KYEAR(1),4) == 0) NDAYS_OF_MONTH(2) = NDAYS_OF_MONTH(2) + 1
          KDOY = KDOY + NDAYS_OF_MONTH(I)
        ENDDO    
        KDOY = KDOY + KDAY(1)
        PRINT*,'Current day of the year=',KDOY

! Loop over all possible rain gauge accumulation lengths.
        LOOP_IACCL: DO IACCL = 1, NACCL

          ! First possible obs date given current accumulation length.
          CALL DATEINCR (KDATE1, KACCL(IACCL), 1, KDATEC)

! Loop over possible obs times given current accumulation length.
          LOOP_ITIME: DO ITIME = 1, NHOURS - KACCL(IACCL) + 1

            ZRAINOUT_UNC(:)=0.0_JPRB
            ZRAINOUT(:)=0.0_JPRB
            NPTOK(:)=0
            IWMOOUT(:)=-1
            IRGMAP(:,:)=-1

! Loop over SYNOP obs. 
            DO 300 I = 1, NRGOBS
              ! Check whether obs was already used in averaging procedure and 
              ! whether obs date matches current kdate.
              ! Only retain valid precipitation obs:
              !             * valid rain value,
              !             * suitable accumulation length,
              !             * temperature above +2 deg C (no snowfall),
              !             * and valid wind-induced error bias correction.
              IF (.NOT.LUSED(I) .AND. KDATE(I) == KDATEC &
                & .AND. ZRAININ(I) >= 0.0_JPRB .AND. IACCLEN(I) == KACCL(IACCL) &
                & .AND. ZT2M(I) > 275.16_JPRB  .AND. ZWDBSIN(I) /= ZMISSING) THEN
                ! Determine closest Gaussian latitude (ILAT) that matches latitude of obs point.
                ILAT=-1
                IF (ZLATIN(I) > ZALAT(1)) THEN
                  ILAT = 1
                  GOTO 400
                ENDIF
                DO J=2,IDGL-1
                  IF (((ZLATIN(I)-ZALAT(J)) >= 0.0_JPRB .AND. &
                  &    (ZLATIN(I)-ZALAT(J)) <= 0.5_JPRB*ZDLAT(J-1)) .OR. &
                  &   ((ZLATIN(I)-ZALAT(J)) <  0.0_JPRB .AND. &
                  &    (ZALAT(J)-ZLATIN(I)) <  0.5_JPRB*ZDLAT(J  )) &
                  &  ) THEN
                    ILAT = J
                    GOTO 400
                  ENDIF
                ENDDO
                IF (ZLATIN(I) < ZALAT(IDGL)) ILAT = IDGL
400             CONTINUE
                IF (ILAT >= 1 .AND. ILAT <= IDGL) THEN
                  ZZLON = ZLONIN(I)
                  IF (ZZLON < 0.0_JPRB) ZZLON = 360._JPRB + ZZLON    
                  ILON = NINT(ZZLON*Z1DX(ILAT)) + 1
                  INEW = ILAT_PTR(ILAT) + ILON - 1
                  ! Only retain precipitation obs that are close enough to model in the vertical.
                  IF (ABS(ZOROG(INEW)-ZALTIN(I)) < 300._JPRB) THEN
                    ! Accumulate uncorrected rain obs.
                    ZRAINOUT_UNC(INEW) = ZRAINOUT_UNC(INEW) + ZRAININ(I)
                    ! Accumulate wind bias-corrected rain obs.
                    ZRAINOUT(INEW) = ZRAINOUT(INEW) + ZRAININ(I) * ZWDBSIN(I)
                    ! Accumulate number of obs
                    NPTOK(INEW) = NPTOK(INEW) + 1
                    ! Store WMO block number of latest station.
                    IWMOOUT(INEW) = IWMOIN(I)
                    ! Check that not too many rain gauges inside this model grid box.
                    IF (NPTOK(INEW) > NRGMAX) THEN
                      PRINT*,'Too many rain gauges in this model grid box:',NPTOK(INEW)
                      PRINT*,'--> Increase NRGMAX=',NRGMAX
                      STOP
                    ENDIF
                    ! Assign current rain gauge index to this model grid box.
                    IRGMAP(INEW,NPTOK(INEW)) = I
                    ! Flag obs as used in averaging procedure.
                    LUSED(I) = .TRUE.
                    II0 = I
                  ENDIF
                 ENDIF
              ENDIF
300         CONTINUE       

            ! Fill in output arrays
            II_BEG = II
            II_LOC = 0
            DO I=1,ILENP
              IF (NPTOK(I) > 0 .AND. ZRAINOUT(I) >= 0.0_JPRB) THEN
                II = II + 1
                II_LOC = II_LOC + 1
                ZLATX    (II) = ZLATLON (1,I)
                ZLONX    (II) = ZLATLON (2,I)
                ZALTX    (II) = ZOROG   (I)
                ZRAINOBS (II) = ZRAINOUT(I) / FLOAT(NPTOK(I))
                ZRAINUNC (II) = ZRAINOUT_UNC(I) / FLOAT(NPTOK(I))
                NOBSOK   (II) = NPTOK   (I)
                IWMOID   (II) = IWMOOUT (I)
                IOBSACCL (II) = KACCL   (IACCL)
                KYEARO   (II) = KYEAR   (II0)
                KMONTHO  (II) = KMONTH  (II0)
                KDAYO    (II) = KDAY    (II0)
                KHOURO   (II) = KHOUR   (II0)
                KDATEO   (II) = KDATE   (II0)
              ENDIF
            ENDDO

            PRINT*,'-------------------------------------------------------'
            PRINT*,'Number of SYNOP RG obs :',II_LOC,' for ',KACCL(IACCL),'h accum on ',KDATEC

            IF (II_LOC > 0) THEN

              PRINT*,'Min/Max ZRAINOBS :', MINVAL(ZRAINOBS(II_BEG+1:II_BEG+II_LOC)), MAXVAL(ZRAINOBS(II_BEG+1:II_BEG+II_LOC))
              PRINT*,'Min/Max ZRAINUNC :', MINVAL(ZRAINUNC(II_BEG+1:II_BEG+II_LOC)), MAXVAL(ZRAINUNC(II_BEG+1:II_BEG+II_LOC))
              PRINT*,'Min/Max NOBSOK   :', MINVAL(NOBSOK  (II_BEG+1:II_BEG+II_LOC)), MAXVAL(NOBSOK  (II_BEG+1:II_BEG+II_LOC))
              PRINT*,'Min/Max IWMOID   :', MINVAL(IWMOID  (II_BEG+1:II_BEG+II_LOC)), MAXVAL(IWMOID  (II_BEG+1:II_BEG+II_LOC))

! ----------------------------------------------------------------------------
! COMPUTE REPRESENTATIVITY ERROR OF MODEL GRID BOX OBSERVED PRECIP AS AVERAGED 
! FROM RAIN GAUGE(S) (in terms of ln[RR[mm/h]+1]).
! ----------------------------------------------------------------------------

              II = II_BEG
              II_LOC = 0

              ! Loop over model grid boxes.
              DO I = 1,ILENP
                IF (NPTOK(I) > 0 .AND. ZRAINOUT(I) >= 0.0_JPRB) THEN
                  II = II + 1
                  II_LOC = II_LOC + 1
                  ! Tropics or mid-latitudes?
                  IF (ABS(ZLATLON(1,I)) <= 25.0_JPRB) THEN
                    IREG = 2
                  ELSE
                    IREG = 1
                  ENDIF
                  ! Northern or southern hemisphere?
                  IF (ZLATLON(1,I) >= 0.0_JPRB) THEN
                    ZHEMIS = 0.0_JPRB
                  ELSE
                    ZHEMIS = 1.0_JPRB
                  ENDIF
                  ! Individual rain gauge representativity error (in ln[RR+1] space)
                  ZSIG0 = RSIG0(IREG,IACCL) + RDSIG(IREG,IACCL) * SIN( ZPIS2*(FLOAT(KDOY-112)/91._JPRB) + ZHEMIS*ZPI )

                  ! Compute minimum distance in latitude and longitude between rain gauges
                  ! to ensure that each subbox contains only 0 or 1 gauge.
                  ZDISTX_MIN = 1.E+10_JPRB
                  ZDISTY_MIN = 1.E+10_JPRB
                  DO IOBS = 1,NPTOK(I)-1
                    IIOBS=IRGMAP(I,IOBS)
                    DO JOBS = IOBS+1,NPTOK(I)
                      JJOBS=IRGMAP(I,JOBS)
                      ZDISTX_MIN = MIN( ZDISTX_MIN, ABS(ZLONIN(JJOBS)-ZLONIN(IIOBS)) )
                      ZDISTY_MIN = MIN( ZDISTY_MIN, ABS(ZLATIN(JJOBS)-ZLATIN(IIOBS)) )
                    ENDDO
                  ENDDO

                  ! Define lattice over current model grid box
                  DO JLAT = 1,IDGL
                    IF (ABS(ZLATLON(1,I)-ZALAT(JLAT)) < 1.E-10_JPRB) EXIT
                  ENDDO
                  NXSBOX = MIN(MAX(INT(1.0_JPRB/(Z1DX(JLAT)*ZDISTX_MIN))+1, NSBOXMIN),NSBOXMAX)
                  NYSBOX = MIN(MAX(INT(ZDLAT(JLAT)/ZDISTY_MIN)+1, NSBOXMIN),NSBOXMAX)
                  NSBOX = NXSBOX * NYSBOX
                  ZDXSBOX = 1.0_JPRB / (Z1DX(JLAT) * FLOAT(NXSBOX))
                  ZDYSBOX = ZDLAT(JLAT) / FLOAT(NYSBOX)

                  ! Reset correlations and delta to zero for this model grid box
                  ZCORREL(:,:)=0.0_JPRB
                  ZDELTA(:)=0.0_JPRB

                  ! Compute spatial correlations for each pair of sub-boxes in the lattice
                  DO JY = 1,NYSBOX
                    DO JX = 1,NXSBOX
                      JBOX=JX+(JY-1)*NXSBOX
                      IF (JBOX > SIZE(ZCORREL)) THEN
                        PRINT*,'--> Increase 2nd dimension of ZCORREL, abort...'
                        STOP
                      ENDIF
                      ZLONJ = ZLATLON(2,I) - 0.5_JPRB / Z1DX(JLAT)  + (JX - 0.5_JPRB) * ZDXSBOX
                      ZLATJ = ZLATLON(1,I) - 0.5_JPRB * ZDLAT(JLAT) + (JY - 0.5_JPRB) * ZDYSBOX
                      DO IY = 1,NYSBOX
                        DO IX = 1,NXSBOX
                          IBOX=IX+(IY-1)*NXSBOX
                          IF (IBOX > SIZE(ZCORREL)) THEN
                            PRINT*,'--> Increase 1st dimension of ZCORREL, abort...'
                            STOP
                          ENDIF
                          ZLONI = ZLATLON(2,I) - 0.5_JPRB / Z1DX(JLAT)  + (IX - 0.5_JPRB) * ZDXSBOX
                          ZLATI = ZLATLON(1,I) - 0.5_JPRB * ZDLAT(JLAT) + (IY - 0.5_JPRB) * ZDYSBOX
                          CALL DISTANCE (ZPI, ZPI180, ZREARTH, ZLATI, ZLONI, ZLATJ, ZLONJ, ZDIST)
                          ZB = RB0(IREG,IACCL) + RDB(IREG,IACCL) &
                           & * SIN( ZPIS2 * (KMONTH(1) - RMB(IREG,IACCL)) / RDMB(IREG,IACCL) + ZHEMIS*ZPI )
                          ZC = RC0(IREG,IACCL) + RDC(IREG,IACCL) &
                           & * SIN( ZPIS2 * (KMONTH(1) - RMC(IREG,IACCL)) / RDMC(IREG,IACCL) + ZHEMIS*ZPI )
                          ZCORREL(IBOX,JBOX) = EXP(ZB * ZDIST**ZC)
                        ENDDO
                      ENDDO
                      ! Set flag ZDELTA if rain gauge is present inside current sub-box
                      DO JOBS = 1,NPTOK(I)
                        JJOBS=IRGMAP(I,JOBS)
                        IF (ABS(ZLONIN(JJOBS)-ZLONJ) <= ZDXSBOX*0.5_JPRB .AND. &
                          & ABS(ZLATIN(JJOBS)-ZLATJ) <= ZDYSBOX*0.5_JPRB ) ZDELTA(JBOX)=1.0_JPRB
                      ENDDO
                    ENDDO
                  ENDDO
               
                  ! Compute final representativity error according to Morrissey et al. 
                  ! (Water Resour. Res., 1995)

                  ! First two terms.
                  Z1=0.0_JPRB
                  Z2=0.0_JPRB
                  DO JBOX = 1, NSBOX
                    DO IBOX = 1, NSBOX
                      Z1 = Z1 + ZCORREL(IBOX,JBOX) * ZDELTA(IBOX) * ZDELTA(JBOX)
                      Z2 = Z2 + ZCORREL(IBOX,JBOX) * ZDELTA(IBOX)
                    ENDDO
                  ENDDO
                  Z1 = Z1 / FLOAT(NPTOK(I)**2)
                  Z2 = -Z2 * 2.0_JPRB / FLOAT(NPTOK(I)*NSBOX)

                  ! Third term.
                  Z3 = 1.0_JPRB/FLOAT(NSBOX)

                  ! Fourth term.
                  Z4=0.0_JPRB
                  DO IBOX = 1, NSBOX-1
                    DO JBOX = IBOX+1, NSBOX
                      Z4 = Z4 + ZCORREL(IBOX,JBOX)
                    ENDDO
                  ENDDO
                  Z4 = Z4 * 2.0_JPRB / FLOAT(NSBOX**2)

                  ZFACT = Z1 + Z2 + Z3 + Z4

                  IF (ZFACT > 1.0_JPRB .OR. ZFACT < 0.0_JPRB) THEN             
                    PRINT*,'Warning ZFACT value out of range:',ZFACT,&
                         & ' Lat=',ZLATLON(1,I),' Lon=',ZLATLON(2,I)
                  ENDIF
                    
                  ! Final observation representativity error.
                  ZRPERR(II) = SQRT( ZSIG0**2 * ZFACT )

                ENDIF
              ENDDO

              PRINT*,'Min/Max ZRPERR    :', MINVAL(ZRPERR(II_BEG+1:II_BEG+II_LOC)), MAXVAL(ZRPERR(II_BEG+1:II_BEG+II_LOC))

            ! Check on number of superobs for this accumulation length and this time.
            ENDIF

            ! Increment current date by one hour.
            CALL DATEINCR (KDATEC, 1, 1, KDATE_NEW)
            KDATEC = KDATE_NEW

! Loop over possible obs times
          ENDDO LOOP_ITIME

! Loop over possible accumulation lengths
        ENDDO LOOP_IACCL

        NRGOUT=II

! -------------------------------
! Read template NEXRAD BUFR file
! -------------------------------
        CFILENAME = 'nexrad_rr' 
        PRINT*,'Reading template BUFR file ',CFILENAME

!* open file containing original bufr data.
        CALL PBOPEN (IUNIT,CFILENAME,'R',IRET)

        IF(IRET == -1) STOP 'OPEN FAILED'
        IF(IRET == -2) STOP 'Invalid file name'
        IF(IRET == -3) STOP 'Invalid open mode specified'
        
        I_MESSAGE = 0
        IRET      = 0
        LLFOUND=.FALSE.
              
        DO WHILE (.NOT.LLFOUND) 
          KBUFL = 0
          CALL PBBUFR (IUNIT, KBUFF, JBYTE, KBUFL, IRET) 
   
          IF (IRET == 0) THEN
!* expand bufr message
            JERR = 0
            CALL BUS012 (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, JERR)

            I_MESSAGE = I_MESSAGE + 1
             
            IF (JERR == 0) THEN
                  
              IF (KSUP(6) > 1) THEN
                IEL = KVALS / KSUP(6)
              ELSE
                IEL = KELEM
              ENDIF

              CALL BUFREX (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                         & IEL, CNAMES, CUNITS, KVALS, VALUES, CVALS, IERR)
              IF (IERR /= 0) CALL EXIT(2)
         
              CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)
              IF (JERR /= 0) CALL EXIT (2)

              LLFOUND=.TRUE.
            ELSE
              WRITE (*,*) 'Error in BUS012: ', JERR
              WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
            ENDIF
          ENDIF
        ENDDO

        CALL PBCLOSE(IUNIT,IRET)

! ----------------------------------------------------------
! Write SYNOP rain-gauge precipitation to output BUFR files.
! ----------------------------------------------------------

        NPACK=250
        NSUBS=0
        IEL=KVALS/NPACK
        IMESSAGE=0
        PRINT*,'Number of new subsets per message = ',NPACK
        PRINT*,'Size of each new subset = ',IEL
        PRINT*,'Number of processed observations:',NRGOUT

!LOP This is a temporary solution for storing extra information in output BUFR file 
!LOP by highjacking existing BUFR codes. 
! Representativity error (in ln[RR+1] space)
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=202129     ! Increase scale for encoding (*10)
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=013211   
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=202000
! Observation uncorrected for wind-induced bias
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=201134     ! Increase to 18-bit encoding
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=202137     ! Increase scale for encoding (*1.e9)
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=013021
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=202000
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=201000
! WMO block number
        KTDLEN=KTDLEN+1
        KTDLST(KTDLEN)=001001
!LOP

! One BUFR file needs to be written for each 6-hourly time slot.
        LOOP_ISLOT2: DO ISLOT = 1, NSLOTS

! Open output BUFR file
          IRET=0
          CFILEOUT='synop_bufr_ .psc'
          WRITE(CFILEOUT(12:12),'(I1)') ISLOT
          CALL PBOPEN(IUNIT2,CFILEOUT,'W',IRET)
          IF(IRET == -1) STOP 'OPEN FAILED'
          IF(IRET == -2) STOP 'INVALID FILE NAME'
          IF(IRET == -3) STOP 'INVALID OPEN MODE SPECIFIED'
          PRINT*,'Writing to output BUFR file ',CFILEOUT

          LOOP_SUPEROBS: DO I = 1, NRGOUT

! Identify superobs which lie in current 6-hour time slot
            IF (KDATEO (I) >  KDATE_SLOT_START (ISLOT) .AND. &
              & KDATEO (I) <= KDATE_SLOT_END (ISLOT)) THEN

              ZCONV = 1.0_JPRB / (FLOAT(IOBSACCL(I)) * 3.6E+06_JPRB)

              NSUBS=NSUBS+1
              II=(NSUBS-1)*IEL
              VALUES( 5+II) = KYEARO  (I)
              VALUES( 6+II) = KMONTHO (I)
              VALUES( 7+II) = KDAYO   (I)
              VALUES( 8+II) = KHOURO  (I)
              VALUES( 9+II) = 0 
              VALUES(10+II) = ZLATX  (I)
              VALUES(11+II) = ZLONX  (I)
              VALUES(12+II) = ZALTX  (I)
! Output bias-corrected precipitation rate (converted to m/s).
              VALUES(13+II)=ZRAINOBS(I)*ZCONV

! Change data source info.
              CVALS(NSUBS)="SYNOP   "

! BUFR section 1 updates.
! -----------------------
! Change BUFR type (= SYNOP land).
              KSEC1(6) = 0
! Change BUFR subtype (invented code).
              KSEC1(7) = 126
! Change observation date and time.
              KSEC1( 9) = MOD(KYEARO(I),100)
              KSEC1(10) = KMONTHO(I)
              KSEC1(11) = KDAYO(I)
              KSEC1(12) = KHOURO(I)
              KSEC1(13) = 0

!LOP This is a temporary solution for storing extra information in BUFR output file
! Representativity error in terms of ln(RR[mm/h]+1) as TPW estimate error.
              VALUES(15+II)=ZRPERR(I)
! Output precipitation wind-induced bias correction (converted to m/s) as past 6h precip.
              VALUES(16+II)=(ZRAINOBS(I)-ZRAINUNC(I))*ZCONV
! Superobs accumulation length (in hours) as WMO block number.
              VALUES(17+II)=IOBSACCL(I)
!LOP
            ENDIF

            IF(NSUBS == NPACK) THEN
              IMESSAGE = IMESSAGE + 1
              PRINT*,'BUFR_SCREEN_SYNOP_RAIN_GAUGES : Writing BUFR message nr ',IMESSAGE,&
                    &' containing ',NSUBS,' subsets'
              KSEC3(3)=NSUBS
              KERR=0
              CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
                         & KTDLEN,KTDLST,KDLENG,KDATA,IEL, &
                         & KVALS,VALUES,CVALS,KBUFL,KBUFR,KERR)
      
              IF(KERR > 0) THEN
                 CALL EXIT(2)
              ELSEIF(KERR < 0) then
                 PRINT*,'Encoding return_code=',KERR
              ENDIF  
      
              ILEN=KBUFL*JBPW/8
      
              PRINT*,'BUFR_SCREEN_SYNOP_RAIN_GAUGES: KBUFL, JBPW, ILEN, KVALS, NPACK, IEL = ',&
                      KBUFL,JBPW,ILEN,KVALS,NPACK,IEL

              IERR=0
              CALL PBWRITE(IUNIT2,KBUFR,ILEN,IERR) 
              IF(IERR < 0) THEN
                 PRINT*,'ERROR WRITING INTO TARGET FILE.'
                 CALL EXIT(2)
              ENDIF
   
              NSUBS=0
            ENDIF

          ENDDO LOOP_SUPEROBS

! Last remaining subsets
          IF(NSUBS /= 0) THEN
             IMESSAGE = IMESSAGE + 1
             PRINT*,'BUFR_SCREEN_SYNOP_RAIN_GAUGES : Writing BUFR message nr ',IMESSAGE,&
                   &' containing ',NSUBS,' subsets'
             KSEC3(3)=NSUBS
             KERR=0
             CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
                        & KTDLEN,KTDLST,KDLENG,KDATA,IEL, &
                        & KVALS,VALUES,CVALS,KBUFL,KBUFR,KERR)
   
             IF(KERR > 0) THEN
                CALL EXIT(2)
             ELSEIF(KERR < 0) then
                PRINT*,'Encoding return_code=',KERR
             END IF
   
             ILEN=KBUFL*JBPW/8
   
             PRINT*,'BUFR_SCREEN_SYNOP_RAIN_GAUGES : KBUFL, JBPW, ILEN, KVALS, NPACK, IEL = ',&
                     KBUFL,JBPW,ILEN,KVALS,NPACK,IEL

             IERR=0
             CALL PBWRITE(IUNIT2,KBUFR,ILEN,IERR)
             IF(IERR < 0) THEN
                PRINT*,'ERROR WRITING INTO TARGET FILE.'
                CALL EXIT(2)
             ENDIF

             NSUBS=0
          ENDIF

          CALL PBCLOSE(IUNIT2,IRET)

        ENDDO LOOP_ISLOT2
         
        DEALLOCATE(ZCORREL, ZDELTA, IRGMAP)
        DEALLOCATE(ZRAINOUT, ZRAINOUT_UNC, NPTOK, ZOROG, IWMOID, IWMOOUT)
        DEALLOCATE(ZRAINOBS, ZRAINUNC, ZLONX, ZLATX, ZALTX, NOBSOK, ZRPERR, LUSED)
        DEALLOCATE(KYEARO, KMONTHO, KDAYO, KHOURO, KDATEO, IOBSACCL)
        DEALLOCATE(ILOEN, ILAT_PTR, ZARESOL, ZALAT, ZLATLON, Z1DX, ZDLAT)

! Second check on number of observations.
        ENDIF

        DEALLOCATE(ZRAININ, ZLATIN, ZLONIN, ZALTIN, ZWS10M, ZT2M, ZWDBSIN)
        DEALLOCATE(IWMOIN, IACCLEN, KYEAR, KMONTH, KDAY, KHOUR, KDATE)

! First check on number of observations.
      ENDIF

      PRINT*,'BUFR pre-processing done'

      DEALLOCATE(ZRAININ_TMP)
      DEALLOCATE(ZLONIN_TMP)
      DEALLOCATE(ZLATIN_TMP)
      DEALLOCATE(ZALTIN_TMP)
      DEALLOCATE(ZWS10M_TMP)
      DEALLOCATE(IWMOIN_TMP)
      DEALLOCATE(ZT2M_TMP)
      DEALLOCATE(KYEAR_TMP)
      DEALLOCATE(KMONTH_TMP)
      DEALLOCATE(KDAY_TMP)
      DEALLOCATE(KHOUR_TMP)
      DEALLOCATE(IACCLEN_TMP)
      DEALLOCATE(KDATE_SLOT_START, KDATE_SLOT_END)

      END PROGRAM BUFR_SCREEN_SYNOP_RAIN_GAUGES

!########################################################################################

      SUBROUTINE GET_META (KWMONUM, PHRG, CLTYPRG, LDSHIELD, LDGUESSH)

      USE PARKIND1 ,ONLY : JPIM, JPRB

      IMPLICIT NONE

!---------------------------------------------------------------------
!
!     GETS COUNTRY-DEPENDENT METADATA FOR RAIN GAUGES.
!     
!     INPUT:
!
!     KWMONUM   :   WMO STATION ID
!
!     OUTPUT:
!
!     PHRG      :   RAIN GAUGE HEIGHT ABOVE GROUND (METRES).
!     CLTYPRG    :   RAIN GAUGE TYPE (WMO CODES).
!     LDSHIELD  :   TRUE FOR SHIELDED RAIN GAUGE.
!     LDGUESSH  :   TRUE IF NO INFO ON RAIN GAUGE HEIGHT.
!
!     Author:  Philippe Lopez, ECMWF, July 2011.
! 
!     NOTE: WMO codes for rain gauge types can be found in 
!           "Instruments and Observing Methods" Report N. 39,
!            by Sevruk and Klemm, 1989.
!
!     WARNING: The list of countries used here is non-exhaustive and 
!              information might be obsolete for some countries.
!
!--------------------------------------------------------------------

      INTEGER (KIND=JPIM), INTENT(IN)  :: KWMONUM
      REAL    (KIND=JPRB), INTENT(OUT) :: PHRG
      CHARACTER*7        , INTENT(OUT) :: CLTYPRG
      LOGICAL, INTENT(OUT) ::  LDSHIELD
      LOGICAL, INTENT(OUT) ::  LDGUESSH

! Local variables
      INTEGER (KIND=JPIM) :: IWMOBLK, IWMOSID

!--------------------------------------------------------------------
! Default value indicator
      LDGUESSH=.FALSE.

! WMO block number (01 to 98)
      IWMOBLK = KWMONUM / 1000
! WMO station ID number
      IWMOSID = MOD(KWMONUM,1000)

! -------------------------------------------------------------------
!            1. RAIN GAUGE HEIGHT ABOVE GROUND (in meters).
! -------------------------------------------------------------------

! Australia, Canada, Cyprus, Iraq, India, Ireland, New Zealand, Pakistan, Papua New Guinea, South Korea, UK.
      IF (IWMOBLK == 03 .OR. IWMOBLK == 42 .OR. IWMOBLK == 43 .OR. &
        & IWMOBLK == 71 .OR. (IWMOBLK >= 93 .AND. IWMOBLK <= 95) .OR. &
        & (IWMOBLK == 17 .AND. IWMOSID >= 600 .AND. IWMOSID <= 609) .OR. &
        & (IWMOBLK == 40 .AND. IWMOSID >= 602 .AND. IWMOSID <= 691) .OR. &
        & (IWMOBLK == 41 .AND. IWMOSID >= 706 .AND. IWMOSID <= 785) .OR. &
        & (IWMOBLK == 47 .AND. IWMOSID >= 080 .AND. IWMOSID <= 192)) THEN
        PHRG = 0.3_JPRB
! Netherlands, Afghanistan.
      ELSEIF ((IWMOBLK == 06 .AND. IWMOSID >= 200 .AND. IWMOSID <= 399) .OR. &
        &     (IWMOBLK == 40 .AND. IWMOSID >= 904 .AND. IWMOSID <= 996)) THEN
        PHRG = 0.4_JPRB
! Japan.
      ELSEIF (IWMOBLK == 47 .AND. IWMOSID >= 401 .AND. IWMOSID <= 991) THEN
        PHRG = 0.5_JPRB
! Belgium, Kuwait, Syria.
      ELSEIF ((IWMOBLK == 06 .AND. IWMOSID >= 400 .AND. IWMOSID <= 496) .OR. &
        &     (IWMOBLK == 40 .AND. IWMOSID >= 001 .AND. IWMOSID <= 095) .OR. &
        &     (IWMOBLK == 40 .AND. IWMOSID >= 550 .AND. IWMOSID <= 596)) THEN
        PHRG = 0.6_JPRB
! China
      ELSEIF (IWMOBLK >= 50 .AND. IWMOBLK <= 59) THEN
        PHRG = 0.7_JPRB
! Bahamas, Egypt, Philippines.
      ELSEIF (IWMOBLK == 62 .OR. IWMOBLK == 98 .OR. &
        &    (IWMOBLK == 78 .AND. IWMOSID >= 061 .AND. IWMOSID <= 121)) THEN
        PHRG = 0.8_JPRB
! Austria, Bosnia, Bulgaria, Colombia, Croatia, Czech Rep., France, French Guiana, French Polynesia, 
! Germany, Hungary, Iran, Israel, Luxemburg, Mauritius, Mexico, Montenegro, Poland, Serbia, Slovakia, 
! Slovenia, Turkey.
      ELSEIF (IWMOBLK == 07 .OR. IWMOBLK == 10 .OR. IWMOBLK == 11 .OR. &
            & IWMOBLK == 12 .OR. IWMOBLK == 14 .OR. IWMOBLK == 76 .OR. &
            & (IWMOBLK == 06 .AND. IWMOSID >= 585 .AND. IWMOSID <= 599) .OR. &
            & (IWMOBLK == 13 .AND. (IWMOSID <= 599 .OR. IWMOSID >= 630)) .OR. &
            & (IWMOBLK == 15 .AND. IWMOSID >= 501 .AND. IWMOSID <= 741) .OR. &
            & (IWMOBLK == 17 .AND. IWMOSID >= 001 .AND. IWMOSID <= 380) .OR. &
            & (IWMOBLK == 40 .AND. IWMOSID >= 700 .AND. IWMOSID <= 898) .OR. &
            & (IWMOBLK == 40 .AND. ((IWMOSID >= 155 .AND. IWMOSID <= 199) .OR. IWMOSID == 290)) .OR. &
            & (IWMOBLK == 80 .AND. IWMOSID >= 001 .AND. IWMOSID <= 399) .OR. &
            & (IWMOBLK == 81 .AND. IWMOSID >= 401 .AND. IWMOSID <= 415) .OR. &
            & (IWMOBLK == 91 .AND. IWMOSID >= 925 .AND. IWMOSID <= 958)) THEN
        PHRG = 1.0_JPRB
! U.S.A.
      ELSEIF (IWMOBLK == 70 .OR. IWMOBLK == 72 .OR. IWMOBLK == 74 .OR. &
           & (IWMOBLK == 91 .AND. IWMOSID >= 158 .AND. IWMOSID <= 294)) THEN
        PHRG = 1.1_JPRB
! Ecuador, Jordan.
      ELSEIF ((IWMOBLK == 84 .AND. IWMOSID >= 001 .AND. IWMOSID <= 279) .OR. &
        &     (IWMOBLK == 40 .AND. IWMOSID >= 250 .AND. IWMOSID <= 341 .AND. IWMOSID /= 290)) THEN
        PHRG = 1.2_JPRB
! Greece.
      ELSEIF (IWMOBLK == 16 .AND. IWMOSID >= 606 .AND. IWMOSID <= 765) THEN
        PHRG = 1.3_JPRB
! Albania, Argentina, Bolivia, Brazil, Chile, Costa Rica, Denmark, Dominican Rep., El Salvador,
! Finland, Guatemala, Guyana, Honduras, Iceland, Lebanon, Norway, Panama, Paraguay,  
! Portugal, Romania, Spain, Sweden, Switzerland, Uruguay.
      ELSEIF (IWMOBLK == 01 .OR. IWMOBLK == 02 .OR. IWMOBLK == 04 .OR. IWMOBLK == 08 .OR. &
           & (IWMOBLK >= 82 .AND. IWMOBLK <= 87 .AND. IWMOBLK /= 84) .OR. &
           & (IWMOBLK == 06 .AND. IWMOSID >= 001 .AND. IWMOSID <= 199) .OR. &
           & (IWMOBLK == 06 .AND. IWMOSID >= 600 .AND. IWMOSID <= 800) .OR. &
           & (IWMOBLK == 13 .AND. IWMOSID >= 600 .AND. IWMOSID <= 629) .OR. &
           & (IWMOBLK == 15 .AND. IWMOSID >= 001 .AND. IWMOSID <= 499) .OR. &
           & (IWMOBLK == 40 .AND. IWMOSID >= 100 .AND. IWMOSID <= 110) .OR. &
           & (IWMOBLK == 78 .AND. IWMOSID >= 615 .AND. IWMOSID <= 774) .OR. &
           & (IWMOBLK == 81 .AND. IWMOSID >= 001 .AND. IWMOSID <= 100)) THEN
        PHRG = 1.5_JPRB
! Belarus, Estonia, Italy, Kazakhstan, Kyrgyzstan, Latvia, Lithuania, Moldova, Russia, Turkmenistan,
! Ukraine, Uzbekistan.
      ELSEIF ((IWMOBLK >= 20 .AND. IWMOBLK <= 37) .OR. &
           &  (IWMOBLK == 16 .AND. IWMOSID >= 008 .AND. IWMOSID <= 599)) THEN
        PHRG = 2.0_JPRB
! Guess value for other countries
      ELSE
        LDGUESSH=.TRUE.
        PHRG = 1.0_JPRB
      ENDIF

! ----------------------------------------------------------
!            2. RAIN GAUGE SHIELDING INFO.
! ----------------------------------------------------------

! Belarus, Estonia, Kazakhstan, Kyrgyzstan, Latvia, Lithuania, Moldova, Russia, Turkmenistan,
! Ukraine, Uzbekistan, Canada, U.S.A., Afghanistan, Belgium, Norway, Sweden, Finland, Iceland,
! Japan (northern part only): all rain gauges are assumed to be shielded.
!
! Note: in some other countries, shields are sometimes installed in mountainous regions, 
! but these are discarded here.
      IF ((IWMOBLK >= 20 .AND. IWMOBLK <= 37) .OR. &
        &  IWMOBLK == 71 .OR. &
        &  IWMOBLK == 70 .OR. IWMOBLK == 72 .OR. IWMOBLK == 74 .OR. &
        &  IWMOBLK == 01 .OR. IWMOBLK == 02 .OR. IWMOBLK == 04 .OR. &
        & (IWMOBLK == 40 .AND. IWMOSID >= 904 .AND. IWMOSID <= 996) .OR. &
        & (IWMOBLK == 06 .AND. IWMOSID >= 400 .AND. IWMOSID <= 496) .OR. &
        & (IWMOBLK == 47 .AND. IWMOSID >= 400 .AND. IWMOSID <= 612)) THEN
        LDSHIELD=.TRUE.
      ELSE
! Otherwise, assume unshielded rain gauges.
        LDSHIELD=.FALSE.
      ENDIF

! ---------------------------------------------------
!            3. RAIN GAUGE TYPE (WMO CODES).
! ---------------------------------------------------

! Austria, Egypt, Germany, Hungary, Israel, Luxembourg, Turkey, Colombia, Ecuador, Poland, 
! Argentina, Chile, Costa Rica, Denmark, Dominican Rep., El Salvador, Guatemala, 
! Honduras, Portugal, Romania, Spain, Switzerland, Uruguay, Montenegro, Serbia, Slovenia, 
! Bosnia, Croatia: Hellmann gauge.
      IF (IWMOBLK == 62 .OR. IWMOBLK == 10 .OR. IWMOBLK == 12 .OR. &
        & IWMOBLK == 87 .OR. IWMOBLK == 08 .OR. IWMOBLK == 14 .OR. &
        & (IWMOBLK == 11 .AND. IWMOSID >= 001 .AND. IWMOSID <= 399) .OR. &
        & (IWMOBLK == 40 .AND. ((IWMOSID >= 155 .AND. IWMOSID <= 199) .OR. IWMOSID == 290)) .OR. &
        & (IWMOBLK == 06 .AND. IWMOSID >= 585 .AND. IWMOSID <= 599) .OR. &
        & (IWMOBLK == 17 .AND. IWMOSID >= 001 .AND. IWMOSID <= 380) .OR. &
        & (IWMOBLK == 80 .AND. IWMOSID >= 001 .AND. IWMOSID <= 399) .OR. &
        & (IWMOBLK == 84 .AND. IWMOSID >= 001 .AND. IWMOSID <= 279) .OR. &
        & (IWMOBLK == 85 .AND. IWMOSID >= 406 .AND. IWMOSID <= 972) .OR. &
        & (IWMOBLK == 78 .AND. IWMOSID >= 615 .AND. IWMOSID <= 774) .OR. &
        & (IWMOBLK == 06 .AND. IWMOSID >= 001 .AND. IWMOSID <= 199) .OR. &
        & (IWMOBLK == 06 .AND. IWMOSID >= 600 .AND. IWMOSID <= 800) .OR. &
        & (IWMOBLK == 15 .AND. IWMOSID >= 001 .AND. IWMOSID <= 499) .OR. &
        & (IWMOBLK == 86 .AND. IWMOSID >= 395 .AND. IWMOSID <= 585) .OR. &
        & (IWMOBLK == 13 .AND. (IWMOSID <= 599 .OR. IWMOSID >= 630))) THEN
        CLTYPRG = '20-27-G'  
! China, South Korea: Chinese gauge.
      ELSEIF (IWMOBLK >= 50 .AND. IWMOBLK <= 59 .OR. &
           & (IWMOBLK == 47 .AND. IWMOSID >= 080 .AND. IWMOSID <= 192)) THEN
        CLTYPRG = '31-22-G'  
! Iraq, Ireland, Jamaica, Malaysia, New Zealand, Pakistan, UK, Guyana: Mk2 & Snowdon.
! Here, we assume that the Snowdon gauge is similar to the Mk2 gauge (shape, dimensions).
      ELSEIF (IWMOBLK == 03 .OR. IWMOBLK == 93 .OR. &
           & (IWMOBLK == 40 .AND. IWMOSID >= 602 .AND. IWMOSID <= 691) .OR. &
           & (IWMOBLK == 78 .AND. IWMOSID >= 387 .AND. IWMOSID <= 399) .OR. &
           & (IWMOBLK == 48 .AND. IWMOSID >= 600 .AND. IWMOSID <= 679) .OR. &
           & (IWMOBLK == 96 .AND. IWMOSID >= 413 .AND. IWMOSID <= 491) .OR. &
           & (IWMOBLK == 41 .AND. IWMOSID >= 706 .AND. IWMOSID <= 785) .OR. &
           & (IWMOBLK == 81 .AND. IWMOSID >= 001 .AND. IWMOSID <= 100)) THEN
        CLTYPRG = '13-15-C'  
! Afghanistan, Finland, Russia, Belarus, Estonia, Kazakhstan, Kyrgyzstan, Latvia, Lithuania, 
! Moldova, Russia, Turkmenistan, Ukraine, Uzbekistan: Tretyakov gauge.
      ELSEIF ((IWMOBLK == 40 .AND. IWMOSID >= 904 .AND. IWMOSID <= 996) .OR. &
           &  (IWMOBLK == 02 .AND. IWMOSID >= 801 .AND. IWMOSID <= 993) .OR. &
           &  (IWMOBLK >= 20 .AND. IWMOBLK <= 37)) THEN
        CLTYPRG = '20-24-G' 
! U.S.A.: U.S. Weather B. gauge.
      ELSEIF (IWMOBLK == 70 .OR. IWMOBLK == 72 .OR. IWMOBLK == 74 .OR. &
           & (IWMOBLK == 91 .AND. IWMOSID >= 158 .AND. IWMOSID <= 294)) THEN
        CLTYPRG = '32-20-C'  
! India: Indian gauge.
      ELSEIF (IWMOBLK == 42 .OR. IWMOBLK == 43) THEN
        CLTYPRG = '20-22-P'  
! Australia, Papua New guinea: Australian gauge.
      ELSEIF (IWMOBLK >= 93 .AND. IWMOBLK <= 95) THEN
        CLTYPRG = '32-07-G'  
! Brazil: "Ville de Paris" gauge.
      ELSEIF (IWMOBLK == 82 .OR. IWMOBLK == 83) THEN
        CLTYPRG = '40-13-S'  
! France, Lebanon: SPIEA gauge.
      ELSEIF (IWMOBLK == 07 .OR. &
           & (IWMOBLK == 40 .AND. IWMOSID >= 100 .AND. IWMOSID <= 110)) THEN
        CLTYPRG = '40-14-P'  
! Missing information for other countries
      ELSE
        CLTYPRG = '??-??-?' 
      ENDIF

      RETURN
      END SUBROUTINE GET_META

!########################################################################################

      SUBROUTINE DATEINCR (KDATEIN, KINCR, NINCR, KDATEOUT)

      USE PARKIND1 ,ONLY : JPIM

      IMPLICIT NONE

!-------------------------------------------------------------------------------
!
!     Adds positive increments KINCR (in hours) to input date KDATEIN.
!     Multiple increments are considered.
!
!     Result is KDATEOUT (YYYYMMDDHH format).
!
!     Author:  Philippe Lopez, ECMWF, April 2012.
!
!-------------------------------------------------------------------------------

      INTEGER (KIND=JPIM), INTENT(IN)  :: NINCR
      INTEGER (KIND=JPIM), INTENT(IN)  :: KDATEIN, KINCR(NINCR)
      INTEGER (KIND=JPIM), INTENT(OUT) :: KDATEOUT(NINCR)

      INTEGER (KIND=JPIM) :: NDAYS_OF_MONTH(12), NDAYSX
      INTEGER (KIND=JPIM) :: KYEAR, KMONTH, KDAY, KHOUR, INC
      INTEGER (KIND=JPIM) :: KYEAR0, KMONTH0, KDAY0, KHOUR0

!--------------------------------------------------------------------------------

      NDAYS_OF_MONTH(:) = (/31,28,31,30,31,30,31,31,30,31,30,31/)

      KYEAR0=KDATEIN/1000000
      KMONTH0=(KDATEIN-KYEAR0*1000000)/10000
      KDAY0=(KDATEIN-KYEAR0*1000000-KMONTH0*10000)/100
      KHOUR0=MOD(KDATEIN,100)

      KYEAR=KYEAR0
      KMONTH=KMONTH0
      KDAY=KDAY0
      KHOUR=KHOUR0

      ! Loop over hour increments
      DO INC = 1, NINCR
        IF (KINCR(INC) >= 8760) STOP 'DATEICR: Increment in hours should be less than 8760'
        IF (KINCR(INC) < 0) STOP 'DATEICR: Increment in hours should be positive'
        NDAYSX = NDAYS_OF_MONTH(KMONTH0)
        KHOUR = KHOUR0 + KINCR(INC)
        IF (MOD(KYEAR0,4) == 0 .AND. KMONTH0 == 2) NDAYSX = NDAYSX + 1 
        IF (KHOUR >= 24) THEN
          KDAY = KDAY0 + KHOUR/24
          KHOUR = MOD(KHOUR,24)
          IF (KDAY > NDAYSX) THEN
            KMONTH = KMONTH0 + KDAY/NDAYSX
            KDAY=MOD(KDAY,NDAYSX)
            IF (KMONTH > 12) THEN
              KYEAR = KYEAR0 + KMONTH/12
              KMONTH = MOD(KMONTH,12)
            ENDIF
          ENDIF
        ENDIF
        ! Output new date
        KDATEOUT(INC) = KYEAR*1000000 + KMONTH*10000 + KDAY*100 + KHOUR
      ENDDO

      RETURN
      END SUBROUTINE DATEINCR

