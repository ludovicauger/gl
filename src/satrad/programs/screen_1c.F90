PROGRAM BUFR_SCREEN
<<<<<<< HEAD
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02
USE MOD_ANTENNA_CORRECT, ONLY: antcor_version
USE BUFR_MOD, ONLY: RVIND, BUFR_VALID_DATA, BUFR_MISSING_DATA, BUFR_ROUND
 
      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input 1c satellite data     
!
!     METHOD
!     ------
!     Decode input BUFR file - screen/thin data and recode output BUFR file
!
!     EXTERNALS.
!     ----------
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL BUPRS0
!         CALL BUPRS1
!         CALL BUPRS2
!         CALL BUPRS3
!         CALL BUPRT
!         CALL BUUKEY
!
!     AUTHOR.
!     -------
!          TONY MCNALLY     *ECMWF*       April 98  
!          erik and graeme  *ECMWF*       march 2001
!          Qifeng Lu        *ECMWF*       Feb   2009 add FY3A (IRAS, MWTS, MWHS )
!          Qifeng Lu        *ECMWF*       May   2010 add FY3B (IRAS, MWTS, MWHS )
!          Alan Geer        *ECMWF*       Sep   2010 unhack Aqua AMSU-A (was "NOAA-20")
!          Niels Bormann    *ECMWF*       Mar   2011 correct azimuth for AMSU-A (was ascending/decending flag)
!          Niels Bormann    *ECMWF*       Feb   2013 unhack NOAA-18 MHS (was mapped to AMSU-B)
!          Alan Geer        *ECMWF*       Oct   2013 more systematic way of finding missing BUFR data (Cray-safe)
!          Peter Weston     *ECMWF*       Oct   2016 relax AMSU-A channel 15 missing value check
!          Peter Weston     *ECMWF*       Dec   2016 relax AMSU-A channel 1 & 2 missing value checks
!
      INTEGER(KIND=JPIM), PARAMETER :: JSUP =     9, &
                            JSEC0=     3, &
			    JSEC1=    40, &
			    JSEC2=  4096, &
			    JSEC3=     4, &
                            JSEC4=     2, &
			    JSUBS=   400, &
			    JCVAL=   150, &
			    JBUFL= 50000, &
                            JBPW =    32, &
			    JTAB =  1000, &
			    JCTAB=   120, &
			    JCTST=  1800, &
			    JCTEXT= 1200, &
			    JKEY=     46, &
			    JBYTE= 160000
!
      INTEGER(KIND=JPIM), PARAMETER :: KELEM= 40000
      INTEGER(KIND=JPIM), PARAMETER :: KVALS= 1024000
      INTEGER(KIND=JPIM), PARAMETER :: KDLEN=     3
! 
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KEY  (JKEY),KREQ(2)
!
      REAL(KIND=JPRD) :: VALUES(KVALS),XVALUES(KVALS),VALUE(KVALS),VALS(KVALS),RQV(KELEM)
      
      INTEGER(KIND=JPIM) :: KTDLST(KELEM),KTDEXP(KELEM),KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KDATA(KDLEN),KBOXR(KVALS)
      INTEGER(KIND=JPIM) :: IPOS(20),ICHAN,EX_SATS(10)
      REAL(KIND=JPRD) :: ZDATE,XZEN,XALT
      
      
      INTEGER(KIND=JPIM) :: HIRS,HIRS_LINE_THIN,HIRS_FOV_THIN,HIRS_DTLIM,&
                   HIRS_LINE_THIN_U,HIRS_FOV_THIN_U,&
                   MSU,MSU_LINE_THIN,MSU_FOV_THIN,MSU_DTLIM,&
                   SSU,SSU_LINE_THIN,SSU_FOV_THIN,SSU_DTLIM,&
                   IRAS,IRAS_LINE_THIN,IRAS_FOV_THIN,IRAS_DTLIM, &
                   MWTS,MWTS_LINE_THIN,MWTS_FOV_THIN,MWTS_DTLIM, &
                   MWHS,MWHS_LINE_THIN,MWHS_FOV_THIN,MWHS_DTLIM, &
                   MWTS2,MWTS2_LINE_THIN,MWTS2_FOV_THIN,MWTS2_DTLIM, &
                   MWHS2,MWHS2_LINE_THIN,MWHS2_FOV_THIN,MWHS2_DTLIM, &
                   AMSUA,AMSUA_LINE_THIN,AMSUA_FOV_THIN,AMSUA_DTLIM,&
                   AMSUA_LINE_THIN_U,AMSUA_FOV_THIN_U,&
                   AMSUB,AMSUB_LINE_THIN,AMSUB_FOV_THIN,AMSUB_DTLIM,&
                   MHS,MHS_LINE_THIN,MHS_FOV_THIN,MHS_DTLIM,&
                   VTPR1,VTPR1_LINE_THIN,VTPR1_FOV_THIN,VTPR1_DTLIM,&
                   VTPR2,VTPR2_LINE_THIN,VTPR2_FOV_THIN,VTPR2_DTLIM,&
                   AIRS,AIRS_LINE_THIN,AIRS_FOV_THIN,AIRS_DTLIM,&
                   AIRS_LINE_THIN_U,AIRS_FOV_THIN_U,IDAIRS,iac,icc,iccn

     
      INTEGER(KIND=JPIM) :: IUNIT, OUNIT, N, IRET,IRETO, IERR, KBUFL, KERR, KEL, KTDLEN, KTDEXL, NPASS, IK
      INTEGER(KIND=JPIM) :: ISAT, ISSI, IHOUR, IFOV, LINE, IOK, IE, IWLEN, KRET, I ,IX ,EXT

      INTEGER(KIND=JPIM) :: IGENC, NGENC_REJ
      INTEGER(KIND=JPIM) :: IGENC_REJ(50)
      
      REAL(KIND=JPRD) :: XLAT, XLON, XOB8, XQC, XANG, GLAT, GLON, SKINTOB, TCWVOB, RTX

!
      INTEGER(KIND=JPIM) :: LAST_SCAN, LAST_IORB, LAST_IFOV, ICT
      INTEGER(KIND=JPIM) :: NO_SATS,EX_THIN_HIRS,EX_THIN_AMSUA
      REAL(KIND=JPRD)    :: LAST_XLON
      LOGICAL            :: LHAS_ANTCOR
!
      CHARACTER*64 CNAMES(KELEM),CBOXN(KELEM)
      CHARACTER*24 CUNITS(KELEM),CBOXU(KELEM)
      CHARACTER*80 CVALS(KVALS)
      CHARACTER*80 CVAL(KVALS)
!                                                                       
!     ------------------------------------------------------------------
!  SET PARAMETERS FOR PRE-SCREENING
      iccn=0
      READ(5,*)HIRS,HIRS_LINE_THIN,HIRS_FOV_THIN,HIRS_DTLIM
      READ(5,*)MSU , MSU_LINE_THIN, MSU_FOV_THIN, MSU_DTLIM
      READ(5,*)SSU , SSU_LINE_THIN, SSU_FOV_THIN, SSU_DTLIM
      READ(5,*)AMSUA,AMSUA_LINE_THIN,AMSUA_FOV_THIN,AMSUA_DTLIM
      READ(5,*)AMSUB,AMSUB_LINE_THIN,AMSUB_FOV_THIN,AMSUB_DTLIM
      READ(5,*)MHS,MHS_LINE_THIN,MHS_FOV_THIN,MHS_DTLIM
      READ(5,*)VTPR1,VTPR1_LINE_THIN,VTPR1_FOV_THIN,VTPR1_DTLIM
      READ(5,*)VTPR2,VTPR2_LINE_THIN,VTPR2_FOV_THIN,VTPR2_DTLIM
      READ(5,*)AIRS,AIRS_LINE_THIN,AIRS_FOV_THIN,AIRS_DTLIM
      READ(5,*)IRAS, IRAS_LINE_THIN,IRAS_FOV_THIN,IRAS_DTLIM
      READ(5,*)MWTS, MWTS_LINE_THIN,MWTS_FOV_THIN,MWTS_DTLIM
      READ(5,*)MWHS, MWHS_LINE_THIN,MWHS_FOV_THIN,MWHS_DTLIM
      READ(5,*)MWTS2, MWTS2_LINE_THIN,MWTS2_FOV_THIN,MWTS2_DTLIM
      READ(5,*)MWHS2, MWHS2_LINE_THIN,MWHS2_FOV_THIN,MWHS2_DTLIM

      
      print*,&
     'Pre-screening parameters: (on/off, ln_thin, fov_thin, delta_T)'
      print*,'HIRS  ',HIRS,HIRS_LINE_THIN,HIRS_FOV_THIN,HIRS_DTLIM
      print*,'MSU   ',MSU , MSU_LINE_THIN, MSU_FOV_THIN, MSU_DTLIM
      print*,'SSU   ',SSU , SSU_LINE_THIN, SSU_FOV_THIN, SSU_DTLIM
      print*,'AMSUA ',AMSUA,AMSUA_LINE_THIN,AMSUA_FOV_THIN,AMSUA_DTLIM
      print*,'AMSUB ',AMSUB,AMSUB_LINE_THIN,AMSUB_FOV_THIN,AMSUB_DTLIM
      print*,'MHS   ',MHS,MHS_LINE_THIN,MHS_FOV_THIN,MHS_DTLIM
      print*,'VTPR1 ',VTPR1,VTPR1_LINE_THIN,VTPR1_FOV_THIN,VTPR1_DTLIM
      print*,'VTPR2 ',VTPR2,VTPR2_LINE_THIN,VTPR2_FOV_THIN,VTPR2_DTLIM
      print*,'AIRS  ',AIRS,AIRS_LINE_THIN,AIRS_FOV_THIN,AIRS_DTLIM
      print*,'IRAS  ',IRAS, IRAS_LINE_THIN,IRAS_FOV_THIN,IRAS_DTLIM
      print*,'MWTS  ',MWTS, MWTS_LINE_THIN,MWTS_FOV_THIN,MWTS_DTLIM
      print*,'MWHS  ',MWHS, MWHS_LINE_THIN,MWHS_FOV_THIN,MWHS_DTLIM
      print*,'MWTS-2',MWTS2, MWTS2_LINE_THIN,MWTS2_FOV_THIN,MWTS2_DTLIM
      print*,'MWHS-2',MWHS2, MWHS2_LINE_THIN,MWHS2_FOV_THIN,MWHS2_DTLIM

      READ(5,*)NO_SATS,EX_THIN_AMSUA,EX_THIN_HIRS,(EX_SATS(I),I=1,NO_SATS)
!
      IF (NO_SATS > 0 )THEN
        PRINT * , ' increased thinning in amsua ',EX_THIN_AMSUA
        PRINT * , ' increased thinning in hirs ',EX_THIN_HIRS
        PRINT * , ' number of passive sats ',NO_SATS,' satid ',(EX_SATS(I),I=1,NO_SATS)
      ENDIF
      IUNIT=1
      OUNIT=2

      IF( AMSUA == 1 .OR. AMSUB == 1 .OR. MHS == 1 ) THEN

! Read antenna pattern correction coefficients

      CALL ANTENNA_READ(IRET)
      IF(IRET.NE.0) THEN
        PRINT *, 'error reading antenna correction coeffs'
        STOP 1
      ENDIF
      ENDIF

!* INITIALIZE CONSTANTS AND VARIABLES.
      n=0
      ict=0
      NGENC_REJ = 0
!

!* OPEN FILE CONTAINING ORIGINAL BUFR DATA.
      IRET=0 
      IRETO=0 
      CALL PBOPEN(OUNIT,'bufr.psc','w',IRET)
      CALL PBOPEN(IUNIT,'bufr.full','r',IRET)

      IF(IRET.EQ.-1) STOP 'open failed'
      IF(IRET.EQ.-2) STOP 'Invalid file name'
      IF(IRET.EQ.-3) STOP 'Invalid open mode specified'
!
!* READ BUFR MESSAGE.


300  CONTINUE
      IERR=0
      KBUFL=0
      IRET=0
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

      IF(IRET.EQ.-1) GO TO 400 

      N=N+1
!
!* EXPAND BUFR MESSAGE.

      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

      IF(KERR.NE.0) THEN
         PRINT*,'Error in BUS012: ',KERR
         PRINT*,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
         KERR=0
         GO TO 300
      END IF
!
      KEL = KELEM
      IF(KSUP(6)>1)THEN
        KEL=KVALS/KSUP(6)
        IF(KEL > KELEM) KEL=KELEM
      ENDIF

      IERR = 0
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
               KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)

      IF(IERR /= 0)THEN
        PRINT*, 'BUFREX error'
        CALL EXIT(2)
      ENDIF

      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR.NE.0) CALL EXIT(2)
!
      NPASS=0
!     print*,'input pack contains:',KSUP(6),' subs: len=',KEL

!     
!     LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
	LAST_SCAN = 0
	    
     DO IK=1,KSUP(6)
      ict=ict+1

     IDAIRS=999 
     IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+1))) IDAIRS=NINT( VALUES((IK-1)*KEL+1) )

     IF(IDAIRS.EQ.784 .and. VALUES((IK-1)*KEL+8).ne.3) THEN !AIRS DATA
!     print*,'** IN AIRS LOOP **'
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+1))) THEN
      ISAT=NINT( VALUES((IK-1)*KEL+1) )
      ELSE
      ISAT=999
      ENDIF
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+8))) THEN
      ISSI=NINT( VALUES((IK-1)*KEL+8) )
      ELSE
      ISSI=999
      ENDIF
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+30))) THEN
      IHOUR=NINT( VALUES((IK-1)*KEL+30) )
      ELSE
      IHOUR=999
      ENDIF
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+33))) THEN
      XLAT= BUFR_ROUND(VALUES((IK-1)*KEL+33))
      ELSE
      XLAT=999.
      ENDIF
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+34))) THEN
      XLON= BUFR_ROUND(VALUES((IK-1)*KEL+34))
      ELSE
      XLON=999.
      ENDIF
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+35))) THEN
      XZEN= VALUES((IK-1)*KEL+35)
      ELSE
      XZEN=999.
      ENDIF
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+37))) THEN
      IFOV= NINT( VALUES((IK-1)*KEL+37) )
      ELSE
      IFOV=999
      ENDIF
      IF (BUFR_VALID_DATA(VALUES((IK-1)*KEL+3))) THEN
      LINE= NINT( VALUES((IK-1)*KEL+3) )
      ELSE
      LINE=999
      ENDIF
     !ELSE IF(VALUES((IK-1)*KEL+1).EQ.38 .and. VALUES((IK-1)*KEL+3).eq.520) THEN ! FY3A DATA
!     ELSE IF(VALUES((IK-1)*KEL+1).EQ.38 .and. (VALUES((IK-1)*KEL+3).eq.520 &
     ELSE IF((VALUES((IK-1)*KEL+3).eq.520 .or. VALUES((IK-1)*KEL+3).eq.521 &
             .or. VALUES((IK-1)*KEL+3).eq.522)) THEN ! FY3A DATA

      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+3)))THEN
        ISAT=NINT(max(0._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+3)) ))
      ELSE
        ISAT=999
      ENDIF
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+4)))THEN
        ISSI=NINT(max(-1._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+4)) ))
      ELSE
        ISSI=999
      ENDIF
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+1)))THEN
        IGENC=NINT( VALUES((IK-1)*KEL+1))
      ELSE
        IGENC=999
      ENDIF
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+11)))THEN
        IHOUR=NINT(max(-1._JPRD,min(24._JPRD,VALUES((IK-1)*KEL+11)) ))
      ELSE
        IHOUR=999
      ENDIF
      XLAT=BUFR_ROUND(VALUES((IK-1)*KEL+14))
      XLON=BUFR_ROUND(VALUES((IK-1)*KEL+15))
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+7)))THEN
        IFOV=NINT(max(-1._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+7)) ))
      ELSE
        IFOV=999
      ENDIF
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+18)))THEN
        XZEN=max(-1._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+18)) )
      ELSE
        XZEN=999._JPRD
      ENDIF
      XALT= VALUES((IK-1)*KEL+16)
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+6)))THEN
        LINE=NINT(max(-1._JPRD,min(1000001._JPRD,VALUES((IK-1)*KEL+6)) ))
      ELSE
        LINE=-1
      ENDIF

     ELSE  !Atovs

!     print*,'** IN ATOV LOOP **'
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+7)))THEN
        ISAT=NINT(max(0._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+7)) ))
      ELSE
        ISAT=999
      ENDIF
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+8)))THEN
        ISSI=NINT(max(-1._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+8)) ))
      ELSE
        ISSI=999
      ENDIF
! Fix for too large values of VALUES
      IF(VALUES((IK-1)*KEL+2) > 1.0E9_JPRD) THEN
        IGENC=255
      ELSE
        IGENC=NINT( VALUES((IK-1)*KEL+2))
      ENDIF

      ! Make sure NOAA-18 MHS is coded as MHS not AMSU-B
      IF(ISSI == 4 .AND. ISAT == 209)THEN    
        VALUES((IK-1)*KEL+8) = 11
        ISSI = 11
      ENDIF
 
      ! Make sure NOAA-19 MHS is coded as MHS not AMSU-B
      IF(ISSI == 4 .AND. ISAT == 223)THEN    
        VALUES((IK-1)*KEL+8) = 11            
        ISSI = 11
      ENDIF

      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+19)))THEN
        IHOUR=NINT(max(-1._JPRD,min(24._JPRD,VALUES((IK-1)*KEL+19)) ))
      ELSE
        IHOUR=999
      ENDIF
      XLAT=BUFR_ROUND(VALUES((IK-1)*KEL+22))
      XLON=BUFR_ROUND(VALUES((IK-1)*KEL+23))
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+12)))THEN
        IFOV=NINT(max(-1._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+12)) ))
      ELSE
        IFOV=999
      ENDIF
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+25)))THEN
        XZEN=max(-1000._JPRD,min(1000._JPRD,VALUES((IK-1)*KEL+25)) )
      ELSE
        XZEN=999._JPRD
      ENDIF
      XALT= VALUES((IK-1)*KEL+24)
      IF(BUFR_VALID_DATA(VALUES((IK-1)*KEL+11)))THEN
        LINE=NINT(max(-1._JPRD,min(1000001._JPRD,VALUES((IK-1)*KEL+11)) ))
      ELSE
        LINE=-1._JPRD
      ENDIF
    ENDIF
      
      IF(XLAT.GT. 90. .OR. XLAT.LT. -90. .OR.&
         XLON.GT.180. .OR. XLON.LT.-180. .OR.&
         IFOV.GT. 98  .OR. IFOV.LT. -98  .OR.&
         XZEN.GT. 68  .OR. XZEN.LT.   0  .OR.&
         LINE.GT.100000 .OR. LINE.LT.0) THEN
         PRINT*,'REJECTING:',ISAT,XLAT,XLON,ISSI,IFOV,LINE,ISAT,XZEN
 
         ISSI=999
      ENDIF

      ! Check generating centre ok
      IF(ALL(IGENC /= (/ 2,    & ! Melbourne
                        34,    & ! Tokio
                     38,39,    & ! Beijing
                        40,    & ! Seoul
                        69,    & ! Wellington
                        74,    & ! Met.Office
                        98,    & ! ECMWF
                       110,    & ! Hong Kong
                       160,    & ! NESDIS
                       254  /) & ! EUMETSAT
         ))THEN
         IF(NGENC_REJ > 0)THEN
           IF(ALL( IGENC /= IGENC_REJ(1:NGENC_REJ) )) THEN
             NGENC_REJ = NGENC_REJ + 1
             IF( NGENC_REJ <= SIZE(IGENC_REJ) ) THEN
               IGENC_REJ(NGENC_REJ) = IGENC
             ELSE
               NGENC_REJ = NGENC_REJ - 1
             ENDIF
             PRINT*,'REJECTING centre:',IGENC
           ENDIF
         ELSE
           NGENC_REJ = 1
           IGENC_REJ(NGENC_REJ) = IGENC
           PRINT*,'REJECTING centre:',IGENC
         ENDIF
         ISSI=999
      ENDIF

!    IF(IFOV == 0 )PRINT*,'REJECTING: zero ifov ',ISAT,XLAT,XLON,ISSI,IFOV,LINE,ISAT,XZEN
     IF(IFOV == 0 )ISSI = 999
!  ears
     IF(KSEC1(7) == 155 ) THEN
          IF ( ISSI < 3   ) ISSI=999
          IF ( ISSI > 4 .AND. ISSI /= 11  ) ISSI=999
     ENDIF

      IOK=1

!  if aqua fix channels index

        zdate= (VALUES((IK-1)*KEL+16) - 2000.)* 1000000. + VALUES((IK-1)*KEL+17)*10000. &
             + VALUES((IK-1)*KEL+18)* 100. + VALUES((IK-1)*KEL+19)

!  fix of bad bufr data chan position

      IF(VALUES((IK-1)*KEL+7) == 784 .and. VALUES((IK-1)*KEL+8).eq.3) THEN
        IF(ZDATE < 3062612)THEN

          DO I = 1,15
            VALUES((IK-1)*KEL+(I-1)*6+38) = 27+I
          ENDDO

        ENDIF
      ENDIF

      IF(HIRS.EQ.1.AND.ISSI.EQ.0)THEN  !HIRS DATA

         IOK=1 

         XQC =VALUES((IK-1)*KEL+15)
         
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
         LINE=NINT( VALUES((IK-1)*KEL+11) )

! extra thinning for no active sats

         EXT =1

          DO I = 1,NO_SATS
           IF(EX_SATS(I) == ISAT ) EXT =EX_THIN_HIRS
!          IF(EX_SATS(I) == ISAT )print * , 'increase thinning hirs ',ISAT,EX_THIN_HIRS
          ENDDO
        
         HIRS_LINE_THIN_U = HIRS_LINE_THIN * EXT
         HIRS_FOV_THIN_U = HIRS_FOV_THIN * EXT

          IF(MOD(LINE,HIRS_LINE_THIN_U).EQ.0 .AND.&
             MOD(IFOV,HIRS_FOV_THIN_U ).EQ.0) IOK=0

!        DELETE CALIBRATION LINES 

         IF( XQC .GT. 8. .and. XQC .LE. 64. ) IOK=1

! set out of range channels to missing
       ICHAN=19
          DO I=1,19
              IX=(IK-1)*KEL+43 +(I-1)*6
            IF(BUFR_VALID_DATA(VALUES(IX)))THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad hirs rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .LT.100. ) print * ,' bad hirs rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND 
              IF(VALUES(IX) .LT.100. ) VALUES(IX)=RVIND 
            ENDIF
           IF(BUFR_MISSING_DATA(VALUES(IX)))ICHAN=ICHAN-1
          ENDDO
       IF(ICHAN .NE. 19)IOK=1
       !  IF(ICHAN .NE. 19)print * ,' all rej hirs',isat,ichan

      ELSE IF (MSU.EQ.1.AND.ISSI.EQ.1)THEN !MSU DATA

         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
     
	 LINE=NINT( VALUES((IK-1)*KEL+11) )
         IF(MOD(LINE,MSU_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,MSU_FOV_THIN).EQ.0)THEN
         IOK=0

          DO I=1,4
              IX=(IK-1)*KEL+43 +(I-1)*6
            IF(BUFR_VALID_DATA(VALUES(IX)))THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad msu rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .LT.100. ) print * ,' bad msu rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT.100. ) VALUES(IX)=RVIND
             ENDIF
          IF(BUFR_MISSING_DATA(VALUES(IX)) .AND.   I == 1)IOK=1
          ENDDO
         ! IF(IOK == 1)print * ,'msu  rej ',isat
         ENDIF

      ELSE IF (SSU.EQ.1.AND.ISSI.EQ.2)THEN !SSU DATA

         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
         LINE=NINT( VALUES((IK-1)*KEL+11) )
         IF(MOD(LINE,SSU_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,SSU_FOV_THIN).EQ.0)THEN
         IOK=0

          DO I=1,3 
              IX=(IK-1)*KEL+43 +(I-1)*6
            IF(BUFR_VALID_DATA(VALUES(IX)))THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad ssu rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .LT.100. ) print * ,' bad ssu rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT.100. ) VALUES(IX)=RVIND
             ENDIF
          IF(BUFR_MISSING_DATA(VALUES(IX)) .AND.   I == 1)IOK=1
          ! IF(IOK == 1)print * ,'ssu   rej ',isat
          ENDDO

         ENDIF

      ELSE IF(IRAS.EQ.1.AND.ISSI.EQ.933)THEN  !FY3A IRAS

        IOK=1

        IFOV=NINT( VALUES((IK-1)*KEL+7) )
        LINE=NINT( VALUES((IK-1)*KEL+6) )

        IF(MOD(LINE,IRAS_LINE_THIN).EQ.0 .AND.&
           MOD(IFOV,IRAS_FOV_THIN ).EQ.0) IOK=0

! set out-of-range channels to missing

         ICHAN=20
         DO I=1,20
           IX=(IK-1)*KEL+22 +(I-1)*4 + 4
           IF(BUFR_VALID_DATA(VALUES(IX)))THEN
             IF(VALUES(IX) .GT.350. ) print * ,' bad iras rad sensor chan ',ISSI,I,VALUES(IX)
             IF(VALUES(IX) .LT.100. ) print * ,' bad iras rad sensor chan ',ISSI,I,VALUES(IX)
             IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
             IF(VALUES(IX) .LT.100. ) VALUES(IX)=RVIND
           ENDIF

           IF(BUFR_MISSING_DATA(VALUES(IX)).AND.   I == 10)IOK=1
           IF(BUFR_MISSING_DATA(VALUES(IX)))ICHAN=ICHAN-1
         ENDDO
         ! Check that the expected number of channels are there
         IF(ICHAN .NE. 20)IOK=1
       !  IF(ICHAN .NE. 19)print * ,' all rej hirs',isat,ichan

      ELSE IF (MWTS.EQ.1.AND.ISSI.EQ.934)THEN !FY3A MWTS DATA

         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+7) )

         LINE=NINT( VALUES((IK-1)*KEL+6) )
         IF(MOD(LINE,MSU_LINE_THIN).EQ.0.AND.&
           MOD(IFOV,MSU_FOV_THIN).EQ.0)THEN
           IOK=0

           DO I=1,4
             IX=(IK-1)*KEL+22 +(I-1)*4+4
             IF(BUFR_VALID_DATA(VALUES(IX)))THEN
               IF(VALUES(IX) .GT.350. ) print * ,' bad mwts rad sensor chan ',ISSI,I,VALUES(IX)
               IF(VALUES(IX) .LT.100. ) print * ,' bad mwts rad sensor chan ',ISSI,I,VALUES(IX)
               IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
               IF(VALUES(IX) .LT.100. ) VALUES(IX)=RVIND
             ENDIF
             IF(BUFR_MISSING_DATA(VALUES(IX)) .AND.   I == 1)IOK=1
           ENDDO
         ENDIF

      ELSE IF (MWHS.EQ.1.AND.ISSI.EQ.936)THEN !FY3A MWHS DATA

         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+7) )
         LINE=NINT( VALUES((IK-1)*KEL+6) )

         IF(MOD(LINE,MWHS_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,MWHS_FOV_THIN).EQ.0)THEN
         IOK=0

          DO I=1,5
              IX=(IK-1)*KEL+22 +(I-1)*4+4
            IF(BUFR_VALID_DATA(VALUES(IX)))THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad mwhs rad sensor chan ',ISSI,I,VALUES(IX)
              IF(VALUES(IX) .LT. 85. ) print * ,' bad mwhs rad sensor chan ',ISSI,I,VALUES(IX)
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT. 85. ) VALUES(IX)=RVIND
             ENDIF
          IF(BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 1)IOK=1
          ENDDO

         ENDIF

      ELSE IF (MWTS2.EQ.1.AND.ISSI.EQ.954)THEN !MWTS-2 DATA

         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+7) )

         LINE=NINT( VALUES((IK-1)*KEL+6) )
         IF(MOD(LINE,MWTS2_LINE_THIN).EQ.0.AND.&
           MOD(IFOV,MWTS2_FOV_THIN).EQ.0)THEN
           IOK=0

           DO I=1,13
             IX=(IK-1)*KEL+22 +(I-1)*4+4
             IF(BUFR_VALID_DATA(VALUES(IX)))THEN
               IF(VALUES(IX) .GT.400. ) print * ,' bad mwts-2 rad sensor chan ',ISSI,I,VALUES(IX)
               IF(VALUES(IX) .LT. 50. ) print * ,' bad mwts-2 rad sensor chan ',ISSI,I,VALUES(IX)
               IF(VALUES(IX) .GT.400. ) VALUES(IX)=RVIND
               IF(VALUES(IX) .LT. 50. ) VALUES(IX)=RVIND
             ENDIF
             IF(BUFR_MISSING_DATA(VALUES(IX)) .AND.   I == 1)IOK=1
           ENDDO
         ENDIF

      ELSE IF (MWHS2.EQ.1.AND.ISSI.EQ.953)THEN ! MWHS-2 data

         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+7) )
         LINE=NINT( VALUES((IK-1)*KEL+6) )

         IF(MOD(LINE,MWHS2_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,MWHS2_FOV_THIN).EQ.0)THEN
         IOK=0

          DO I=1,15
              IX=(IK-1)*KEL+22 +(I-1)*4+4
            IF(BUFR_VALID_DATA(VALUES(IX)))THEN
              IF(VALUES(IX) .GT.400. ) print * ,' bad mwhs-2 rad sensor chan ',ISSI,I,VALUES(IX)
              IF(VALUES(IX) .LT. 50. ) print * ,' bad mwhs-2 rad sensor chan ',ISSI,I,VALUES(IX)
              IF(VALUES(IX) .GT.400. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT. 50. ) VALUES(IX)=RVIND
             ENDIF
          IF(BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 1)IOK=1
          ENDDO

         ENDIF

      ELSE IF (AMSUA.EQ.1.AND.ISSI.EQ.3)THEN !AMSU-A DATA
         
         IOK=1
	  
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
         LINE=NINT( VALUES((IK-1)*KEL+11) ) 
	 

! extra thinning for no active sats

         EXT =1

          DO I = 1,NO_SATS
           IF(EX_SATS(I) == ISAT ) EXT = EX_THIN_AMSUA
!          IF(EX_SATS(I) == ISAT )print * ,' increasing noaa  amsu' ,I ,EX_SATS(I),ISAT
          ENDDO
        
          AMSUA_LINE_THIN_U = AMSUA_LINE_THIN * EXT

          AMSUA_FOV_THIN_U = AMSUA_FOV_THIN * EXT

        IF(MOD(LINE,AMSUA_LINE_THIN_U).EQ.0 .AND.&
             MOD(IFOV,AMSUA_FOV_THIN_U ).EQ.0) THEN 
          IOK=0


          LHAS_ANTCOR= BUFR_VALID_DATA(VALUES((IK-1)*KEL+10))

          DO I=1,15
             IX=(IK-1)*KEL+43 +(I-1)*6

             IF( BUFR_VALID_DATA(VALUES(IX)) )THEN
               IF(VALUES(IX) .LE. 380. .AND. VALUES(IX) .GE. 55.)THEN
!               Apply AMSU-A antenna correction (AQUA, METOP)
                 IF((ISAT.EQ.784 .OR. ISAT.EQ.4) .AND. .NOT. LHAS_ANTCOR) THEN
                   CALL ANTENNA_CORRECT(ISAT,ISSI,I,IFOV,VALUES(IX),IERR)
                   IF (IERR .NE. 0) THEN
                     PRINT *, 'failed to apply amsu-a antenna pattern correction', ISSI,I,VALUES(IX)
                     STOP 1
                   ENDIF
                   VALUES((IK-1)*KEL+10) = antcor_version
                 ENDIF
               ENDIF

               IF(VALUES(IX) .GT.350. .OR. VALUES(IX) .LT. 85.)THEN
                 print * ,' bad amsua rad sensor chan ',ISSI,I,VALUES(IX) 
                 IOK=1
               ENDIF

             ENDIF
             IF( BUFR_MISSING_DATA(VALUES(IX)) .AND. I ==  3)IOK=1
          ENDDO
	  
        ENDIF

        
      ELSE IF (AMSUB.EQ.1.AND.ISSI.EQ.4)THEN !AMSU-B DATA
         
         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
         LINE=NINT( VALUES((IK-1)*KEL+11) ) 

         IF(MOD(LINE,AMSUB_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,AMSUB_FOV_THIN).EQ.0)THEN
         IOK=0

          DO I=1,5
              IX=(IK-1)*KEL+43 +(I-1)*6
            IF(BUFR_VALID_DATA(VALUES(IX)))THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad amsub rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .LT. 85. ) print * ,' bad amsub rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT. 85. ) VALUES(IX)=RVIND
             ENDIF
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND.   I == 1)IOK=1
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND.   I == 2)IOK=1
          ENDDO

          ! IF(IOK == 1)print * ,'amsub rej ',isat
         ENDIF

        
      ELSE IF (MHS.EQ.1.AND.ISSI.EQ.11)THEN !MHS DATA
         
         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
         LINE=NINT( VALUES((IK-1)*KEL+11) ) 

         IF(MOD(LINE,MHS_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,MHS_FOV_THIN).EQ.0)THEN
         IOK=0

          LHAS_ANTCOR=BUFR_VALID_DATA(VALUES((IK-1)*KEL+10))

          DO I=1,5
            IX=(IK-1)*KEL+43 +(I-1)*6

! apply METOP/MHS antenna pattern correction

            IF(ISAT.EQ.4  .AND. .NOT. LHAS_ANTCOR ) THEN
              CALL ANTENNA_CORRECT(ISAT,ISSI,I,IFOV,VALUES(IX),IERR)
              IF (IERR .NE. 0) THEN
                PRINT *, 'failed to apply metop/mhs antenna pattern correction', ISSI,I,VALUES(IX)
                STOP 1
              ENDIF
              VALUES((IK-1)*KEL+10) = antcor_version

            ENDIF

            IF( BUFR_VALID_DATA(VALUES(IX)) )THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad mhs rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .LT. 85. ) print * ,' bad mhs rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT. 85. ) VALUES(IX)=RVIND
             ENDIF
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 1)IOK=1
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 2)IOK=1
          ENDDO

          ! IF(IOK == 1)print * ,'mhs rej ',isat
         ENDIF

       ELSE IF (VTPR1.EQ.1.AND.ISSI.EQ.7)THEN !VTPR1  DATA
         
         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
         LINE=NINT( VALUES((IK-1)*KEL+11) ) 
         IF(MOD(LINE,VTPR1_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,VTPR1_FOV_THIN).EQ.0)THEN
         IOK=0

          DO I=1,7
              IX=(IK-1)*KEL+43 +(I-1)*6
            IF( BUFR_VALID_DATA(VALUES(IX)) )THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad vtpr1 rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .LT. 85. ) print * ,' bad vtpr1 rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT. 85. ) VALUES(IX)=RVIND
             ENDIF
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 1)IOK=1
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 2)IOK=1
          ENDDO

          ! IF(IOK == 1)print * ,'vtpr1 rej ',isat
         ENDIF

      ELSE IF (VTPR2.EQ.1.AND.ISSI.EQ.8)THEN !VTPR2  DATA
         
         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+12) )
         LINE=NINT( VALUES((IK-1)*KEL+11) ) 
         IF(MOD(LINE,VTPR2_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,VTPR2_FOV_THIN).EQ.0)THEN
         IOK=0

          DO I=8,14
              IX=(IK-1)*KEL+43 +(I-1)*6
            IF( BUFR_VALID_DATA(VALUES(IX)) )THEN
              IF(VALUES(IX) .GT.350. ) print * ,' bad vtpr2 rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .LT. 85. ) print * ,' bad vtpr2 rad sensor chan ',ISSI,I,VALUES(IX) 
              IF(VALUES(IX) .GT.350. ) VALUES(IX)=RVIND
              IF(VALUES(IX) .LT. 85. ) VALUES(IX)=RVIND
             ENDIF
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 1)IOK=1
          IF( BUFR_MISSING_DATA(VALUES(IX)) .AND. I == 2)IOK=1
          ENDDO

          ! IF(IOK == 1)print * ,'vtpr2 rej ',isat
         ENDIF

      ELSE IF (AIRS.EQ.1.AND.ISSI.EQ.10)THEN !AIRS DATA
         IOK=1
         IFOV=NINT( VALUES((IK-1)*KEL+37) )
         LINE=NINT( VALUES((IK-1)*KEL+3) )
!        print*,'*** found AIRS data ***',IFOV,LINE

         IF(MOD(LINE,AIRS_LINE_THIN).EQ.0.AND.&
         MOD(IFOV,AIRS_FOV_THIN).EQ.0)THEN
         IOK=0
         ENDIF

      ENDIF      

      IF(IHOUR.EQ.24) IOK=1 !reject funny time data

!  reject period when bufr switch occured

      IF(ZDATE >= 3062612 .and. ZDATE < 3062613                  &
       .and. VALUES((IK-1)*KEL+7) == 222 .and. VALUES((IK-1)*KEL+8).eq.3)IOK=1

      IF(ZDATE >= 3062612 .and. ZDATE < 3062613  .and. VALUES((IK-1)*KEL+7) == 222 &
              .and. VALUES((IK-1)*KEL+8).eq.3) &
                 PRINT *,' rej aqua amsua ',ZDATE ,VALUES((IK-1)*KEL+7),VALUES((IK-1)*KEL+8)
!  reject all missing airs

  IF(IDAIRS.EQ.784 .and. VALUES((IK-1)*KEL+8).ne.3) THEN !AIRS DATA
  iac=0

  do icc=1,300

     IF (VALUES( (IK-1)*KEL+42+(icc-1)*4)  .ge. 40.  .and.  &
         VALUES( (IK-1)*KEL+42+(icc-1)*4)  .le. 500. )iac=iac+1

!    IF ( (VALUES( (IK-1)*KEL+42+(icc-1)*4)  .lt. 40.  .or.  &
!        VALUES( (IK-1)*KEL+42+(icc-1)*4)  .ge. 500. ))      &
!       print *,xlat,xlon,VALUES( (IK-1)*KEL+39+(icc-1)*4),VALUES( (IK-1)*KEL+42+(icc-1)*4),iac

  enddo
   if( iac .ne. 300 .and. mod(iccn,500) == 0 ) print *,' airs bt   err ',xlat,xlon,iac,VALUES( (IK-1)*KEL+42)
   if( iac .ne. 300 ) iccn=iccn+1
   if( iac .ne. 300 ) iok=1          

  ENDIF



      IF(IOK.EQ.0)THEN


         NPASS=NPASS+1 
         DO IE=1,KEL
!  ears
            IF(KSEC1(7) == 155 )VALUES((IK-1)*KEL+11)=8000+VALUES((IK-1)*KEL+6)
            XVALUES((NPASS-1)*KEL+IE)=VALUES((IK-1)*KEL+IE)
         ENDDO
      ENDIF
      
      ENDDO   

      KSEC3(3)=NPASS
      KBUFL=JBUFL
      KDATA(1)=0
      KDATA(2)=0
      KDATA(3)=0
      IWLEN=0
      DO I=1,KTDEXL
       IF(KTDEXP(I).EQ.031001 .OR. KTDEXP(I).EQ.031002) THEN
       IWLEN=IWLEN+1
       KDATA(IWLEN)=NINT(XVALUES(I))
       ENDIF
      ENDDO

      IF(IWLEN.EQ.0) IWLEN=3

!     print*,'output pack contains:',NPASS,' subs: len=',KEL
!     print*,' '
!     print*,' count ',ict

      IF(NPASS.GT.0) THEN
      IRETO=IRETO+1
! ears
      IF(KSEC1(7) == 155 )THEN
         KSEC1(7) =55
      ENDIF  
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
                  KTDLEN,KTDLST,IWLEN,KDATA,KEL,&
                  KVALS,XVALUES,CVALS,KBUFL,KBUFR,KERR) 
      CALL PBWRITE(OUNIT,KBUFR,KBUFL*4,KRET)
      ENDIF
!

    GO TO 300
	
!     -----------------------------------------------------------------
!
 400     continue
         print*,'Number of messages    ',n,' IRET=',IRET
         print*,'Number of messages out',ireto            
         print*,'Number of messages airs missing all ',iccn
         print*,' end of pre screening'

      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(OUNIT,IRET)
!     
   STOP

END PROGRAM BUFR_SCREEN
