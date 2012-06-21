PROGRAM BUFR_SCREEN
USE PARKIND1  ,ONLY : JPIM     ,JPRB
  
      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input ssmi satellite data & convert to rad1c format     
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
!
      INTEGER(KIND=JPIM), PARAMETER :: JSUP   =     9, &
                              JSEC0  =     3, &
			      JSEC1  =    40, &
			      JSEC2  =    64, &
			      JSEC3  =     4, &
                              JSEC4  =     2, &
			      JELEM  = 20000, &
			      JSUBS  =   400, &
			      JCVAL  =   150, &
			      JBUFL  =  8192, &
                              JBPW   =    32, &
			      JTAB   =  1000, &
			      JCTAB  =   120, &
			      JCTST  =  1800, &
			      JCTEXT =  1200, &
                              JWORK  = 80000, &
			      JKEY   =    46, &
			      JBYTE  = 80000

!     INTEGER_M, PARAMETER :: KELEM =   153
      INTEGER(KIND=JPIM), PARAMETER :: KELEM = 20000
      INTEGER(KIND=JPIM), PARAMETER :: KVALS = 80000
      INTEGER(KIND=JPIM), PARAMETER :: KDLEN =     3
 
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: ikey(46)      
      INTEGER(KIND=JPIM) :: zlon1,zlon2,zlat1,zlat2
      INTEGER(KIND=JPIM) :: KBUFFS(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSUPS(JSUP) 
      INTEGER(KIND=JPIM) :: KSEC2S(JSEC2),KSEC0S(JSEC0),KSEC1S(JSEC1),KSEC4S(JSEC4)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4),KSEC3S(JSEC3)
      INTEGER(KIND=JPIM) :: KEY  (JKEY),KREQ(2)

      REAL(KIND=JPRB) :: VALUES(KVALS),XVALUESS(KVALS),XVALUES(KVALS),VALUE(KVALS),VALS(KVALS),RQV(KELEM),VALUESS(KVALS)
      
      INTEGER(KIND=JPIM) :: KTDLST(JELEM),KTDEXP(JELEM),KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KTDLSTS(JELEM)
      INTEGER(KIND=JPIM) :: KDATA(KDLEN),KBOXR(JELEM*4)
      INTEGER(KIND=JPIM) :: IPOS(20),XALT,ICHAN
      INTEGER(KIND=JPIM) :: KVALSS                       
      
      
      INTEGER(KIND=JPIM) :: SSMI,SSMI_LINE_THIN,SSMI_FOV_THIN,SSMI_DTLIM,&
                   MSU,MSU_LINE_THIN,MSU_FOV_THIN,MSU_DTLIM,&
                   SSU,SSU_LINE_THIN,SSU_FOV_THIN,SSU_DTLIM,&
                   AMSUA,AMSUA_LINE_THIN,AMSUA_FOV_THIN,AMSUA_DTLIM,&
                   AMSUB,AMSUB_LINE_THIN,AMSUB_FOV_THIN,AMSUB_DTLIM
     
      INTEGER(KIND=JPIM) :: IUNIT, OUNIT, NVIND, N, IRET, IERR, KBUFL,KBUFLS, KERR, KEL,KELS, KTDLEN,KTDLENS, KTDEXL, NPASS, IK
      INTEGER(KIND=JPIM) :: ISAT, ISSI, IHOUR, IFOV, LINE, IOK, IE, IWLEN, KRET, I ,IX,ISUF
      
      
      REAL(KIND=JPRB) :: RVIND, EPS, XLAT, XLON, XOB8, XQC, XANG, GLAT, GLON, SKINTOB, TCWVOB, RTX, XMISS


      INTEGER(KIND=JPIM) :: LAST_SCAN, LAST_IORB, LAST_IFOV, IORBIT ,ICT,IREAD
      REAL(KIND=JPRB)    :: LAST_XLON

      CHARACTER*64 CNAMES(KELEM),CBOXN(JELEM*4),CNAMESS(KELEM)
      CHARACTER*24 CUNITS(KELEM),CBOXU(JELEM*4),CUNITSS(KELEM)
      CHARACTER*80 CVALSS(KVALS),CVALS(KVALS),CVAL(KVALS)
                                                                       
!     ------------------------------------------------------------------
!  SET PARAMETERS FOR PRE-SCREENING
      IREAD = 0
      SSMI_LINE_THIN = 5
      SSMI_FOV_THIN  = 5
      SSMI_DTLIM    = 100
      READ(5,*)SSMI_LINE_THIN,SSMI_FOV_THIN,SSMI_DTLIM
      print*,&
     'Pre-screening parameters: (on/off, ln_thin, fov_thin, delta_T)'
      print*,'SSMI  ', SSMI_LINE_THIN,SSMI_FOV_THIN,SSMI_DTLIM
      IUNIT = 1
      OUNIT = 2

!* INITIALIZE CONSTANTS AND VARIABLES.
      RVIND = 1.7E+38
      XMISS = 1.0E+38
      nvind = 2147483647
      eps = 10.E-10
      n   = 0
      ict = 0


!* OPEN FILE CONTAINING ORIGINAL BUFR DATA.
      IRET = 0 
      CALL PBOPEN (OUNIT,'ssmibufr.psc' ,'w',IRET)
      CALL PBOPEN (IUNIT,'ssmibufr.full','r',IRET)

      IF(IRET == -1) STOP 'open failed'
      IF(IRET == -2) STOP 'Invalid file name'
      IF(IRET == -3) STOP 'Invalid open mode specified'

!* READ BUFR MESSAGE.


300   CONTINUE
      IERR  = 0
      KBUFL = 0
      IRET  = 0
      CALL PBBUFR (IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

      IF(IRET == -1) GO TO 400 

      N = N + 1

!* EXPAND BUFR MESSAGE.

      CALL BUS012 (KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

      IF (KERR /= 0) THEN
         PRINT*,'Error in BUS012: ',KERR
         PRINT*,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
         KERR = 0
         GO TO 300

      END IF

      IF (KSUP(6) > 1) THEN
         KEL = JWORK / KSUP (6)
         CALL BUFREX (KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
                      KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
      ELSE 
         KEL = KELEM
         CALL BUFREX (KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2,KSEC3,KSEC4,&
                      KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
      ENDIF

      CALL BUSEL (KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF (KERR /= 0) CALL EXIT (2)

      NPASS = 0
!     print*,'input pack contains:',KSUP(6),' subs: len=',KEL

     
!     LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
	LAST_SCAN = 0
	    
     DO IK=1,KSUP(6)
      ict=ict+1

      if (ict == 1 ) print *,(VALUES(i),i=1,30)
      
      ISAT  = NINT (MIN (1000.0D+00, VALUES((IK-1)*KEL+1)))
      ISAT  = NINT (MAX (   0.0D+00, VALUES((IK-1)*KEL+1)))
      IHOUR = NINT (MIN (1000.0D+00, VALUES((IK-1)*KEL+8)))
      IHOUR = NINT (MAX (  -1.0D+00, VALUES((IK-1)*KEL+8)))
      
      XLAT = VALUES ((IK-1)*KEL+11)
      XLON = VALUES ((IK-1)*KEL+12)
      
      IFOV = NINT (MIN (  1000.0D+00, VALUES ((IK-1)*KEL+4)))
      IFOV = NINT (MAX (    -1.0D+00, VALUES ((IK-1)*KEL+4)))
      LINE = NINT (MIN (100001.0D+00, VALUES ((IK-1)*KEL+3)))
      LINE = NINT (MAX (    -1.0D+00, VALUES ((IK-1)*KEL+3)))
      
      ISUF = VALUES ((IK-1)*KEL+24)
      ISSI = 0
      
      IF(XLAT > 90.0 .OR. XLAT < -90.0 .OR. XLON > 180.0  .OR. XLON < -180.0 .OR.&
         IFOV > 90   .OR. IFOV < -90   .OR. LINE > 100000 .OR. LINE < 0) THEN
         PRINT*,'REJECTING:',XLAT,XLON,ISSI,IFOV,LINE,ISAT
         ISSI=999
      ENDIF
      IF (ISUF /= 5) ISSI=999

      IOK = 1

      IF(ISSI == 0) THEN  !SSMI DATA
         IOK = 1 
         
         IFOV = NINT (VALUES ((IK-1)*KEL+4))
         LINE = NINT (VALUES ((IK-1)*KEL+3))

          IF (MOD (LINE,SSMI_LINE_THIN) == 0 .AND.&
              MOD (IFOV,SSMI_FOV_THIN ) == 0) IOK = 0

! set out of range channels to missing
         ICHAN = 7  
 
          DO I = 1, 7  
             IX = (IK-1)*KEL+15 +(I-1)
             IF (VALUES(IX) < XMISS) THEN
                IF (VALUES (IX) > 350.0) print * ,' bad SSMI rad sensor chan ',ISSI,I,VALUES(IX) 
                IF (VALUES (IX) <  50.0) print * ,' bad SSMI rad sensor chan ',ISSI,I,VALUES(IX) 
                IF (VALUES (IX) > 350.0) VALUES (IX) = RVIND 
                IF (VALUES (IX) <  50.0) VALUES (IX) = RVIND 
             ENDIF
             IF (VALUES (IX) >= XMISS) ICHAN = ICHAN - 1
          ENDDO
          IF(ICHAN /= 7 ) IOK = 1
       !  IF(ICHAN .NE. 19)print * ,' all rej SSMI',isat,ichan
      ENDIF      

      IF (IHOUR == 24) IOK = 1 !reject funny time data

      IF (IOK == 0) THEN
         NPASS = NPASS + 1 
	 
         IF (IREAD == 0) THEN
	     OPEN (40, FILE = 'ssmi_tovs1c_buf', FORM = 'UNFORMATTED')
	     READ (40) KBUFLS,KBUFFS,KSUPS,&
	             & KSEC0S,KSEC1S,KSEC2S,KSEC3S,KSEC4S, &
                     & KELS,CNAMESS,CUNITSS,KVALSS,VALUESS,&
	             & CVALSS,KTDLENS,KTDLSTS,KTDEXL,KTDEXP
             CLOSE (40)
	     IREAD = 1
         ENDIF		     

         DO IE=1,KELS
            VALUESS((IK-1)*KELS+IE)=VALUESS(IE)
         ENDDO
	 
       VALUESS((IK-1)*KELS+7)=VALUES((IK-1)*KEL+1)
       VALUESS((IK-1)*KELS+9)=VALUES((IK-1)*KEL+2)
       VALUESS((IK-1)*KELS+11)=VALUES((IK-1)*KEL+3)
       VALUESS((IK-1)*KELS+25)=0                   
       VALUESS((IK-1)*KELS+26)=0                   
       VALUESS((IK-1)*KELS+27)=0                   
       VALUESS((IK-1)*KELS+28)=0                   
       VALUESS((IK-1)*KELS+8)=6                    
       VALUESS((IK-1)*KELS+38)=1                    
       VALUESS((IK-1)*KELS+44)=2                    
       VALUESS((IK-1)*KELS+50)=3                    
       VALUESS((IK-1)*KELS+56)=4                    
       VALUESS((IK-1)*KELS+62)=5                    
       VALUESS((IK-1)*KELS+68)=6                    
       VALUESS((IK-1)*KELS+74)=7                    
       VALUESS((IK-1)*KELS+12)=VALUES((IK-1)*KEL+4)
    DO i=1,8
       VALUESS((IK-1)*KELS+15+i)=VALUES((IK-1)*KEL+4+i)
    enddo
       VALUESS((IK-1)*KELS+43)=VALUES((IK-1)*KEL+15)
       VALUESS((IK-1)*KELS+49)=VALUES((IK-1)*KEL+16)
       VALUESS((IK-1)*KELS+55)=VALUES((IK-1)*KEL+17)
       VALUESS((IK-1)*KELS+61)=VALUES((IK-1)*KEL+18)
       VALUESS((IK-1)*KELS+67)=VALUES((IK-1)*KEL+19)
       VALUESS((IK-1)*KELS+73)=VALUES((IK-1)*KEL+20)
       VALUESS((IK-1)*KELS+79)=VALUES((IK-1)*KEL+21)
       do i=80,150
       VALUESS((IK-1)*KELS+i)=VALUESS(13)
       enddo

!     print * ,' satid ',(IK-1)*KELS+1,(IK-1)*KEL+7,(VALUES((IK-1)*KEL+I),I=1,1)
         DO IE=1,KELS
            XVALUESS((NPASS-1)*KELS+IE)=VALUESS((IK-1)*KELS+IE)
         ENDDO
    if(npass == 1)then
!          6. pack bufr message back into bufr.
               !--------------------------------
      ikey(1)=24
      ikey(2)=2
      ikey(3)=ksec1s(7)
      ikey(4)=VALUESS((IK-1)*KELS+16)
      ikey(5)=VALUESS((IK-1)*KELS+17)
      ikey(6)=VALUESS((IK-1)*KELS+18)
      ikey(7)=VALUESS((IK-1)*KELS+19)
      ikey(8)=VALUESS((IK-1)*KELS+20)
      ikey(9)=0
      zlon1=-180.
      zlon2=180.
      zlat1=90.
      zlat2=-90.
      ikey(10)=nint( zlon1* 100000.) + 18000000
      ikey(11)=nint( zlat1* 100000.) +  9000000
      ikey(12)=nint( zlon1* 100000.) + 18000000
      ikey(13)=nint( zlat1* 100000.) +  9000000
      ikey(15)=nint(values(1))
 
      do  i =1,9
      ikey(15+i )=ichar('1')
      enddo
      ikey(26)=VALUESS((IK-1)*KELS+18)
      ikey(30)=VALUESS((IK-1)*KELS+18)
      ikey(27)=VALUESS((IK-1)*KELS+19)
      ikey(31)=VALUESS((IK-1)*KELS+19)
      ikey(28)=VALUESS((IK-1)*KELS+20)
      ikey(32)=VALUESS((IK-1)*KELS+20)
      ikey(29)=0
      ikey(33)=0
      ikey(46)=70
 
!           2.3         insert key into section 2

      ksec2(1) = 52
    endif


         
      ENDIF
      
      ENDDO   

      KSEC3(3)=NPASS
      KSEC1(6)=3     
      KSEC1(7)=55    
      KSEC1(8)=1    
      KSEC1(15)=6    
      KBUFL=JBUFL
      KDATA(1)=0
      KDATA(2)=0
      KDATA(3)=0
      ikey(14)=npass
      call bupkey(ikey,ksec1s,ksec2s,ierr)
      IWLEN=4
!     print*,'output pack contains:',NPASS,' subs: len=',KEL
!     print*,' '
!     print*,' count ',ict

      IF(NPASS.GT.0) THEN
!     print*,'atovs               :',NPASS,' subs: len=',KELS

      CALL BUFREN( KSEC0,KSEC1,KSEC2S,KSEC3,KSEC4S,&
                  KTDLENS,KTDLSTS,KDLEN,KDATA,KELS,&
                  KVALSS,XVALUESS,CVALSS,KBUFL,KBUFR,KERR) 
      IF (KERR /= 0) THEN
        print*,'BUFR_SCREEN: Call to BUFREN failed.'
        CALL EXIT (2)
      ENDIF
      CALL PBWRITE(OUNIT,KBUFR,KBUFL*IWLEN,KRET)
      ENDIF

    GO TO 300

!     -----------------------------------------------------------------
 400     print*,'Number of messages    ',n,' IRET=',IRET
         print*,' end of pre screening'

      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(OUNIT,IRET)
     
   STOP
END PROGRAM BUFR_SCREEN
