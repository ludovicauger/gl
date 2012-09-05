PROGRAM BUFR_SCREEN_CRIS
USE PARKIND1  ,ONLY : JPIM     ,JPRB
 
      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input CRIS 1c satellite data     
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
!
      INTEGER(KIND=JPIM), PARAMETER :: JSUP =     9, &
                            JSEC0=     3, &
			    JSEC1=    40, &
			    JSEC2=  4096, &
			    JSEC3=     4, &
                            JSEC4=     2, &
			    JSUBS=   400, &
			    JCVAL=   150, &
			    JBUFL=  8192, &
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
      REAL(KIND=JPRB) :: VALUES(KVALS),XVALUES(KVALS),VALUE(KVALS),VALS(KVALS),RQV(KELEM)
      
      INTEGER(KIND=JPIM) :: KTDLST(KELEM),KTDEXP(KELEM),KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KDATA(KDLEN),KBOXR(KVALS)
      INTEGER(KIND=JPIM) :: IPOS(20),ICHAN,EX_SATS(10)
      REAL(KIND=JPRB) :: ZDATE,XZEN,XALT
      
      
      INTEGER(KIND=JPIM) :: CRIS,CRIS_LINE_SELECT,CRIS_FOV_SELECT,iac,icc,iccn
     
      INTEGER(KIND=JPIM) :: IUNIT, OUNIT, NVIND, N, IRET,IRETO, IERR, KBUFL, KERR, KEL, KTDLEN, KTDEXL, NPASS, IK
      INTEGER(KIND=JPIM) :: ISAT, ISSI, IHOUR, IFOV, LINE, IOK, IE, IWLEN, KRET, I ,IX ,EXT

      INTEGER(KIND=JPIM) :: IGENC, NGENC_REJ
      INTEGER(KIND=JPIM) :: IGENC_REJ(50)
      
      REAL(KIND=JPRB) :: RVIND, EPS, XLAT, XLON, XOB8, XQC, XANG, GLAT, GLON, SKINTOB, TCWVOB, RTX, XMISS

!
      INTEGER(KIND=JPIM) :: LAST_SCAN, LAST_IORB, LAST_IFOV, ICT
      INTEGER(KIND=JPIM) :: NO_SATS,EX_THIN_HIRS,EX_THIN_AMSUA
      REAL(KIND=JPRB)    :: LAST_XLON
!
      CHARACTER*64 CNAMES(KELEM),CBOXN(KELEM)
      CHARACTER*24 CUNITS(KELEM),CBOXU(KELEM)
      CHARACTER*80 CVALS(KVALS)
      CHARACTER*80 CVAL(KVALS)
!                                                                       
!     ------------------------------------------------------------------
!  SET PARAMETERS FOR PRE-SCREENING
      iccn=0
      READ(5,*)CRIS,CRIS_LINE_SELECT,CRIS_FOV_SELECT             
      
      print*,&
     'Pre-screening parameters: (on/off, CRIS_LINE_SELECT,CRIS_FOV_SELECT)'
      print*,'CRIS  ',CRIS,CRIS_LINE_SELECT,CRIS_FOV_SELECT
!
      IUNIT=1
      OUNIT=2


!* INITIALIZE CONSTANTS AND VARIABLES.
      RVIND=1.7E+38
      XMISS=1.0E+38
      nvind=2147483647
      eps=10.E-10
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
	    
     DO IK=1,KSUP(6)
      ict=ict+1

      ISSI=NINT( VALUES((IK-1)*KEL+3) )
      ISAT=NINT( VALUES((IK-1)*KEL+1) )

      IF(CRIS.EQ.1.AND.ISSI.EQ.620)THEN !NPP CRIS 

        IOK=1

        IFOV=NINT( VALUES((IK-1)*KEL+23) )
        LINE=NINT( VALUES((IK-1)*KEL+21) )
        IF(IFOV.EQ.CRIS_FOV_SELECT) IOK=0 
        print*,'message contains CRIS (ISAT/ISSI/LINE/IFOV/SELECT/IOK):',ISAT,ISSI,LINE,IFOV,CRIS_FOV_SELECT,IOK

      ELSE
      
        print*,'message NOT CRIS : contains ISAT ISSI:',ISAT,ISSI
     
      ENDIF

      IF(IOK.EQ.0)THEN
         NPASS=NPASS+1
         DO IE=1,KEL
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
 400     print*,'Number of messages    ',n,' IRET=',IRET
         print*,'Number of messages out',ireto            
         print*,'Number of messages airs missing all ',iccn
         print*,' end of pre screening'

      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(OUNIT,IRET)
!     
   STOP
END PROGRAM BUFR_SCREEN_CRIS
