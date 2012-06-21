C.....................................................................
C
      SUBROUTINE READ_FB(FIC,
     .                   NOBS,LAT,LON,
     .                   KLENBUF,PBUFSAT,P,T,Q,QL,
     .                   PS,TS,T2M,Q2M,WU,WV,
     .                   QC_SURF,QC_1DVR,JO,SI,NI,
     .                   TPWFG,TPW1D,TPWRG,
     .                   WSPFG,WSP1D,WSPRG,
     .                   CLWFG,CLW1D,CLWRG
     .                   )
C
C     Read data from feedback file fbssmi, 
C     to be used in the ssmicode standalone job 
C     (under clearcase, test directory)
C   
C     E. Gerard 11/01/98
C
C---------------------------------------------------------------------------
      PARAMETER
     .(JSUP =9    ,JSEC0=3    ,JSEC1=40 ,JSEC2=64  ,JSEC3=4    ,
     . JSEC4=2    ,JELEM=20000,JSUBS=400,JCVAL=150 ,JBUFL=8192 ,
     . JBPW =32   ,JTAB =1000 ,JCTAB=120,JCTST=1800,JCTEXT=1200,
     . JWORK=80000,JKEY=46    ,JBYTE=80000,
     . KELEM=20000,KVALS=80000,KLEV=40  ,KCHAN=7)
      DIMENSION KBUFF(JBUFL)
      DIMENSION KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1)
      DIMENSION KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
      DIMENSION VALUES(KVALS)
      DIMENSION KTDLST(JELEM),KTDEXP(JELEM)
      DIMENSION KBOXR(JELEM*4),VALS(KVALS)
      CHARACTER*64 CNAMES(KELEM),CBOXN(JELEM*4)
      CHARACTER*24 CUNITS(KELEM),CBOXU(JELEM*4)
      CHARACTER*80 CVALS(KVALS)
      CHARACTER*80 FIC
      INTEGER IERR
      REAL PRMISS
      REAL LAT(NOBS),LON(NOBS),
     .     QC_SURF(NOBS),QC_1DVR(NOBS),
     .     JO(NOBS),SI(NOBS),
     .     RAIN(NOBS),NI(NOBS),
     .     TPWFG(NOBS),TPW1D(NOBS),TPWRG(NOBS),
     .     WSPFG(NOBS),WSP1D(NOBS),WSPRG(NOBS),
     .     CLWFG(NOBS),CLW1D(NOBS),CLWRG(NOBS),
     .     TPWANAL(NOBS)
      REAL PS(NOBS),TS(NOBS),T2M(NOBS),Q2M(NOBS),WU(NOBS),WV(NOBS)
      REAL P(KLEV),T(NOBS,KLEV),Q(NOBS,KLEV),QL(NOBS,KLEV)
      REAL PBUFSAT(NOBS,KLENBUF)
      REAL TBBIAS(NOBS,KCHAN),TBSTD(NOBS,KCHAN)
      REAL TBFG(NOBS,KCHAN),TB1D(NOBS,KCHAN)
      INTEGER ANAL(NOBS)
      DATA PRMISS / 1.7000000e+38 /
C---------------------------------------------------------------------------
C     INITIALIZE CONSTANTS AND VARIABLES.
      NBYTPW=JBPW/8
      IOBS0=0
      N=0
      NR=150
C---------------------------------------------------------------------------
c     OPEN FILE CONTAINING BUFR DATA.
c
      IRET=0
      Print* ,' OPENING FILE ',FIC
      CALL PBOPEN(IUNIT,FIC,'r',IRET)
      IF (IRET.EQ.-1) Print *,'Open failed'
      IF (IRET.EQ.-2) Print *,'Invalid file name'
      IF (IRET.EQ.-3) Print *,'Invalid open mode specified'
      IF (IRET.LT. 0) GO TO 99
c
c---------------------------------------------------------------------------
c     SET REQUEST FOR EXPANSION.
c
      NR=1
      KERR=0
      IOBS=0
      NREC=0
C---------------------------------------------------------------------------
C     READ BUFR MESSAGE.
 300  CONTINUE
      NREC=NREC+1
      IERR=0
      KBUFL=0
      IRET=0
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
      IF(IRET.EQ.-1) THEN
        PRINT*,'Number of subsets     ',IOBS0
        PRINT*,'Number of messages    ',N
        PRINT*,'Number of selections  ',ISAMP
        GO TO 99
      END IF
      IF(IRET.EQ.-2) STOP 'File handling problem'
      IF(IRET.EQ.-3) STOP 'Array too small for product'
C
      N=N+1
      KBUFL=KBUFL/NBYTPW+1
      IF(N.LT.NR) GO TO 300
C---------------------------------------------------------------------------
C     EXPAND BUFR MESSAGE.
 400  CONTINUE
      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
      IF (KERR.NE.0) THEN
        PRINT*,'Error in BUS012: ',KERR
        PRINT*,'BUFR message number ',N,' corrupted.'
        KERR=0
        GO TO 300
      END IF
      IF (KSUP(6).GT.1) THEN
        KEL=JWORK/KSUP(6)
        CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,
     .            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
      ELSE
        KEL=NOBS
        CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,
     .            KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
      END IF
      IF (IERR.NE.0) THEN
        IF (IERR.EQ.45) GO TO 300
        IF (IERR.EQ.2) IERR=0
        CALL EXIT(2)
      END IF
      IOBS0=IOBS0+KSEC3(3)
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF (KERR.NE.0) CALL EXIT(2)
c
c---------------------------------------------------------------------------
c     FIRST GET DATA DESCRIPTORS
c
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      If (KERR.NE.0) CALL EXIT(2)
c
c---------------------------------------------------------------------------
c     PRINT SECTION 4 (DATA).
c   
      IST=1
      IEND=52
      IF (IEND.GT.KSEC3(3)) IEND=KSEC3(3)

      DO 461 IK=IST,IEND
         CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES,
     .           KBOX,KAPP,KLEN,KBOXR,VALS,CBOXN,CBOXU,IERR)
         IOBS=IOBS+1
         IF (IOBS.GT.NOBS .AND. NOBS.NE.9999) THEN
            IOBS=IOBS-1
            GOTO 99
         ENDIF
         LAT(IOBS)      = VALS(17)      ! latitude
         LON(IOBS)      = VALS(18)      ! longitude
         IF ((VALS(373).NE.0) .OR. (VALS(374).NE.5)) THEN
C           ! 1dvar surface3 type ! ssmi surface type  
           QC_SURF(IOBS)   = 1          
         ELSE
           QC_SURF(IOBS)   = 0
         ENDIF
         IF ((VALS(376).NE.0) .OR. (VALS(377).GT.10.)) THEN
C           ! minim failure indic ! obs cost funct (1dvar scattering)
           QC_1DVR(IOBS)   = 1
         ELSE
           QC_1DVR(IOBS)   = 0
         ENDIF
         PBUFSAT(IOBS,13)  = VALS(374)  ! ssmi surface type
         DO ICH=1,KCHAN
           PBUFSAT(IOBS,14+ICH) = VALS(  20+ICH) ! observed Tbs     
           TBBIAS(IOBS,ICH)     = VALS(1020+ICH) ! bias correction
           TBSTD(IOBS,ICH)      = VALS(7894+ICH) ! standard deviation
           DEPART_INI           = VALS(9894+ICH) ! initial departure
           DEPART_FIN           = VALS( 520+ICH) ! final departure
           TBFG(IOBS,ICH)       = PBUFSAT(IOBS,14+ICH)-DEPART_INI ! fg Tbs 
           TB1D(IOBS,ICH)       = PBUFSAT(IOBS,14+ICH)-DEPART_FIN ! 1d Tbs
C          WRITE(6,'(7(F8.3))')PBUFSAT(IOBS,14+ICH),
C    .     TBBIAS(IOBS,ICH),TBSTD(IOBS,ICH),
C    .     DEPART_INI,DEPART_FIN,TBFG(IOBS,ICH),TB1D(IOBS,ICH)
         ENDDO
         DO JLEV=1,KLEV
           IF (IOBS.EQ.1) THEN
             P(JLEV)    = VALS(68+(JLEV-1)*7+1)/100. ! fg pressure
           ENDIF
           T(IOBS,JLEV) = VALS(68+(JLEV-1)*7+2) ! fg temperature
           Q(IOBS,JLEV) = VALS(68+(JLEV-1)*7+4) ! fg spec humidity
           QL(IOBS,JLEV)= VALS(68+(JLEV-1)*7+6) ! fg liq water
         ENDDO
         PS   (IOBS) = VALS(351)/100.    ! fg surface pressure
         TS   (IOBS) = VALS(352)         ! fg surface temperature
         T2M  (IOBS) = VALS(353)         ! fg 2m temperature
         Q2M  (IOBS) = VALS(354)         ! fg 2m spec humidity
         WU   (IOBS) = VALS(362)         ! fg 10m u-wind
         WV   (IOBS) = VALS(363)         ! fg 10m v-wind
         JO   (IOBS) = VALS(377)         ! obs cost function
         SI   (IOBS) = VALS(378)         ! ssmi scattering index (grody)
         NI   (IOBS) = VALS(375)         ! number of iterations
         RAIN (IOBS) = VALS(380)         ! ssmi rain rate (ferraro)
         TPWFG(IOBS) = VALS(356)         ! fg tpw
         TPW1D(IOBS) = VALS(357)         ! 1dvar tpw
         TPWRG(IOBS) = VALS(358)         ! regression tpw (alishouse)
         WSPFG(IOBS) = SQRT(VALS(362)**2+VALS(363)**2) ! fg wind speed
         WSP1D(IOBS) = VALS(364)         ! 1dvar wind speed
         WSPRG(IOBS) = VALS(365)         ! regression wind speed
         CLWFG(IOBS) = VALS(359)         ! fg clw
         CLW1D(IOBS) = VALS(360)         ! 1dvar clw
         CLWRG(IOBS) = VALS(361)         ! regression clw (grody&ferraro)
C        WRITE(6,'(3(F8.3))')TPWFG(IOBS),TPW1D(IOBS),TPWRG(IOBS)
C        WRITE(6,'(3(F8.3))')WSPFG(IOBS),WSP1D(IOBS),WSPRG(IOBS)
C        WRITE(6,'(3(F8.3))')CLWFG(IOBS),CLW1D(IOBS),CLWRG(IOBS)
C        IF (VALS(15884).NE.PRMISS) THEN
         IF (VALS(21044).NE.PRMISS) THEN ! tpw analysis indicator
           ANAL(IOBS)    = 0
           TPWANAL(IOBS) = VALS(357)-VALS(22076)
         ELSE
           ANAL(IOBS)    = 1
           TPWANAL(IOBS) = 99.
         ENDIF
 461  CONTINUE
C
      GO TO 300
C
  99  CONTINUE
      NOBS=IOBS 
C     WRITE (6,*) 'Number of records read (inc header)    ',NREC
      WRITE (6,*) 'Number of observations read            ',NOBS
      WRITE (6,*) ' '
C      
      CALL PBCLOSE(IUNIT,IRET)
      RETURN
      END
C.....................................................................
