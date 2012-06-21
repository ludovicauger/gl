      SUBROUTINE INIERSCA
!**********************************************************************
!     PURPOSE INITIALISATION OF YOMERSCA
!**********************************************************************

      USE PARERSCA , ONLY : JPSAT    ,JPCELL   ,JPANT    ,JPVIT    ,
     &            JPPHI    ,JPTETA   ,JPSPL
      USE YOMERSCA , ONLY : A180     ,A270     ,A360     ,ARAD     ,
     &            SIGMAX   ,XKPMAX   ,XMISMAX  ,MBIT     ,EXPP     ,
     &            EXPPINV  ,ACMOD4   ,VALTT    ,BIAS     ,BIASBM   ,
     &            VALSPL   ,XSPL     ,TAB      ,V0       ,DV       ,
     &            XPHI0    ,DPHI     ,TETA0    ,DTETA    ,RSCAMDI  ,
     &            MSCAMDI
      USE YOMNUMC  , ONLY : NCMBYTES ,NMDI     ,RMDI
      USE YOMIOD   , ONLY : NOUT     ,NSCASPE  ,NSCASIG  ,NSCATAB

      USE comrun   , ONLY : LMPP
      USE distio   , ONLY : dist_pbopen, dist_open, dist_close

      implicit none

! LOCAL VARIABLES

      REAL ZVALTT(JPANT,JPCELL)
      
      integer JSAT, JJSAT, JANT, JJANT, JCELL, JSPL
      integer JJCELL, J, IUNIT, IBUFLIN, IBUFLOUT, IRET

      character(len= 10) fort_file
      character(len=255) cl_local
      character(len=  1) CLMODE

! 1. COMPUTATIONAL CONSTANTS
      A180=180.
      A270=270.
      A360=360.
      ARAD= ATAN(1.)/45.

! 2. QUALITY CONTROL CONSTANTS

      SIGMAX= 20.
      XKPMAX= 10.
      XMISMAX=10.
!!LI  MBIT=10
      MBIT=6

! 3. INVERSION CONSTANTS

      EXPP=0.625
      EXPPINV=1.6

! 4. CMOD4/5 COEFFICIENTS

! 4.1 BASIC COEFFICIENTS
!     AND INCIDENCE DEPENDENT SIGMA0 BIAS CORRECTION (Cmod_Zad)

      ACMOD4(1)=-2.301523 
      ACMOD4(2)=-1.632686
      ACMOD4(3)=0.76121 
      ACMOD4(4)=1.156619 
      ACMOD4(5)=0.595955
      ACMOD4(6)=-0.293819
      ACMOD4(7)=-1.015244
      ACMOD4(8)=0.342175
      ACMOD4(9)=-0.500786 
      ACMOD4(10)=0.01443 
      ACMOD4(11)=0.002484 
      ACMOD4(12)=0.07445 
      ACMOD4(13)=0.004023 
      ACMOD4(14)=0.14881 
      ACMOD4(15)=0.089286 
      ACMOD4(16)= -0.006667 
      ACMOD4(17)=3. 
      ACMOD4(18)=-10.

      BIAS(17)=1.075
      BIAS(18)=1.075
      BIAS(19)=1.072
      BIAS(20)=1.069
      BIAS(21)=1.066
      BIAS(22)=1.056
      BIAS(23)=1.030
      BIAS(24)=1.004
      BIAS(25)=0.979
      BIAS(26)=0.967
      BIAS(27)=0.958
      BIAS(28)=0.949
      BIAS(29)=0.941
      BIAS(30)=0.934
      BIAS(31)=0.927
      BIAS(32)=0.923
      BIAS(33)=0.930
      BIAS(34)=0.937
      BIAS(35)=0.944
      BIAS(36)=0.955
      BIAS(37)=0.967
      BIAS(38)=0.978
      BIAS(39)=0.988
      BIAS(40)=0.998
      BIAS(41)=1.009
      BIAS(42)=1.021
      BIAS(43)=1.033
      BIAS(44)=1.042
      BIAS(45)=1.050
      BIAS(46)=1.054
      BIAS(47)=1.053
      BIAS(48)=1.052
      BIAS(49)=1.047
      BIAS(50)=1.038
      BIAS(51)=1.028
      BIAS(52)=1.016
      BIAS(53)=1.002
      BIAS(54)=0.989
      BIAS(55)=0.965
      BIAS(56)=0.941
      BIAS(57)=0.929
      BIAS(58)=0.929

! 4.2 BEAM DEPENDENT SIGMA0 BIAS CORRECTION

! OPEN SIGMA0 BIAS CORRECTION FILE

      NSCASIG=98
      
      if (LMPP) then
         CALL DIST_OPEN(NSCASIG,FORM='FORMATTED',iostat=IRET,
     $        localfile=cl_local)
         if (IRET /= 0) goto 420
      else
         OPEN(NSCASIG,FORM='FORMATTED',ERR=420)
      endif

! READ THE FILE

      DO JSAT=1,JPSAT
        READ(NSCASIG,'(3X,I1)',ERR=421,END=422)JJSAT
        DO JANT=1,JPANT
          READ(NSCASIG,'(I1)',ERR=421,END=422)JJANT
          READ(NSCASIG,'(10F7.3)',ERR=421,END=422)
     &        (BIASBM(JANT,JCELL,JSAT),JCELL=1,JPCELL)
        ENDDO
      ENDDO

      if (LMPP) then
         CALL DIST_CLOSE(NSCASIG,file=trim(cl_local))
      else
         CLOSE(NSCASIG)
      endif

      GOTO 423

! TREAT FILE HANDLING ERRORS

420   CONTINUE
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
      WRITE(NOUT,'(''COULD NOT OPEN SIGMA0 BIAS CORRECTION FILE'')')
      CALL ENDRUN
421   WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
      WRITE(NOUT,'(''COULD NOT READ SIGMA0 BIAS CORRECTION FILE'')')
      CALL ENDRUN
422   WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
      WRITE(NOUT,'(''UNEXPECTED EOF ON SIGMA0 BIAS CORRECTION FILE'')')
      CALL ENDRUN
423   CONTINUE

! 4.3 WIND SPEED BIAS CORRECTION

! OPEN WIND SPEED BIAS CORRECTION FILE

      NSCASPE=99
      if (LMPP) then
         CALL DIST_OPEN(NSCASPE,FORM='FORMATTED',iostat=IRET,
     $        localfile=cl_local)
         if (IRET /= 0) goto 430
      else
         OPEN(NSCASPE,FORM='FORMATTED',ERR=430)
      endif

! READ THE FILE

      READ(NSCASPE,'(10(F6.3,1X))',ERR=431,END=432)
     &          (VALSPL(JSPL),JSPL=1,JPSPL)
      DO JSAT=1,JPSAT
        READ(NSCASPE,'(3X,I1)',ERR=431,END=432)JJSAT
        DO JCELL=1,JPCELL
          READ(NSCASPE,'(I2)',ERR=431,END=432)JJCELL 
          READ(NSCASPE,'(5(E13.5,1X))',ERR=431,END=432)
     &        (XSPL(JSPL,JCELL,JSAT),JSPL=1,JPSPL+5)
        ENDDO
      ENDDO

      if (LMPP) then
         CALL DIST_CLOSE(NSCASPE,file=trim(cl_local))
      else
         CLOSE(NSCASPE)
      endif

      GOTO 433

! TREAT FILE HANDLING ERRORS

430   CONTINUE
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
      WRITE(NOUT,
     &      '(''COULD NOT OPEN WIND SPEED BIAS CORRECTION FILE'')')
      CALL ENDRUN
431   WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
      WRITE(NOUT,
     &      '(''COULD NOT READ WIND SPEED BIAS CORRECTION FILE'')')
      CALL ENDRUN
432   WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
      WRITE(NOUT,
     &      '(''UNEXPECTED EOF ON WIND SPEED BIAS CORRECTION FILE'')')
      CALL ENDRUN
433   CONTINUE

! 5. THEORETICAL VALUES FOR INCIDENCE ANGLE

      ZVALTT(1,1)=24.7000
      ZVALTT(2,1)=17.9000
      ZVALTT(1,2)=27.2000
      ZVALTT(2,2)=19.8000
      ZVALTT(1,3)=29.5000
      ZVALTT(2,3)=21.7000
      ZVALTT(1,4)=31.8000
      ZVALTT(2,4)=23.500
      ZVALTT(1,5)=34.0000
      ZVALTT(2,5)=25.2000
      ZVALTT(1,6)=36.1000
      ZVALTT(2,6)=26.9000
      ZVALTT(1,7)=38.1000
      ZVALTT(2,7)=28.600
      ZVALTT(1,8)=40.0000
      ZVALTT(2,8)=30.3000
      ZVALTT(1,9)=41.9000
      ZVALTT(2,9)=31.8000
      ZVALTT(1,10)=43.700
      ZVALTT(2,10)=33.4000
      ZVALTT(1,11)=45.4000
      ZVALTT(2,11)=34.9000
      ZVALTT(1,12)=47.0000
      ZVALTT(2,12)=36.4000
      ZVALTT(1,13)=48.6000
      ZVALTT(2,13)=37.8000
      ZVALTT(1,14)=50.1000
      ZVALTT(2,14)=39.2000
      ZVALTT(1,15)=51.5000
      ZVALTT(2,15)=40.6000
      ZVALTT(1,16)=52.9000
      ZVALTT(2,16)=41.9000
      ZVALTT(1,17)=54.3000
      ZVALTT(2,17)=43.1000
      ZVALTT(1,18)=55.5000
      ZVALTT(2,18)=44.4000
      ZVALTT(1,19)=56.8000
      ZVALTT(2,19)=45.6000
      DO J=2,JPCELL
        VALTT(1,J)=(ZVALTT(1,J) + ZVALTT(1,J-1))/2.
        VALTT(2,J)=(ZVALTT(2,J) +ZVALTT(2,J-1))/2.
        VALTT(3,J)=VALTT(1,J)
      ENDDO
      VALTT(1,1) =(3.*ZVALTT(1,1)-ZVALTT(1,2))/2.
      VALTT(2,1) = (3.*ZVALTT(2,1)-ZVALTT(2,2))/2.
      VALTT(3,1) =VALTT(1,1)
      VALTT(1,JPCELL+1)=(3.*ZVALTT(1,JPCELL)-ZVALTT(1,JPCELL-1))/2.
      VALTT(2,JPCELL+1)=(3.*ZVALTT(2,JPCELL)-ZVALTT(2,JPCELL-1))/2.
      VALTT(3,JPCELL+1)=VALTT(1,JPCELL+1)

! 6. TABLE OF SIGMA  DEFINITION
! 6.1 DIMENSIONING
! 6.2 STEP DEFINITION

      V0=1.
      DV=0.5
      XPHI0=0.
      DPHI=5.
      TETA0=15.
      DTETA=1.


! 6.3 IUNIT NUMBER FOR THE FILE WITH THE TABLE

      IUNIT= NSCATAB

      write(fort_file,'(a,i2)') 'fort.',IUNIT
      WRITE(NOUT,'(''0SUBROUTINE INIERSCA'')')
      IRET   = 0
      CLMODE = 'r'

      if (LMPP) then
!     OPEN CMOD4 FILE and READ THE TABLE and CLOSE CMOD4 FILE in a one go
!     The following DIST_PBOPEN is intended for efficient I/O parallel runs.
!     In this approach only processor#1 opens and reads the file
!     into the TAB-array and broadcasts ARRAY to every other processors.
!     Upon return, the routine automatically closes the CMOD4 file, too.
!     No channel number needs to be passed since next free channel
!     is picked up automatically.

         CALL DIST_PBOPEN(file=fort_file,iostat=IRET,
     $                    ARRAY=TAB(1:JPVIT*JPPHI*JPTETA))
         IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
            WRITE(NOUT,'('' COULD NOT OPEN-READ-CLOSE CMOD4 FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  :'',I10)')  IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
            CALL ENDRUN
         ELSE
            WRITE(NOUT,'('' CMOD4 FILE OPENED, TABLE READ & CLOSED'')')
            WRITE(NOUT,'('' FILE UNIT  :'',I10)')  IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
         ENDIF
      else
         CALL PBOPEN(IUNIT,fort_file,CLMODE,IRET)
         IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
            WRITE(NOUT,'('' COULD NOT OPEN CMOD4 TABLE FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  :'',I10)')  IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
            CALL ENDRUN
         ELSE
            WRITE(NOUT,'('' CMOD4 TABLE FILE OPENED'')')
            WRITE(NOUT,'('' FILE UNIT  :'',I10)')  IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
         ENDIF
      endif

! READ THE TABLE

      if (.not. LMPP) then
         IBUFLIN  = (JPVIT*JPPHI*JPTETA) * NCMBYTES
         IBUFLOUT = IBUFLIN
         IRET     = 0
         CALL PBREAD(IUNIT,TAB,IBUFLIN,IRET)
         IF(IRET.LT.-1)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
            WRITE(NOUT,'('' COULD NOT READ CMOD4 TABLE FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
            CALL ENDRUN
         ELSEIF(IRET.EQ.-1)                 THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
            WRITE(NOUT,'('' UNEXPECTED EOF ON CMOD4 TABLE FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
            CALL ENDRUN
         ELSE
            IF(IBUFLOUT.NE.IBUFLIN) THEN
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
               WRITE(NOUT,'('' CMOD4 TABLE LEN. NOT CONSISTENT'')')
               CALL ENDRUN
            ENDIF
            WRITE(NOUT,'('' CMOD4 TABLE FILE READ'')')
            WRITE(NOUT,'('' FILE UNIT  :'',I10)')  IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
            IBUFLOUT = IRET / NCMBYTES
         ENDIF
      endif

#ifdef YCRAY
      IF(LIEEEIN)     THEN
        CALL IEG2CRAY(8,IBUFLOUT,TAB,0,TAB,1)
      ENDIF
#endif

      if (.not. LMPP) then
         IRET   = 0
         CALL PBCLOSE(IUNIT,IRET)
         IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIERSCA'')')
            WRITE(NOUT,'('' COULD NOT CLOSE THE FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
            CALL ENDRUN
         ELSE
            WRITE(NOUT,'('' CMOD4 TABLE FILE CLOSED'')')
            WRITE(NOUT,'('' FILE UNIT  :'',I10)')  IUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   fort_file
         ENDIF
      endif

! 7. Missing value
      RSCAMDI=RMDI
      MSCAMDI=NMDI
!     RSCAMDI=9999.
!     MSCAMDI=9999
      RETURN
      END SUBROUTINE INIERSCA
