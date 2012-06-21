C======================================================================
C
      PROGRAM COMBSLP
C
C======================================================================
C
C     This program:
C     - reads NPERT upper air perturbation fields (vor,div,T,lnps)
C       at resolution (NRESI,NLEVI) from unit IIN_RP;
C     - reads the unperturbed fields (vor,div,T,lnps,orog), in 
C       particular ln(ps_unperturbed) from unit IIN_SP (GRIB file);
C     - expands them to (NRESO,NLEVI), multiply by a multiplication factor 
C       FACT, and add/subtruct to the unperturbed ln(ps) the perturbed 
C       ln(ps), so that the script sgint_perturb can do the vertical 
C       interpolation from (NRESO,NLEVI) to (NRESO,NLEVO).
C     - writes NENS+1 files (GRIB files) with perturbation upper air fields 
C       and ln(ps_unperturbed) +/- ln(ps) in unit IOUT (vor,div,T,lnps,orog).
C                 
C     Input files: - unit  IIN_RP - file with NPERT perturbation upper air 
C                                   fields
C                  - unit  IIN_SP - unperturbed upper air fields (GRIB file)
C     Output files:- unit  IOUT   - NENS+1 files with perturbation upper air 
C                                   fields and ln(ps) +/- ln(ps_unperturbed) 
C                                   (GRIB file)
C----------------------------------------------------------------------
C     From program by Ron Gelaro - 16 September 1994
C
C     Authors: Roberto Buizza and Ron Gelaro - ECMWF -
C     Version: 27 July 1995
C     Modifications: R Buizza 1.4.96 F90 and Fujitsu (to handle GRIB files)
C                    N Wedi 29.07.96 command line interface
C----------------------------------------------------------------------
      PARAMETER ( NVAR=3, NBYTES=4, NARRAY=500000*(8/NBYTES) )
C----------------------------------------------------------------------
      INTEGER, ALLOCATABLE :: KSEC0(:,:), KSEC1(:,:), KSEC2(:,:)
      INTEGER, ALLOCATABLE :: KSEC3(:,:), KSEC4(:,:)
      INTEGER, ALLOCATABLE :: KSEC1P(:,:)

      REAL, ALLOCATABLE :: ZSPVOR1(:,:)
      REAL, ALLOCATABLE :: ZSPDIV1(:,:)
      REAL, ALLOCATABLE :: ZSPT1(:,:)
      REAL, ALLOCATABLE :: ZSPP01(:)

      REAL, ALLOCATABLE :: ZSPVOR2(:,:)
      REAL, ALLOCATABLE :: ZSPDIV2(:,:)
      REAL, ALLOCATABLE :: ZSPT2(:,:)
      REAL, ALLOCATABLE :: ZSPP02(:)

      REAL, ALLOCATABLE :: SPVOR(:,:,:)
      REAL, ALLOCATABLE :: SPDIV(:,:,:)
      REAL, ALLOCATABLE :: SPT(:,:,:)
      REAL, ALLOCATABLE :: SPP0(:,:)

      REAL, ALLOCATABLE :: FIELDP(:,:)
      REAL, ALLOCATABLE :: FIELD(:,:)
      REAL, ALLOCATABLE :: PSEC2(:,:)
      REAL, ALLOCATABLE :: PSEC3(:,:)

      CHARACTER*80 FILENAMERP, FILENAMESP, FILENAMEOU, FILEROOTOU
      LOGICAL LDEBU, LSIMPLEX 

      INTEGER GETOPT
      CHARACTER*128 CLARG
      CHARACTER CLOPT
      CHARACTER*3 ynens, yres 
      CHARACTER*2 ylev
C-----------------------------------------------------------------------
      LDEBU=.FALSE.
      LSIMPLEX=.FALSE.
      IARG=0
      GET_LOOP:DO
        CLARG='0000000000'
        IOPTVAL=GETOPT('i:m:o:e:r:l:q:sd?',CLARG)
        CLOPT=CHAR(IOPTVAL)
        IF (IOPTVAL.EQ.-1) THEN
          IF(IARG.EQ.0) THEN
            print *,'NO OPTION SUPPLIED ...'
            print *,'USAGE: combslb -i ctrl_spec -m rpertfile',
     S         ' -o out_root -e nens -r SVresol -l SVlevels',
     S         ' -q out_resol [-s if simplex] [-d if debug]'
            print *,'more help with "combslb -\?"'
            GOTO 999
          ELSE 
            EXIT GET_LOOP
          ENDIF
        ENDIF
        IF(CLOPT.EQ.'i') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMESP
        ENDIF
        IF(CLOPT.EQ.'m') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMERP
        ENDIF
        IF(CLOPT.EQ.'o') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILEROOTOU
        ENDIF
        IF(CLOPT.EQ.'e') THEN
          IARG=IARG+1
          ynens=CLARG(1:3)
          READ(ynens,'(I3)') NENS
        ENDIF
        IF(CLOPT.EQ.'r') THEN
          IARG=IARG+1
          yres=CLARG(1:3)
          READ(yres,'(I3)') NRESI
          NSHI=((NRESI+1)*(NRESI+2))/2
          NSH2I=2*NSHI
        ENDIF
        IF(CLOPT.EQ.'q') THEN
          IARG=IARG+1
          yres=CLARG(1:3)
          READ(yres,'(I3)') NRESO
          NSHO=((NRESO+1)*(NRESO+2))/2
          NSH2O=2*NSHO
        ENDIF
        IF(CLOPT.EQ.'l') THEN
          IARG=IARG+1
          ylev=CLARG(1:2)
          READ(ylev,'(I2)') NLEVI
        ENDIF
        IF(CLOPT.EQ.'s') THEN
          IARG=IARG+1
          LSIMPLEX=.TRUE.
        ENDIF   
        IF(CLOPT.EQ.'d') THEN
          IARG=IARG+1
          LDEBU=.TRUE.      
        ENDIF
        IF(CLOPT.EQ.'?') THEN
          print *,
     S    'combslb perturbs spectral fields vor,div,T,lnps',
     S    'using increments given from rpertfile and an initial',
     S    'control state from ctrl_spec file'
          print *,'USAGE: combslb -i ctrl_spec -m rpertfile',
     S         ' -o out_root -e nens -r SVresol -l SVlevels',
     S         ' -q out_resol [-s if simplex] [-d if debug]'
          GOTO 999
        ENDIF
      ENDDO GET_LOOP

      IF( IARG.LT.7 ) THEN
        print *,'INSUFFICIENT OPTIONS SUPPLIED ...'
          print *,'USAGE: combslb -i ctrl_spec -m rpertfile',
     S         ' -o out_root -e nens -r SVresol -l SVlevels',
     S         ' -q out_resol [-s if simplex] [-d if debug]'
        print *,'more help with "comp_rotmat -\?"'
        GOTO 999
      ENDIF

      IF( LSIMPLEX ) THEN
        NPERT = NENS
        NSV = NENS - 1
      ELSE
        NPERT = NENS/2
        NSV = NENS/2
      ENDIF

      NFIELD=NVAR*NLEVI+2

C Allocate arrays ....

      ALLOCATE( KSEC0(2,NFIELD) )
      ALLOCATE( KSEC1(512,NFIELD) ) 
      ALLOCATE( KSEC2(512,NFIELD) )
      ALLOCATE( KSEC3(2,NFIELD) )
      ALLOCATE( KSEC4(512,NFIELD) )

      ALLOCATE( KSEC1P(512,NFIELD) ) 

      ALLOCATE( ZSPVOR1(NSH2I,NLEVI) )
      ALLOCATE( ZSPDIV1(NSH2I,NLEVI) )
      ALLOCATE( ZSPT1(NSH2I,NLEVI) )
      ALLOCATE( ZSPP01(NSH2I) )

      ALLOCATE( ZSPVOR2(NSH2O,NLEVI) )
      ALLOCATE( ZSPDIV2(NSH2O,NLEVI) )
      ALLOCATE( ZSPT2(NSH2O,NLEVI) )
      ALLOCATE( ZSPP02(NSH2O) )

      ALLOCATE( SPVOR(NSH2I,NLEVI,NPERT) )
      ALLOCATE( SPDIV(NSH2I,NLEVI,NPERT) )
      ALLOCATE( SPT  (NSH2I,NLEVI,NPERT) )
      ALLOCATE( SPP0 (NSH2I,NPERT) )

      ALLOCATE( FIELDP(NSH2O,NFIELD) ) 
      ALLOCATE( FIELD(NSH2O,NFIELD) )
      ALLOCATE( PSEC2(512,NFIELD) ) 
      ALLOCATE( PSEC3(2,NFIELD) )

C----------------------------------------------------------------------
C
C     0. Input and control parameters
C        - IIN_RP: input unit with perturbations in SV form (input)
C        - IIN_SP: input unit for cntrl spectral file
C        - IOUT  : output unit for perturbations spectral file
C        - IOUPR : output unit for print
C
      IIN_RP= 1
      IOUPR = 6
C
      IF(LDEBU) THEN
        WRITE(IOUPR,9930)
        WRITE(IOUPR,9901)
        WRITE(IOUPR,9930)
      ENDIF
C
C     0.1 Define file names
C         - FILENAMERP: input file with rotated perturbations
C         - FILENAMESP: input file with cntrl spectral fields
C         - FILEROOTOU: root of the output file name
C

C     0.2 Define constants to compute multiplication factor
C
      DP=1013.25*100.
      G=9.81
C----------------------------------------------------------------------
C
C     1. Read the perturbations
C
C     - Open and read unit IIN_RP: file with NPERT perturbations
C       in SV format
C
      OPEN (IIN_RP,FORM='UNFORMATTED',
     2      FILE=FILENAMERP)
      CALL READ_PERT (LDEBU,IOUPR,NRESI,NSH2I,NLEVI,NPERT,
     2                SPVOR,SPDIV,SPT,SPP0,IIN_RP)
      CLOSE(IIN_RP)
C----------------------------------------------------------------------
C
C     2. Expansion loop for the NENS+1 perturbed forecasts
C
C     --------------
      DO JENS=0,NENS
C     --------------
C
C     - Define perturbation index
C
        IF(JENS.EQ.0) THEN
          JPERT=0
          SIGN=0.
          FACT=0.
        ELSEIF(JENS.GT.0) THEN
          IF(LSIMPLEX) THEN
C
C     simplex perturbations
C
            JPERT=JENS
            SIGN=1.
            FACT=SQRT(DP/G)
          ELSE
C
C     +/- perturbations
C
            JPERT=(JENS-1)/2+1
            IF(MOD(JENS,2).EQ.1) SIGN= 1.
            IF(MOD(JENS,2).EQ.0) SIGN=-1.
            FACT=SQRT(DP/G)
          ENDIF
        ENDIF
C     
C     - Define output filename
C

        ILEN=INDEX(FILEROOTOU,' ')-1
        FILENAMEOU=FILEROOTOU(1:ILEN)
  
        IF(JENS.LE.9) THEN
          WRITE(FILENAMEOU(ILEN+1:ILEN+1),'(I1)') JENS
        ELSEIF(JENS.GT.9.AND.JENS.LE.99) THEN
          WRITE(FILENAMEOU(ILEN+1:ILEN+2),'(I2)') JENS
        ELSEIF(JENS.GT.99.AND.JENS.LE.999) THEN
          WRITE(FILENAMEOU(ILEN+1:ILEN+3),'(I3)') JENS
        ELSE
          WRITE(IOUPR,'('' >> ERROR: JENS GT 999'')')
        ENDIF
        IF(LDEBU) THEN
          WRITE(IOUPR,'('' JENS='',I3,'' JPERT='',I3,
     2            '' output file='',A)') JENS,JPERT,FILENAMEOU
          IF(SIGN.EQ.1. ) 
     2      WRITE(IOUPR,'('' >> COMBSLP: perturbation is added'')')
          IF(SIGN.EQ.-1.) 
     2      WRITE(IOUPR,'('' >> COMBSLP: perturbation is subtructed'')')
          IF(SIGN.EQ.0.)  
     2      WRITE(IOUPR,'('' >> COMBSLP: control: perturbation=0.0'')')
          WRITE(IOUPR,'('' >> COMBSLP: multipl fact='',E12.5)') FACT
        ENDIF
C
        IF(JENS.EQ.0) THEN
          DO JN=1,NSH2I
            DO JLEV=1,NLEVI
              ZSPVOR1(JN,JLEV)=0.0
              ZSPDIV1(JN,JLEV)=0.0
              ZSPT1  (JN,JLEV)=0.0
            ENDDO 
            ZSPP01(JN)=0.0
          ENDDO   
        ELSEIF(JENS.GT.0) THEN
          DO JN=1,NSH2I
            DO JLEV=1,NLEVI
              ZSPVOR1(JN,JLEV)=SIGN*FACT*SPVOR(JN,JLEV,JPERT)
              ZSPDIV1(JN,JLEV)=SIGN*FACT*SPDIV(JN,JLEV,JPERT)
              ZSPT1  (JN,JLEV)=SIGN*FACT*SPT  (JN,JLEV,JPERT)
            ENDDO   
            ZSPP01(JN)=SIGN*FACT*SPP0(JN,JPERT)
          ENDDO   
        ENDIF
C
C     - Global mean check
C
        IF(LDEBU) THEN
          ELNSP1= EXP(ZSPP01(1))/100.
          WRITE(IOUPR,9910) ZSPP01(1),ELNSP1
        ENDIF
C
C     - Increase horizontal resolution of perturbation
C
        DO JLEV=1,NLEVI
          CALL INCREASE(ZSPVOR1(1,JLEV),ZSPVOR2(1,JLEV),NRESI+1,NRESO+1)
          CALL INCREASE(ZSPDIV1(1,JLEV),ZSPDIV2(1,JLEV),NRESI+1,NRESO+1)
          CALL INCREASE(ZSPT1  (1,JLEV),ZSPT2(1,JLEV)  ,NRESI+1,NRESO+1)
        ENDDO 
        CALL INCREASE(ZSPP01         ,ZSPP02         ,NRESI+1,NRESO+1)
C
C     - Transform the format of the SV data into a GRIB-type field
C
        CALL SVTOGRIB (LDEBU,IOUPR,NSH2O,NLEVI,NFIELD,KSEC1P,
     2                 ZSPVOR2,ZSPDIV2,ZSPT2,ZSPP02,FIELDP)
C
C     - Add perturbation and control lnsp fields
C
        KRET=0
        CALL PBOPEN (IIN_SP,FILENAMESP,'R',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9940) IIN_SP,FILENAMESP,KRET
          STOP
        ENDIF
C
        KRET=0
        CALL PBOPEN (IOUT,FILENAMEOU,'W',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9940) IOUT,FILENAMEOU,KRET  
          STOP
        ENDIF
C
        CALL SUB_LNSP (LDEBU,IIN_SP,IOUT,IOUPR,NFIELD,NSH2O,NARRAY,
     2                 NBYTES,JENS,NENS,FIELDP,KSEC1P,FIELD,
     3                 KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3) 
C
        KRET=0
        CALL PBCLOSE (IIN_SP,KRET) 
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9950) IIN_SP,FILENAMESP,KRET
          STOP
        ENDIF
C
        KRET=0
        CALL PBCLOSE (IOUT,KRET) 
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9950) IOUT,FILENAMEOU,KRET  
          STOP
        ENDIF
C     --------------
      ENDDO
C     --------------
c---------------------------------------------------------------------
 9901 FORMAT(' >> COMBSLP: combine cntrl and perturbation lnsp fields'
     2      ,' for vertical interp')
 9910 FORMAT(' >> COMBSLP: GMEAN(LNSP1) perturbation=',E12.5,
     2       ' (',E12.5,' hPa)')
 9930 FORMAT(10X,'  -----------------------------------')
 9940 FORMAT(' >> COMBSLP: ERROR - PBOPEN failed, UNIT=',I2,' FILE=',
     2        A50,' KRET=',I5)
 9950 FORMAT(' >> COMBSLP: ERROR - PBCLOSE failed, UNIT=',I2,' FILE=',
     2        A50,' KRET=',I5)
c----------------------------------------------------------------------
      GOTO 1000

 999  CONTINUE
      CALL SETRCD(1)

 1000 CONTINUE
      DEALLOCATE(KSEC0)
      DEALLOCATE(KSEC1)
      DEALLOCATE(KSEC2)
      DEALLOCATE(KSEC3)
      DEALLOCATE(KSEC4)

      DEALLOCATE(KSEC1P)

      DEALLOCATE(ZSPVOR1)
      DEALLOCATE(ZSPDIV1)
      DEALLOCATE(ZSPT1)
      DEALLOCATE(ZSPP01)

      DEALLOCATE(ZSPVOR2)
      DEALLOCATE(ZSPDIV2)
      DEALLOCATE(ZSPT2)
      DEALLOCATE(ZSPP02)

      DEALLOCATE(SPVOR)
      DEALLOCATE(SPDIV)
      DEALLOCATE(SPT)
      DEALLOCATE(SPP0)

      DEALLOCATE(FIELDP)
      DEALLOCATE(FIELD)
      DEALLOCATE(PSEC2)
      DEALLOCATE(PSEC3)

      STOP
      END
C----------------------------------------------------------------------


C======================================================================
C
      SUBROUTINE READ_PERT (LDEBU,IOUPR,NRESI,NSH2I,NLEVI,NPERT,
     2                      SPVOR,SPDIV,SPT,SPP0,IIN_RP)
C
C======================================================================
C     Read the rotated perturbations (file generated by rotpert-ENS3).
C----------------------------------------------------------------------
      REAL SPVOR(NSH2I,NLEVI,NPERT),
     2     SPDIV(NSH2I,NLEVI,NPERT),
     3     SPT  (NSH2I,NLEVI,NPERT),
     4     SPP0 (NSH2I,NPERT)
      LOGICAL LDEBU
C----------------------------------------------------------------------
C
C     1. Read
C
      READ (IIN_RP) KPERT,KLEVI,KSMAX,KSH2
      IF(LDEBU) THEN
        WRITE(IOUPR,9910) KPERT,KLEVI,KSMAX,KSH2
        WRITE(IOUPR,9920) NPERT,NLEVI,NRESI,NSH2I
      ENDIF
C
      DO JPERT=1,NPERT
        READ(IIN_RP) ((SPVOR(JN,JLEV,JPERT),JLEV=1,NLEVI),JN=1,NSH2I)
        READ(IIN_RP) ((SPDIV(JN,JLEV,JPERT),JLEV=1,NLEVI),JN=1,NSH2I)
        READ(IIN_RP) ((SPT  (JN,JLEV,JPERT),JLEV=1,NLEVI),JN=1,NSH2I)
        READ(IIN_RP) ( SPP0 (JN,     JPERT)              ,JN=1,NSH2I)
      ENDDO   
C----------------------------------------------------------------------
 9910 FORMAT(' >> Sub READ_PERT: KPERT,KLEVI,KSMAX,KSH2 =',4(1X,I5))
 9920 FORMAT(' >> Sub READ_PERT: NPERT,NLEVI,NSMAX,NSH2I=',4(1X,I5))
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------


C======================================================================
C
      SUBROUTINE SUB_LNSP (LDEBU,IIN_SP,IOUT,IOUPR,NFIELD,NSH2O,NARRAY,
     2                     NBYTES,JENS,NENS,FIELDP,KSEC1P,FIELD,
     3                     KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3) 
C
C======================================================================
C     For each perturbation, add lnps of the control to the perturbation
C     lnps.  Specifically:
C     - if JENS=0 read unperturbed (control) initial conditions;
C     - for any JENS: re-define lnps(per..on)=lnps(per..on)+lnps(con).
C----------------------------------------------------------------------
      INTEGER KSEC0(2,NFIELD), KSEC1(512,NFIELD), KSEC2(512,NFIELD),
     2        KSEC3(2,NFIELD), KSEC4(512,NFIELD)
      INTEGER KSEC1P(512,NFIELD)
      INTEGER IARRAY(NARRAY)
C
      REAL PSEC2(512,NFIELD), PSEC3(2,NFIELD),
     2     FIELDP(NSH2O,NFIELD), FIELD(NSH2O,NFIELD)
      LOGICAL LDEBU
C----------------------------------------------------------------------
C
C     1. Read unperturbed upper air fields only for the first perturbation
C        (i.e. only for JENS=0)
C
      IF(JENS.EQ.0) THEN
C
C     - read and write 
C
        IFIELD=0
C
  101   CONTINUE
        KRET=0
C
C     - read one record
C
        CALL PBGRIB (IIN_SP,IARRAY,NARRAY*NBYTES,KSIZE,KRET)
        IF(KRET.EQ.0) THEN
          IFIELD=IFIELD+1
C
C     - decode
C
          KRET=0
          CALL GRIBEX (KSEC0(1,IFIELD),KSEC1(1,IFIELD),KSEC2(1,IFIELD),
     2                 PSEC2(1,IFIELD),KSEC3(1,IFIELD),PSEC3(1,IFIELD),
     3                 KSEC4(1,IFIELD),FIELD(1,IFIELD),NSH2O,
     4                 IARRAY,NARRAY,KWORD,'D',KRET)
          IF(KRET.NE.0) THEN
            WRITE(IOUPR,9915) KRET
            STOP 'GRIBEX decoding ERROR'
          ENDIF
C
C     - print out data information
C
          IF(LDEBU) THEN
            WRITE(IOUPR,9910) IFIELD
C           CALL GRPRS1(KSEC0(1,IFIELD),KSEC1(1,IFIELD))
C           CALL GRPRS2(KSEC0(1,IFIELD),KSEC2(1,IFIELD),PSEC2(1,IFIELD))
          ENDIF
          GOTO 101
        ELSEIF(KRET.EQ.-1) THEN
          IF(LDEBU) WRITE(IOUPR,9920) IIN_SP, KRET
          IF(IFIELD.LE.NFIELD) THEN
            IF(LDEBU) WRITE(IOUPR,9921) IFIELD,NFIELD
          ELSEIF(IFIELD.GT.NFIELD) THEN
            WRITE(IOUPR,9930) IFIELD,NFIELD
            STOP
          ENDIF
        ELSE
          WRITE(IOUPR,9940) IIN_SP,KRET
          STOP
        ENDIF
      ENDIF
C
C     - write into output file after re-defining lnps
C
C     ------------------
      DO JFIELD=1,NFIELD
C     ------------------
        IRES=KSEC2(2,JFIELD)
        NTRUN=(IRES+1)*(IRES+2)
        NPARAM=KSEC1(6,JFIELD)
        NLEV=KSEC1(8,JFIELD)

 
        IF( NPARAM.NE.129 ) THEN
          SEARCH_LOOP:DO JFIELDP=1,NFIELD
            IF( (KSEC1P(6,JFIELDP).EQ.NPARAM).AND.
     S         (KSEC1P(8,JFIELDP).EQ.NLEV) ) THEN
              NFIPER=JFIELDP
              EXIT SEARCH_LOOP
            ELSE
              IF( JFIELDP.EQ.NFIELD ) THEN
                print *,'FIELD NOT FOUND',NPARAM,NLEV
                CALL SETRCD(1)
                STOP
              ENDIF
            ENDIF
          ENDDO SEARCH_LOOP
        ELSE 
          NFIPER=NFIELD
        ENDIF
C
        IF(NPARAM.EQ.152) THEN
C
C     - Re-define perturbation-lnps as perturbation-lnps plus control lnps
C       - KSEC1(6,..)=parameter indicator
C       - KSEC2(2,..)=J pentagonal resolution
C
          IF(LDEBU)
     2      WRITE(IOUPR,9950) JFIELD,KSEC1(6,JFIELD),KSEC2(2,JFIELD)
          DO JN=1,NTRUN
            FIELDP(JN,NFIPER)=FIELDP(JN,NFIPER)+FIELD(JN,JFIELD)
          ENDDO
        ELSEIF(NPARAM.EQ.129) THEN
C
C     - Define perturbation-orography as the control orography
C
          IF(LDEBU)
     2      WRITE(IOUPR,9949) JFIELD,KSEC1(6,JFIELD),KSEC2(2,JFIELD)
          DO JN=1,NTRUN
            FIELDP(JN,NFIPER)=FIELD(JN,JFIELD)
          ENDDO
        ENDIF
C
C     - redefine some elements of sector 1:
C       - KSEC1(39,..)=61 for perturbation
C       - KSEC1(40,..)=1035 for ensemble fc
C       - KSEC1(42,..)=ensemble fc number
C       - KSEC1(43,..)=total num of fc in ensemble (including control)
C
        IF(LDEBU) THEN
          WRITE(IOUPR,9951) JFIELD
          WRITE(IOUPR,9952) KSEC1(39,JFIELD),KSEC1(40,JFIELD),
     2                    KSEC1(42,JFIELD),KSEC1(43,JFIELD)
        ENDIF
        KSEC1(39,JFIELD)=61
        KSEC1(40,JFIELD)=1035
        KSEC1(42,JFIELD)=JENS
        KSEC1(43,JFIELD)=NENS+1
        IF(LDEBU) WRITE(IOUPR,9953) KSEC1(39,JFIELD),KSEC1(40,JFIELD),
     2                    KSEC1(42,JFIELD),KSEC1(43,JFIELD)
C
C     - code
C
        DO JARRAY=1,NARRAY
          IARRAY(JARRAY)=0
        ENDDO
        KRET=0
        CALL GRIBEX (KSEC0(1,JFIELD),KSEC1(1,JFIELD),KSEC2(1,JFIELD),
     2               PSEC2(1,JFIELD),KSEC3(1,JFIELD),PSEC3(1,JFIELD),
     3               KSEC4(1,JFIELD),FIELDP(1,NFIPER),NSH2O,
     4               IARRAY,NARRAY,KWORD,'C',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9915) KRET
          STOP 'GRIBEX coding ERROR'
        ENDIF
C
C     - write
C
        CALL PBWRITE(IOUT,IARRAY,KWORD*NBYTES,KRET)
        IF(KRET.GE.0) THEN
          IF(LDEBU) WRITE(IOUPR,9960) IOUT,KRET
        ELSEIF(KRET.LT.0) THEN
          WRITE(IOUPR,9970) IOUT,KRET
          STOP
        ENDIF
C     ------------------
      ENDDO
C     ------------------
C----------------------------------------------------------------------
 9910 FORMAT(' >> Sub SUB_LNSP: GRIBEX decoding - IFIELD= ',I5)
 9915 FORMAT(' >> Sub SUB_LNSP: GRIBEX ERROR - KRET= ',I5)
 9920 FORMAT(' >> Sub SUB_LNSP: EOF - PBGRIB, UNIT=',I8,
     2        ' KRET=',I5)
 9921 FORMAT(' >> Sub SUB_LNSP: IFIELD LE NFIELD - ',2(1X,I8))
 9930 FORMAT(' >> Sub SUB_LNSP: ERROR - IFIELD GT NFIELD - ',2(1X,I8))
 9940 FORMAT(' >> Sub SUB_LNSP: ERROR - PBGRIB failed, UNIT=',I2,
     2        ' KRET=',I5)
 9941 FORMAT(' >> Sub SUB_LNSP: JN - full field - perturbation -',
     2       ' JFIELD=',I8,' - par= ',I8,' - J pent resol= ',I8)
 9942 FORMAT(1X,I8,2(2X,E12.5))
 9949 FORMAT(' >> Sub SUB_LNSP: copy orography - ',
     2       ' JFIELD=',I8,' - par= ',I8,' - J pent resol= ',I8)
 9950 FORMAT(' >> Sub SUB_LNSP: add C(d) to perturbation - ',
     2       ' JFIELD=',I8,' - par= ',I8,' - J pent resol= ',I8)
 9951 FORMAT(' >> Sub SUB_LNSP: Re-define KSEC1(39-40-42-43) -',
     2       ' JFIELD= ',I8)
 9952 FORMAT('    - old values= ',4(1X,I8))
 9953 FORMAT('    - new values= ',4(1X,I8))
 9960 FORMAT(' >> Sub SUB_LNSP: PBWRITE on UNIT=',I8,
     2        ' nbytes written KRET=',I8)
 9970 FORMAT(' >> Sub SUB_LNSP: ERROR - PBWRITE failed, UNIT=',I8,
     2        ' KRET=',I5)
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------


C======================================================================
C
      SUBROUTINE SVTOGRIB (LDEBU,IOUPR,NSH2O,NLEVI,NFIELD,KSEC1P,
     2                     ZSPVOR2,ZSPDIV2,ZSPT2,ZSPP02,FIELDP)
C
C======================================================================
C     Subroutine to change data format from SV-fromat to GRIB format.
C----------------------------------------------------------------------
      INTEGER KSEC1P(512,NFIELD)

      REAL FIELDP(NSH2O,NFIELD)
      REAL ZSPVOR2(NSH2O,NLEVI)
     2    ,ZSPDIV2(NSH2O,NLEVI)
     3    ,ZSPT2(NSH2O,NLEVI)
     5    ,ZSPP02(NSH2O)
C----------------------------------------------------------------------
      DO JINDEX=1,512
        DO JFIELD=1,NFIELD
          KSEC1P(JINDEX,JFIELD)=0
        ENDDO
      ENDDO
C
C     1. Copy the SV components into FIELDP
C
      JFIELD=0
C
C     - vorticity
C
      DO JLEV=1,NLEVI
        JFIELD=JFIELD+1
        KSEC1P(6,JFIELD)=138
        KSEC1P(8,JFIELD)=JLEV
        DO JN=1,NSH2O
          FIELDP(JN,JFIELD)=ZSPVOR2(JN,JLEV)
        ENDDO
      ENDDO
C
C     - divergence
C
      DO JLEV=1,NLEVI
        JFIELD=JFIELD+1
        KSEC1P(6,JFIELD)=155
        KSEC1P(8,JFIELD)=JLEV
        DO JN=1,NSH2O
          FIELDP(JN,JFIELD)=ZSPDIV2(JN,JLEV)
        ENDDO
      ENDDO
C
C     - temperature
C
      DO JLEV=1,NLEVI
        JFIELD=JFIELD+1
        KSEC1P(6,JFIELD)=130
        KSEC1P(8,JFIELD)=JLEV
        DO JN=1,NSH2O
          FIELDP(JN,JFIELD)=ZSPT2(JN,JLEV)
        ENDDO
      ENDDO
C
C     - ln(ps) 
C
      JFIELD=JFIELD+1
      KSEC1P(6,JFIELD)=152
      KSEC1P(8,JFIELD)=1
      DO JN=1,NSH2O
        FIELDP(JN,JFIELD)=ZSPP02(JN)
      ENDDO
C
C     - check
C
      IF(JFIELD.GT.(NFIELD-1)) THEN
        WRITE(IOUPR,9910) JFIELD,NFIELD
        STOP
      ENDIF
C----------------------------------------------------------------------
 9910 FORMAT(' >> Sub SVTOGRIB: ERROR - JFIELD GT (NFIELD-1) - ',
     2       2(1X,I8))
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------


C======================================================================
C
      SUBROUTINE INCREASE(FIN,FOUT,KTIN,KTOUT)
C
C======================================================================
C     Subroutine to expand the input data FIN from KTIN to KTOUT
C     spectral resolution.
C----------------------------------------------------------------------
      DIMENSION FIN(KTIN),FOUT(KTOUT)
C----------------------------------------------------------------------
      IO=0
      II=0
C
      DO J=1,KTOUT
        JPO=KTOUT-J+1
        JPI=KTIN-J+1
        IF(JPI.GE.1) THEN
          DO I=1,JPI
            IO=IO+1
            II=II+1
            FOUT(IO)=FIN(II)
            IO=IO+1
            II=II+1
            FOUT(IO)=FIN(II)
          ENDDO   
          JPM=JPI+1
        ELSE
          JPM=1
        ENDIF
        DO K=JPM,JPO
          IO=IO+1
          FOUT(IO)=0.
          IO=IO+1
          FOUT(IO)=0.
        ENDDO  
      ENDDO   
C----------------------------------------------------------------------
      RETURN
      END
C----------------------------------------------------------------------

C======================================================================
