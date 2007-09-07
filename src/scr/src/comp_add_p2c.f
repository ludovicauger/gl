C=======================================================================
C
C
      PROGRAM ADD_P2C
C
C=======================================================================
C-----------------------------------------------------------------------
C23456789 123456789 123456789 123456789 123456789 123456789 123456789 12
C        1         2         3         4         5         6         7
C-----------------------------------------------------------------------
C     This program:
C     - reads the unperturbed upper air fields (vor,div,T,lnps,orog)
C       with resolution (NRESO,NLEVO) from unit IIN_UA (GRIB file);
C     - reads NENS+1 files with the upper air fields (vor,div,T,lnps,orog)
C       of the perturbation with resolution (NRESO,NLEVO) from unit IIN_PSP 
C       (GRIB files);
C     - redefine ln(ps) so that it contains only the perturbation field;
C     - add to the unperturbed upper air fields the perturbation fields to 
C       define the perturbed upper air fields;
C     - write NENS+1 files with the perturbed upper air fields (vor,div,T,
C       lnps,orog) in unit IOU_PSP (GRIB files);
C     - reads the unperturbed surface fields with resolution (NRESO,NLEVO)
C       (GRIB files);
C     - writes the perturbed surface fields (equal to the unperturbed fields
C       since no perturbation is added to the surface fields) changing
C       the values of some parameters (GRIB files);
C----------------------------------------------------------------------
C     From program by Ron Gelaro - 16 September 1994
C
C     Authors: Roberto Buizza and Ron Gelaro - ECMWF -
C     Version: 27 July 1995
C     Modifications: R Buizza 1.4.96 F90 and Fujitsu (to handle GRIB files)
C----------------------------------------------------------------------
      PARAMETER ( NVAR=3, NBYTES=4, NARRAY=500000*(8/NBYTES) )
      PARAMETER ( NSURF=500000*(8/NBYTES), NFIELDSU=40 )

      INTEGER, ALLOCATABLE :: KSEC0(:,:), KSEC1(:,:), KSEC2(:,:)
      INTEGER, ALLOCATABLE :: KSEC3(:,:), KSEC4(:,:)

      INTEGER, ALLOCATABLE :: KSEC0P(:,:), KSEC1P(:,:), KSEC2P(:,:)
      INTEGER, ALLOCATABLE :: KSEC3P(:,:), KSEC4P(:,:)
      INTEGER IARRAY(NARRAY)

      REAL, ALLOCATABLE :: ZSPVOR1(:,:)
      REAL, ALLOCATABLE :: ZSPDIV1(:,:)
      REAL, ALLOCATABLE :: ZSPT1(:,:)
      REAL, ALLOCATABLE :: ZSPP01(:), ZSPP02(:)

      REAL, ALLOCATABLE :: SPVOR(:,:,:)
      REAL, ALLOCATABLE :: SPDIV(:,:,:)
      REAL, ALLOCATABLE :: SPT(:,:,:)
      REAL, ALLOCATABLE :: SPP0(:,:)

      REAL, ALLOCATABLE :: FIELDP(:,:), FIELD(:,:)
      REAL, ALLOCATABLE :: PSEC2(:,:), PSEC3(:,:)
      REAL, ALLOCATABLE :: PSEC2P(:,:), PSEC3P(:,:)

      REAL FIELDSU(NSURF,NFIELDSU), FIELDSUP(NSURF)

      CHARACTER*80 FILENAMERP, FILENAMEUA, FILENAMESU,
     2             FILENAMEINUA, FILEROOTINUA, 
     3             FILENAMEOUUA, FILEROOTOUUA,
     4             FILENAMEOUSU, FILEROOTOUSU,
     5             DIROUT  

      LOGICAL LDEBU, LSIMPLEX, LDATE 

      INTEGER GETOPT
      CHARACTER*128 CLARG
      CHARACTER CLOPT
      CHARACTER*6 YDATE
      CHARACTER*4 YEXP
      CHARACTER*3 ynens, yres 
      CHARACTER*2 ylev
C-----------------------------------------------------------------------
      LDEBU=.FALSE.
      LSIMPLEX=.FALSE.
      LDATE=.FALSE.
      IARG=0  
      YDATE='000000'
      YEXP='zzzz'
      GET_LOOP:DO
        CLARG='0000000000'
        IOPTVAL=GETOPT('i:p:g:m:o:e:r:l:q:h:x:t:sd?',CLARG)
        CLOPT=CHAR(IOPTVAL)
        IF (IOPTVAL.EQ.-1) THEN
          IF(IARG.EQ.0) THEN
            print *,'NO OPTION SUPPLIED ...'
            print *,
     S       'USAGE: add_p2c -i ctrl_spec -g ctrl_sfc -p pert_spec',
     S       ' -m rpertfile -e nens -r SVresol -l SVlevels',
     S       ' -q out_resol -h out_levels [-s if simplex]',
     S       ' [-x expver] [-t date] [-d if debug] [-o out_dir]'
            print *,'more help with "add_p2c -\?"'
            GOTO 999
          ELSE 
            EXIT GET_LOOP
          ENDIF
        ENDIF
        IF(CLOPT.EQ.'i') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMEUA
        ENDIF
        IF(CLOPT.EQ.'p') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILEROOTINUA
        ENDIF
        IF(CLOPT.EQ.'m') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMERP
        ENDIF
        IF(CLOPT.EQ.'g') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMESU
        ENDIF
        IF(CLOPT.EQ.'o') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') DIROUT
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
        IF(CLOPT.EQ.'h') THEN
          IARG=IARG+1
          ylev=CLARG(1:2)
          READ(ylev,'(I2)') NLEVO
        ENDIF
        IF(CLOPT.EQ.'t') THEN
          IARG=IARG+1
          YDATE=CLARG(1:6)
          LDATE=.TRUE.
        ENDIF
        IF(CLOPT.EQ.'x') THEN
          IARG=IARG+1
          YEXP=CLARG(1:4)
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
     S     ' add_p2c adds the perturbed increments to the control',
     S     ' and writes out the final NENS initial conditions for',
     S     ' the entire ensemble forecast. '
          print *,
     S      'USAGE: add_p2c -i ctrl_spec -g ctrl_sfc -p pert_spec',
     S      ' -m rpertfile -e nens -r SVresol -l SVlevels',
     S      ' -q out_resol -h out_levels [-s if simplex]',
     S      ' [-x expver] [-t date] [-d if debug] [-o dirout]'
          GOTO 999
        ENDIF
      ENDDO GET_LOOP

      IF( IARG.LT.9 ) THEN
        print *,'INSUFFICIENT OPTIONS SUPPLIED ...'
        print *,
     S    'USAGE: add_p2c -i ctrl_spec -g ctrl_sfc -p pert_spec',
     S       ' -m rpertfile -e nens -r SVresol -l SVlevels',
     S       ' -q out_resol -h out_levels [-s if simplex]',
     S       ' [-x expver] [-t date] [-d if debug] [-o dirout]'
        print *,'more help with "add_p2c -\?"'
        GOTO 999
      ENDIF

      IF( LSIMPLEX ) THEN
        NPERT = NENS
        NSV = NENS - 1
      ELSE
        NPERT = NENS/2
        NSV = NENS/2
      ENDIF

      NFIELD=NVAR*NLEVO+2

C Allocate arrays ....

      ALLOCATE( KSEC0(2,NFIELD) )
      ALLOCATE( KSEC1(512,NFIELD) ) 
      ALLOCATE( KSEC2(512,NFIELD) )
      ALLOCATE( KSEC3(2,NFIELD) )
      ALLOCATE( KSEC4(512,NFIELD) )

      ALLOCATE( KSEC0P(2,NFIELD) )
      ALLOCATE( KSEC1P(512,NFIELD) ) 
      ALLOCATE( KSEC2P(512,NFIELD) )
      ALLOCATE( KSEC3P(2,NFIELD) )
      ALLOCATE( KSEC4P(512,NFIELD) )

      ALLOCATE( ZSPVOR1(NSH2I,NLEVI) )
      ALLOCATE( ZSPDIV1(NSH2I,NLEVI) )
      ALLOCATE( ZSPT1(NSH2I,NLEVI) )
      ALLOCATE( ZSPP01(NSH2I) )
      ALLOCATE( ZSPP02(NSH2O) )

      ALLOCATE( SPVOR(NSH2I,NLEVI,NPERT) )
      ALLOCATE( SPDIV(NSH2I,NLEVI,NPERT) )
      ALLOCATE( SPT  (NSH2I,NLEVI,NPERT) )
      ALLOCATE( SPP0 (NSH2I,NPERT) )

      ALLOCATE( FIELDP(NSH2O,NFIELD) ) 
      ALLOCATE( FIELD(NSH2O,NFIELD) )

      ALLOCATE( PSEC2(512,NFIELD) ) 
      ALLOCATE( PSEC3(2,NFIELD) )
      ALLOCATE( PSEC2P(512,NFIELD) ) 
      ALLOCATE( PSEC3P(2,NFIELD) )

C     0. Input and control parameters
C        - IIN_RP: input unit with pert in SV form (input)
C        - IIN_UA: input unit for upper air unperturbed spectral file (GRIB)
C        - IIN_SU: input unit for surface unperturbed file (GRIB)
C        - IIN_PSP : input unit for upper air perturbation spectral file (GRIB)
C        - IOUT_PSP: output unit for upper air perturbed spectral file (GRIB)
C        - IOUT_PSU: output unit for surface perturbed file (GRIB)
C        - IOUPR   : output unit for prints
C
      IIN_RP  =11
      IOUPR   = 6
C
C     0.1 File name roots
C
      ILEN=INDEX(DIROUT,' ')-1

      IF( LDATE ) THEN
        FILEROOTOUUA=DIROUT(1:ILEN)//'/pua'//YDATE(1:6)//YEXP(1:4)
        FILEROOTOUSU=DIROUT(1:ILEN)//'/psu'//YDATE(1:6)//YEXP(1:4)
      ELSE
        FILEROOTOUUA=DIROUT(1:ILEN)//'/pua'//YEXP(1:4)
        FILEROOTOUSU=DIROUT(1:ILEN)//'/psu'//YEXP(1:4)
      ENDIF
C
C     0.2 Define constants to compute multiplication factor
C
      DP=1013.25*100.
      G=9.81
C
C     0.3 Open input files
C
      OPEN(UNIT=IIN_RP,FORM='UNFORMATTED',
     2     FILE=FILENAMERP)
C
      KRET=0
      CALL PBOPEN (IIN_UA,FILENAMEUA,'R',KRET)
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9905) IIN_UA,FILENAMEUA,KRET
        GOTO 999
      ENDIF
C
      KRET=0
      CALL PBOPEN (IIN_SU,FILENAMESU,'R',KRET)
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9905) IIN_SU,FILENAMESU,KRET
        GOTO 999 
      ENDIF
C-----------------------------------------------------------------------
C
C     1. Read upper air spectral full field from unit IIN_UA
C
      IFIELD=0
  101 CONTINUE
      KRET=0
C
C     - read one record
C
      CALL PBGRIB (IIN_UA,IARRAY,NARRAY*NBYTES,KSIZE,KRET)
      IF(KRET.EQ.0) THEN
        IFIELD=IFIELD+1
C
C     - decode
C
        KRET=0
        CALL GRIBEX (KSEC0(1,IFIELD),KSEC1(1,IFIELD),KSEC2(1,IFIELD),
     2               PSEC2(1,IFIELD),KSEC3(1,IFIELD),PSEC3(1,IFIELD),
     3               KSEC4(1,IFIELD),FIELD(1,IFIELD),NSH2O,
     4               IARRAY,NARRAY,KWORD,'D',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9915) KRET
          print *,'GRIBEX decoding error ...' 
          GOTO 999 
        ENDIF
C
C     - print out data information
C
        IF(LDEBU) THEN
          WRITE(IOUPR,9910) IFIELD
C         CALL GRPRS1(KSEC0(1,IFIELD),KSEC1(1,IFIELD))
C         CALL GRPRS2(KSEC0(1,IFIELD),KSEC2(1,IFIELD),PSEC2(1,IFIELD))
        ENDIF
        GOTO 101
      ELSEIF(KRET.EQ.-1) THEN
        IF(LDEBU) WRITE(IOUPR,9920) IIN_UA, KRET
        IF(IFIELD.LE.NFIELD) THEN
          IF(LDEBU) WRITE(IOUPR,9921) IFIELD,NFIELD
        ELSEIF(IFIELD.GT.NFIELD) THEN
          WRITE(IOUPR,9930) IFIELD,NFIELD
          GOTO 999
        ENDIF
      ELSE
        WRITE(IOUPR,9940) IIN_UA,KRET
        GOTO 999
      ENDIF
C-----------------------------------------------------------------------
C
C     2. Read file with upper air perturbations at (NRESI,NLEVI) 
C        resolution from unit IIN_RP
C
      OPEN (IIN_RP,FORM='UNFORMATTED',
     2      FILE=FILENAMERP)
      CALL READ_PERT (LDEBU,IOUPR,NRESI,NSH2I,NLEVI,NPERT,
     2                SPVOR,SPDIV,SPT,SPP0,IIN_RP)
      CLOSE(IIN_RP)
C-----------------------------------------------------------------------
C
C     3. Do loop over perturbed fields
C
C     --------------
      DO JENS=0,NENS
C     --------------
C
C     3.1 Define perturbation index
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
        IF(LDEBU) THEN
          IF(SIGN.EQ.1. )
     2      WRITE(IOUPR,'('' >> ADD_P2C: perturbation is added'')')
          IF(SIGN.EQ.-1.)
     2      WRITE(IOUPR,'('' >> ADD_P2C: perturbation is subtructed'')')
          IF(SIGN.EQ.0.)
     2      WRITE(IOUPR,'('' >> ADD_P2C: control: perturbation=0.0'')')
          WRITE(IOUPR,'('' >> ADD_P2C: multipl fact='',E12.5)') FACT
        ENDIF
C
C     3.2 copy perturbation surface pressure in ZSSP01
C
        IF(JENS.GT.0) THEN
          DO JN=1,NSH2I
            ZSPP01(JN)=SIGN*FACT*SPP0(JN,JPERT)
          ENDDO  
        ELSE
          DO JN=1,NSH2I
            ZSPP01(JN)=0.0
          ENDDO  
        ENDIF
C
C     3.3 Define file name and open
C     
C     - input file name
C

        ILEN=INDEX(FILEROOTINUA,' ')-1
        
        FILENAMEINUA=FILEROOTINUA(1:ILEN)

        IF(JENS.LE.9) THEN
          WRITE(FILENAMEINUA(ILEN+1:ILEN+1),'(I1)') JENS
        ELSEIF(JENS.GT.9.AND.JENS.LE.99) THEN
          WRITE(FILENAMEINUA(ILEN+1:ILEN+2),'(I2)') JENS
        ELSEIF(JENS.GT.99.AND.JENS.LE.999) THEN
          WRITE(FILENAMEINUA(ILEN+1:ILEN+3),'(I3)') JENS
        ELSE
          WRITE(IOUPR,'('' >> ADD_P2C: ERROR JENS GT 999'')')
          GOTO 999
        ENDIF
C
        KRET=0
        CALL PBOPEN (IIN_PSP,FILENAMEINUA,'R',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9905) IIN_PSP,FILENAMEINUA,KRET
          GOTO 999
        ENDIF
        IF(LDEBU) 
     2    WRITE(IOUPR,'('' >> ADD_P2C: JENS='',I3,'' JPERT='',I3,
     3            '' input file='',A16)') JENS,JPERT,FILENAMEINUA
C
C     - define output file name and open
C

        ILEN=INDEX(FILEROOTOUUA,' ')-1
        FILENAMEOUUA=FILEROOTOUUA(1:ILEN)

        IF(JENS.LE.9) THEN
          WRITE(FILENAMEOUUA(ILEN+1:ILEN+1),'(I1)') JENS
        ELSEIF(JENS.GT.9.AND.JENS.LE.99) THEN
          WRITE(FILENAMEOUUA(ILEN+1:ILEN+2),'(I2)') JENS
        ELSEIF(JENS.GT.99.AND.JENS.LE.999) THEN
          WRITE(FILENAMEOUUA(ILEN+1:ILEN+3),'(I3)') JENS
        ELSE
          WRITE(IOUPR,'('' >> ADD_P2C: ERROR JENS GT 999'')')
          GOTO 999
        ENDIF
C
        KRET=0
        CALL PBOPEN (IOUT_PSP,FILENAMEOUUA,'W',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9905) IOUT_PSP,FILENAMEOUUA,KRET
          GOTO 999
        ENDIF
        IF(LDEBU) 
     2    WRITE(IOUPR,'('' >> ADD_P2C: JENS='',I3,'' JPERT='',I3,
     3        '' output file='',A16)') JENS,JPERT,FILENAMEOUUA
C
C     3.4 - read perturbation upper air spectral field from unit IIN_PSP;
C         - replace ln(ps) with the original perturbation ln(ps);
C         - add upper air perturbations to unperturbed upper air field.
C
        IFIELD=0
  341   CONTINUE
        KRET=0
C
C     - read one record
C
        CALL PBGRIB (IIN_PSP,IARRAY,NARRAY*NBYTES,KSIZE,KRET)
        IF(KRET.EQ.0) THEN
          IFIELD=IFIELD+1
C
C     - decode
C
          KRET=0
          CALL GRIBEX 
     2         (KSEC0P(1,IFIELD),KSEC1P(1,IFIELD),KSEC2P(1,IFIELD),
     3          PSEC2P(1,IFIELD),KSEC3P(1,IFIELD),PSEC3P(1,IFIELD),
     4          KSEC4P(1,IFIELD),FIELDP(1,IFIELD),NSH2O,
     5          IARRAY,NARRAY,KWORD,'D',KRET)
          IF(KRET.NE.0) THEN
            WRITE(IOUPR,9915) KRET
            print *,'GRIBEX decoding ERROR'
            GOTO 999
          ENDIF
C
C     - print out data information
C
          IF(LDEBU) THEN
            WRITE(IOUPR,9910) IFIELD
C           CALL GRPRS1(KSEC0P(1,IFIELD),KSEC1P(1,IFIELD))
C           CALL GRPRS2(KSEC0P(1,IFIELD),KSEC2P(1,IFIELD),
C    2                  PSEC2P(1,IFIELD))
          ENDIF
          GOTO 341
        ELSEIF(KRET.EQ.-1) THEN
          IF(LDEBU) WRITE(IOUPR,9920) IIN_PSP, KRET
          IF(IFIELD.LE.NFIELD) THEN
            IF(LDEBU) WRITE(IOUPR,9921) IFIELD,NFIELD
          ELSEIF(IFIELD.GT.NFIELD) THEN
            WRITE(IOUPR,9930) IFIELD,NFIELD
            GOTO 999
          ENDIF
        ELSE
          WRITE(IOUPR,9940) IIN_PSP,KRET
          GOTO 999
        ENDIF
C
C     - replace lnps of the perturbation file, which was defined as
C       lnps(pert..on) plus lnps-con, with the original lnps(pert..on)
C
        CALL SWAP_LNSP (LDEBU,IOUPR,NRESI,NRESO,NSH2I,
     2                  NSH2O,NLEVI,NFIELD,
     3                  ZSPP01,FIELDP,KSEC1P,KSEC2P)
C
C     - write into output unit the perturbed initial condition, 
C       after adding perturbation to the control
C
C       ------------------
        DO JFIELDP=1,NFIELD
C       ------------------
          IRES=KSEC2P(2,JFIELDP)
          NTRUN=(IRES+1)*(IRES+2)
          NPARAM=KSEC1P(6,JFIELDP)
          NLEV=KSEC1P(8,JFIELDP)

          SEARCH_LOOP:DO JFIELD=1,NFIELD
            IF( (KSEC1(6,JFIELD).EQ.NPARAM).AND.
     S           (KSEC1(8,JFIELD).EQ.NLEV) ) THEN
              NFICON=JFIELD
              EXIT SEARCH_LOOP
            ELSE
              IF( JFIELD.EQ.NFIELD ) GOTO 999
            ENDIF
          ENDDO SEARCH_LOOP

C
C     - add perturbation
C
          IF(LDEBU) 
     2      WRITE(IOUPR,9960) JFIELDP,KSEC1P(6,JFIELDP),
     3         KSEC2P(2,JFIELDP)
          IF( NPARAM.NE.129 ) THEN 
            DO JN=1,NTRUN
              FIELDP(JN,JFIELDP)=FIELDP(JN,JFIELDP)+FIELD(JN,NFICON)
            ENDDO
          ELSE
            DO JN=1,NTRUN
              FIELDP(JN,JFIELDP)=FIELD(JN,NFICON)
            ENDDO
          ENDIF
C
C     - check some elements of sector 1:
C       - KSEC1P(39,..)=61 for perturbation
C       - KSEC1P(40,..)=1035 for ensemble fc
C       - KSEC1P(42,..)=ensemble fc number
C       - KSEC1P(43,..)=total num of fc in ensemble (including control)
C
          IF(LDEBU) THEN
            WRITE(IOUPR,9951) JFIELDP
            WRITE(IOUPR,9952) KSEC1P(39,JFIELDP),KSEC1P(40,JFIELDP),
     3                      KSEC1P(42,JFIELDP),KSEC1P(43,JFIELDP)
          ENDIF
C
C     - redefine KSEC1P(39,..) to identify a perturbed analysis (60):
C       - KSEC1P(39,..)=60 for perturbed analysis 
C
          KSEC1P(39,JFIELDP)=60
C
          IF(LDEBU) THEN
            WRITE(IOUPR,9951) JFIELDP
            WRITE(IOUPR,9953) KSEC1P(39,JFIELDP),KSEC1P(40,JFIELDP),
     3                      KSEC1P(42,JFIELDP),KSEC1P(43,JFIELDP)
          ENDIF
C
C     - code
C
          DO JARRAY=1,NARRAY
            IARRAY(JARRAY)=0
          ENDDO
          KRET=0
          CALL GRIBEX 
     2         (KSEC0P(1,JFIELDP),KSEC1P(1,JFIELDP),KSEC2P(1,JFIELDP),
     3          PSEC2P(1,JFIELDP),KSEC3P(1,JFIELDP),PSEC3P(1,JFIELDP),
     4          KSEC4P(1,JFIELDP),FIELDP(1,JFIELDP),NSH2O,
     5          IARRAY,NARRAY,KWORD,'C',KRET)
          IF(KRET.NE.0) THEN
            WRITE(IOUPR,9915) KRET
            print *,'GRIBEX coding ERROR'
            GOTO 999
          ENDIF
C
C
C     - write
C
          CALL PBWRITE(IOUT_PSP,IARRAY,KWORD*NBYTES,KRET)
          IF(KRET.GE.0) THEN
            IF(LDEBU) WRITE(IOUPR,9970) IOUT_PSP,KRET
          ELSEIF(KRET.LT.0) THEN
            WRITE(IOUPR,9980) IOUT_PSP,KRET
            GOTO 999
          ENDIF
C       ------------------
        ENDDO
C       ------------------
C
C     3.5 Close
C     
        KRET=0
        CALL PBCLOSE (IIN_PSP,KRET) 
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9950) IIN_PSP,FILENAMEINUA,KRET
          GOTO 999
        ENDIF
C
        KRET=0
        CALL PBCLOSE (IOUT_PSP,KRET) 
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9950) IOUT_PSP,FILENAMEOUUA,KRET  
          GOTO 999
        ENDIF
C     --------------
      ENDDO    
C     --------------
C     -----------------------------------------------------------------
C
C     4. Re-define sectors for unperturbed and perturbed surface fields
C
      IF(LDEBU) WRITE(IOUPR,9955)
C
C     4.1 Read surface fields from unit IIN_SU
C
      IFIELD=0
  411 CONTINUE
      KRET=0
C
C     - read one record
C
      CALL PBGRIB (IIN_SU,IARRAY,NARRAY*NBYTES,KSIZE,KRET)
      IF(KRET.EQ.0) THEN
        IFIELD=IFIELD+1
C
C     - decode
C
        KRET=0
        CALL GRIBEX (KSEC0(1,IFIELD),KSEC1(1,IFIELD),KSEC2(1,IFIELD),
     2               PSEC2(1,IFIELD),KSEC3(1,IFIELD),PSEC3(1,IFIELD),
     3               KSEC4(1,IFIELD),FIELDSU(1,IFIELD),NSURF,
     4               IARRAY,NARRAY,KWORD,'D',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9915) KRET
          print *,'GRIBEX decoding ERROR'
          GOTO 999
        ENDIF
C
C     - print out data information
C
        IF(LDEBU) THEN
          WRITE(IOUPR,9910) IFIELD
C         CALL GRPRS1(KSEC0(1,IFIELD),KSEC1(1,IFIELD))
C         CALL GRPRS2(KSEC0(1,IFIELD),KSEC2(1,IFIELD),PSEC2(1,IFIELD))
        ENDIF
        GOTO 411
      ELSEIF(KRET.EQ.-1) THEN
        IF(LDEBU) WRITE(IOUPR,9920) IIN_SU, KRET
        IF(IFIELD.LE.NFIELDSU) THEN
          IF(LDEBU) WRITE(IOUPR,9922) IFIELD,NFIELDSU
        ELSEIF(IFIELD.GT.NFIELDSU) THEN
          WRITE(IOUPR,9931) IFIELD,NFIELDSU
C         GOTO 999
        ENDIF
      ELSE
        WRITE(IOUPR,9940) IIN_SU,KRET
        GOTO 999
      ENDIF
C
      NFIELDSUREAD=IFIELD
C
C     4.2 Write onto output files after changing some parameters
C
C     --------------
      DO JENS=0,NENS
C     --------------
C
C     - define output surface file name
C

        ILEN=INDEX(FILEROOTOUSU,' ')-1
        FILENAMEOUSU=FILEROOTOUSU(1:ILEN)

        IF(JENS.LE.9) THEN
          WRITE(FILENAMEOUSU(ILEN+1:ILEN+1),'(I1)') JENS
        ELSEIF(JENS.GT.9.AND.JENS.LE.99) THEN
          WRITE(FILENAMEOUSU(ILEN+1:ILEN+2),'(I2)') JENS
        ELSEIF(JENS.GT.99.AND.JENS.LE.999) THEN
          WRITE(FILENAMEOUSU(ILEN+1:ILEN+3),'(I3)') JENS
        ELSE
          WRITE(IOUPR,'('' >> ADD_P2C: ERROR JENS GT 999'')')
          GOTO 999
        ENDIF

C
C     - open output file
C
        KRET=0
        CALL PBOPEN (IOUT_PSU,FILENAMEOUSU,'W',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9905) IOUT_PSU,FILENAMEOUSU,KRET
          GOTO 999
        ENDIF
        IF(LDEBU) WRITE(IOUPR,'('' >> ADD_P2C: JENS='',I3,
     2            '' output file='',A16)') JENS,FILENAMEOUSU
C
C     - write into output unit the perturbed initial condition, 
C       after changing some parameters
C
C       ------------------------
        DO JFIELD=1,NFIELDSUREAD
C       ------------------------
C
C     - redefine some elements of sector 1:
C       - KSEC1(39,..)=60 for perturbed analysis 
C       - KSEC1(40,..)=1035 for ensemble fc
C       - KSEC1(42,..)=ensemble fc number
C       - KSEC1(43,..)=total num of fc in ensemble (including control)
C
          IF(LDEBU) THEN
            WRITE(IOUPR,9951) JFIELD
            WRITE(IOUPR,9952) KSEC1(39,JFIELD),KSEC1(40,JFIELD),
     2                      KSEC1(42,JFIELD),KSEC1(43,JFIELD)
          ENDIF
          KSEC1(39,JFIELD)=60
          KSEC1(40,JFIELD)=1035
          KSEC1(42,JFIELD)=JENS
          KSEC1(43,JFIELD)=NENS+1
          IF(LDEBU) 
     2      WRITE(IOUPR,9953) KSEC1(39,JFIELD),KSEC1(40,JFIELD),
     3                      KSEC1(42,JFIELD),KSEC1(43,JFIELD)
C
C     - code
C
          DO JARRAY=1,NARRAY
            IARRAY(JARRAY)=0
          ENDDO
C
C     - recopy the data (necessary due to overwriting while encoding)
C
          DO JSURF=1,NSURF
            FIELDSUP(JSURF)=FIELDSU(JSURF,JFIELD)
          ENDDO
          KRET=0
          CALL GRIBEX 
     2         (KSEC0(1,JFIELD),KSEC1(1,JFIELD),KSEC2(1,JFIELD),
     3          PSEC2(1,JFIELD),KSEC3(1,JFIELD),PSEC3(1,JFIELD),
     4          KSEC4(1,JFIELD),FIELDSUP,NSURF,
     5          IARRAY,NARRAY,KWORD,'C',KRET)
          IF(KRET.NE.0) THEN
            WRITE(IOUPR,9915) KRET
            print *,'GRIBEX coding ERROR'
            GOTO 999
          ENDIF
C
C     - write
C
          CALL PBWRITE(IOUT_PSU,IARRAY,KWORD*NBYTES,KRET)
          IF(KRET.GE.0) THEN
            IF(LDEBU) WRITE(IOUPR,9970) IOUT_PSU,KRET
          ELSEIF(KRET.LT.0) THEN
            WRITE(IOUPR,9980) IOUT_PSU,KRET
            GOTO 999
          ENDIF
C       ------------------------
        ENDDO
C       ------------------------
C
C     - close output file
C
        KRET=0
        CALL PBCLOSE (IOUT_PSU,KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,9950) IOUT_PSU,FILENAMEOUSU,KRET
          GOTO 999
        ENDIF
C     --------------
      ENDDO
C     --------------
C-----------------------------------------------------------------------
C
C     5. Close input files
C
      CLOSE(IIN_RP)
      KRET=0
      CALL PBCLOSE (IIN_UA,KRET) 
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9950) IIN_UA,FILENAMEUA,KRET
        GOTO 999
      ENDIF
C
      KRET=0
      CALL PBCLOSE (IIN_SU,KRET) 
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9950) IIN_SU,FILENAMESU,KRET  
        GOTO 999
      ENDIF
C-----------------------------------------------------------------------
 9905 FORMAT(' >> ADD_P2C: ERROR - PBOPEN failed, UNIT=',I2,' FILE=',
     2        A50,' KRET=',I5)
 9910 FORMAT(' >> ADD_P2C: GRIBEX decoding - IFIELD= ',I5)
 9915 FORMAT(' >> ADD_P2C: GRIBEX ERROR - KRET= ',I5)
 9920 FORMAT(' >> ADD_P2C: EOF - PBGRIB, UNIT=',I8,
     2        ' KRET=',I5)
 9921 FORMAT(' >> ADD_P2C: IFIELD LE NFIELD - ',2(1X,I8))
 9922 FORMAT(' >> ADD_P2C: IFIELD LE NFIELDSU - ',2(1X,I8))
 9930 FORMAT(' >> ADD_P2C: ERROR - IFIELD GT NFIELD - ',2(1X,I8))
 9931 FORMAT(' >> ADD_P2C: ERROR - IFIELD GT NFIELDSU - ',2(1X,I8))
 9940 FORMAT(' >> ADD_P2C: ERROR - PBGRIB failed, UNIT=',I2,
     2        ' KRET=',I5)
 9941 FORMAT(' >> ADD_P2C: JN - full field - perturbation -',
     2       ' JFIELD=',I8,' - par= ',I8,' - J pent resol= ',I8)
 9942 FORMAT(1X,I8,2(2X,E12.5))
 9950 FORMAT(' >> ADD_P2C: ERROR - PBCLOSE failed, UNIT=',I2,' FILE=',
     2        A50,' KRET=',I5)
 9951 FORMAT(' >> ADD_P2C: KSEC1P(39-40-42-43) -',
     2       ' JFIELD= ',I8)
 9952 FORMAT('    - old values= ',4(1X,I8))
 9953 FORMAT('    - new values= ',4(1X,I8))
 9955 FORMAT(' >> ADD_P2C: SURFACE FIELDS')
 9960 FORMAT(' >> ADD_P2C: add C(d) to perturbation - ',
     2       ' JFIELD=',I8,' - par= ',I8,' - J pent resol= ',I8)
 9962 FORMAT(' >> ADD_P2C: FIELD NOT FOUND ....',
     2       ' JFIELD=',I8,' - par= ',I8,' - lev= ',I8)
 9970 FORMAT(' >> ADD_P2C: PBWRITE on UNIT=',I8,
     2        ' nbytes written KRET=',I8)
 9980 FORMAT(' >> ADD_P2C: ERROR - PBWRITE failed, UNIT=',I2,
     2        ' KRET=',I5)
CCCCCCCCC
 9998 FORMAT('  ',(10E10.3))
C-----------------------------------------------------------------------

      GOTO 1000

 999  CONTINUE
      CALL SETRCD(1)

 1000 CONTINUE
      DEALLOCATE(KSEC0)
      DEALLOCATE(KSEC1)
      DEALLOCATE(KSEC2)
      DEALLOCATE(KSEC3)
      DEALLOCATE(KSEC4)

      DEALLOCATE(KSEC0P)
      DEALLOCATE(KSEC1P)
      DEALLOCATE(KSEC2P)
      DEALLOCATE(KSEC3P)
      DEALLOCATE(KSEC4P)

      DEALLOCATE(ZSPVOR1)
      DEALLOCATE(ZSPDIV1)
      DEALLOCATE(ZSPT1)
      DEALLOCATE(ZSPP01)
      DEALLOCATE(ZSPP02)

      DEALLOCATE(SPVOR)
      DEALLOCATE(SPDIV)
      DEALLOCATE(SPT)
      DEALLOCATE(SPP0)

      DEALLOCATE(FIELDP)
      DEALLOCATE(FIELD)

      DEALLOCATE(PSEC2)
      DEALLOCATE(PSEC3)
      DEALLOCATE(PSEC2P)
      DEALLOCATE(PSEC3P)

      STOP
      END

C-----------------------------------------------------------------------
C   END MAIN .......
C-----------------------------------------------------------------------

C=======================================================================
C
      SUBROUTINE SWAP_LNSP (LDEBU,IOUPR,NRESI,NRESO,NSH2I,
     2                      NSH2O,NLEVI,NFIELD,
     2                      ZSPP01,FIELDP,KSEC1P,KSEC2P)
C
C=======================================================================
C     Re-define lnps(pert..on) correctly.
C-----------------------------------------------------------------------
      INTEGER KSEC1P(512,NFIELD), KSEC2P(512,NFIELD)
      REAL FIELDP(NSH2O,NFIELD), ZSPP01(NSH2I), ZSPP02(NSH2O)
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Expansion loop for the NENS+1 perturbed forecasts
C
      IF(LDEBU) THEN
        WRITE(IOUPR,9900)
        WRITE(IOUPR,9910) (ZSPP01(I), I=1,10)
      ENDIF
C
      CALL INCREASE(ZSPP01,ZSPP02,NRESI+1,NRESO+1)
C
      IF(LDEBU) THEN
        WRITE(IOUPR,9920)
        WRITE(IOUPR,9910) (ZSPP02(I), I=1,10)
      ENDIF
C
C     2, Re-define lnps
C
C     ------------------
      DO JFIELD=1,NFIELD
C     ------------------
        IRES=KSEC2P(2,JFIELD)
        NTRUN=(IRES+1)*(IRES+2)
        IF(KSEC1P(6,JFIELD).EQ.152) THEN
          IF(LDEBU)
     2      WRITE(IOUPR,9950) JFIELD,KSEC1P(6,JFIELD),KSEC2P(2,JFIELD)
          DO JN=1,NTRUN
            FIELDP(JN,JFIELD)=ZSPP02(JN)
          ENDDO
        ENDIF
C     ------------------
      ENDDO
C     ------------------
C-----------------------------------------------------------------------
 9900 FORMAT(' >> Sub SWAP_LNSP: input lnsp PERTURBATION')
 9910 FORMAT(10(1X,E9.3))
 9920 FORMAT(' >> Sub SWAP_LNSP: output lnsp PERTURBATION')
 9950 FORMAT(' >> Sub SWAP_LNSP: swap lnps - ',
     2       ' JFIELD=',I8,' - par= ',I8,' - J pent resol= ',I8)
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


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

