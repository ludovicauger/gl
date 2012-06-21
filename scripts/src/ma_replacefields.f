      PROGRAM MA_REPLACE
C================================================================                                                                      
C    Program  ma_replace                                              
C    --------------------                                                     
C                                                                      
C    Purpose:   Replace EC analysis with MA fields (some fields)
C    -------     
C                                                                      
C    Usage  : ma_replace [-i ana_in] [-o ana_out] [-r ana_rep] 
C    -----              [-f fields] -c ana_centres [-C consensus]
C
C    Parameters: -i: ana_in - ECMWF analysis on model levels
C                              default fort.10
C                -o: ana_out - output analysis on model levels
C                              default fort.11
C                -r: ana_rep - MA analysis on model levels
C                              default fort.20
C                -f: fields - identifies which fields to replace
C                              default T,VO,D
C                -c: ana_centres - which centre(s) (ncep_mfr_ukm_dwd)
C                                  separate with underscore
C                -C: consensus - set consensus on (1) or off 
C                                (0 - default)     
C    Restrictions:  
C                   all fields must be on same (Gaussian/Sp) grid 
C                   only works for default fields so far                        
C                            
C===================================================================
C
      IMPLICIT NONE
C
      INTEGER OPTVAL
      INTEGER GETOPT
      LOGICAL HEADEROPT
      CHARACTER OPTIONS*13
      DATA OPTIONS/'i:o:r:f:c:C:h'/
      CHARACTER ARG*1000
      CHARACTER OPTLET*1
C
      INTEGER INCENTRES,IDWD,INCEP,IUKM,IMFR,ICONSENSUS
      INTEGER NLEVPAR, NMODLEV,JLEV,NGP,JGP,JPAR,NPAR
      INTEGER, ALLOCATABLE :: IPAR(:)
      REAL, ALLOCATABLE :: ZREPAN(:,:,:)
      CHARACTER CINAN*128, COUTAN*128, CREPAN*128, CFLDS*10
      CHARACTER CENTRES*30
C
      PRINT*,'=================='
      PRINT*,'PROGRAM MA_REPLACE'
C
C     Set defaults
C
      CINAN='fort.10'
      COUTAN='fort.11'
      CREPAN='fort.20'
      CFLDS='TVOD'
      ICONSENSUS=0
      HEADEROPT=.FALSE.
C
C read input options
C
  10  CONTINUE
      OPTVAL=GETOPT(OPTIONS,ARG)
      OPTLET=CHAR(OPTVAL)
      IF(OPTVAL.GT.0) THEN
        IF(OPTLET.EQ.'i')  THEN
          CINAN=ARG
        ELSEIF(OPTLET.EQ.'o') THEN
          COUTAN=ARG
        ELSEIF(OPTLET.EQ.'r') THEN
          CREPAN=ARG
        ELSEIF(OPTLET.EQ.'f') THEN
          CFLDS=ARG
        ELSEIF(OPTLET.EQ.'c') THEN
          CENTRES=ARG
        ELSEIF(OPTLET.EQ.'C') THEN
          READ(ARG,'(I2)') ICONSENSUS
        ELSEIF(OPTLET.EQ.'h') THEN
          HEADEROPT=.TRUE.
        ELSE
          PRINT*,'MA_REPLACE: wrong input options'
          CALL ABORT
        ENDIF
        GOTO 10
      ENDIF
C
C  identify which centres
C
      IDWD=MIN(1,INDEX(CENTRES,'dwd'))
      INCEP=MIN(1,INDEX(CENTRES,'ncep'))
      IUKM=MIN(1,INDEX(CENTRES,'ukm'))
      IMFR=MIN(1,INDEX(CENTRES,'mfr'))
C
C check at least one centre requested (else abort)
      INCENTRES=IDWD+INCEP+IUKM+IMFR
      IF(INCENTRES.EQ.0) THEN       
        PRINT*,'No centres recognised. ABORT job.'
        CALL ABORT
      ENDIF
      IF(INCENTRES.GT.1) ICONSENSUS=1
C
      IF(CFLDS.EQ.'TVOD') THEN
        NPAR=3
        ALLOCATE(IPAR(NPAR))  
        IPAR(1)=130
        IPAR(2)=138
        IPAR(3)=155
      ELSEIF(CFLDS.EQ.'TVODP') THEN
        NPAR=4
        ALLOCATE(IPAR(NPAR))  
        IPAR(1)=130
        IPAR(2)=138
        IPAR(3)=155
        IPAR(4)=152
      ELSEIF(CFLDS.EQ.'Q') THEN
        NPAR=1
        ALLOCATE(IPAR(NPAR))  
        IPAR(1)=133
      ELSE
        PRINT*,'MA_FILTER: FIELD TYPE NOT RECOGNISED. CFLDS=',CFLDS
        CALL ABORT       
      ENDIF
C
      PRINT*,'INPUT FILE = ',CINAN
      PRINT*,'OUTPUT FILE = ',COUTAN
      PRINT*,'REPLACEMENT FILE = ',CREPAN
      PRINT*,'FIELDS = ',CFLDS
      PRINT*,'idwd=',IDWD,' incep=',INCEP,
     &                ' imfr=',IMFR,' iukm=',IUKM
      PRINT*,'ICONSENSUS = ',ICONSENSUS
C
C     Get grid info
C
      CALL GETNGP(CINAN,NGP)
C
      PRINT*,"Resolution info for ana_in:"
      PRINT*,'NGP = ',NGP
C
C     Get number of levels
C
      CALL GETNLEV(CINAN,NLEVPAR)
      NMODLEV=(NLEVPAR/2) - 1
      PRINT*,'NMODLEV = ',NMODLEV
C
C  read replacement fields
C
      ALLOCATE(ZREPAN(NGP,NMODLEV,NPAR))
      DO JPAR=1,NPAR
        CALL READFLDS(CREPAN,ZREPAN(1,1,JPAR),NGP,NMODLEV,IPAR(JPAR))
      ENDDO
C
C     read and replace fields in EC analysis
C
      CALL REPLACE(CINAN,COUTAN,ZREPAN,NGP,NMODLEV,NPAR,IPAR,
     &             IDWD,INCEP,IUKM,IMFR,ICONSENSUS,HEADEROPT)
C
      STOP
      END
C=========================================================== 
      SUBROUTINE GETNGP(CIN,NGP)
      IMPLICIT NONE
      CHARACTER*128  CIN 
      INTEGER NRES, IVAL
      INTEGER NLAT, NGP, IRED,JLAT
      INTEGER, ALLOCATABLE :: NLON(:)
      REAL, ALLOCATABLE :: ZLON(:)
      REAL ZVAL
C  check grid type
      CALL GETHEADINF(CIN,'K',2,1,IVAL,ZVAL,1)
      IF(IVAL.EQ.50) THEN
C  get spectral resolution
        CALL GETHEADINF(CIN,'K',2,2,NRES,ZVAL,1)
        NGP=(NRES+1)*(NRES+2)
      ELSEIF(IVAL.EQ.4) THEN
C  get number of Gaussian latitudes
        CALL GETHEADINF(CIN,'K',2,3,NLAT,ZVAL,1)
        ALLOCATE(NLON(NLAT))
C  check if regular or reduced grid
        CALL GETHEADINF(CIN,'K',2,17,IRED,ZVAL,1) 
C  get number of longitudes on each row
        IF(IRED.EQ.0) THEN
          PRINT*,'REGULAR GAUSSIAN GRID'
          CALL GETHEADINF(CIN,'K',2,2,IVAL,ZVAL,1)
          NLON(:)=IVAL
          NGP=NLAT*IVAL
        ELSEIF(IRED.EQ.1) THEN
          PRINT*,'REDUCED GAUSSIAN GRID'
          ALLOCATE(ZLON(NLAT))
          CALL GETHEADINF(CIN,'K',2,23,NLON,ZLON,NLAT)
          NGP=0
          DO JLAT=1,NLAT
            NGP=NGP+NLON(JLAT)
          ENDDO 
        ELSE
          PRINT *,' INPUT GAUSSIAN GRID TYPE NOT RECOGNISED'
          CALL ABORT
        ENDIF        
      ELSE
        PRINT *,' INPUT DATA NOT ON SPECTRAL OR GAUSSIAN GRID'
        CALL ABORT
      ENDIF
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE GETSPRES(CIN,NRES,NSPEC2)
      IMPLICIT NONE
      CHARACTER*128  CIN 
      INTEGER NRES, NSPEC2, IVAL
      REAL ZVAL
C  check that grid is spectral
      CALL GETHEADINF(CIN,'K',2,1,IVAL,ZVAL,1)
      IF(IVAL.NE.50) THEN
        PRINT *,' INPUT DATA NOT ON SPECTRAL GRID'
        CALL ABORT
      ENDIF
C  get spectral resolution
      CALL GETHEADINF(CIN,'K',2,2,NRES,ZVAL,1)
      NSPEC2=(NRES+1)*(NRES+2)
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE GETGRIDPAR(CINGG,NLON,NLAT,NGP)
      IMPLICIT NONE
      CHARACTER*128  CINGG  
      INTEGER NLAT, IVAL, NGP, NLON(NLAT), IRED,JLAT
      REAL ZVAL, ZLON(NLAT)
C  check that grid is gaussian
      CALL GETHEADINF(CINGG,'K',2,1,IVAL,ZVAL,1)
      IF(IVAL.NE.4) THEN
        PRINT *,' INPUT DATA NOT IN GAUSSIAN GRID'
        CALL ABORT
      ENDIF
C  get number of Gaussian latitudes
      CALL GETHEADINF(CINGG,'K',2,3,IVAL,ZVAL,1)
      IF(IVAL.NE.NLAT) THEN
        PRINT *,' WRONG NUMBER OF GAUSSIAN LATITUDES'
        CALL ABORT
      ENDIF
C  check if regular or reduced grid
      CALL GETHEADINF(CINGG,'K',2,17,IRED,ZVAL,1)
C  get number of longitudes on each row
      IF(IRED.EQ.0) THEN
        PRINT*,'REGULAR GAUSSIAN GRID'
        CALL GETHEADINF(CINGG,'K',2,2,IVAL,ZVAL,1)
        NLON(:)=IVAL
        NGP=NLAT*IVAL
      ELSEIF(IRED.EQ.1) THEN
        PRINT*,'REDUCED GAUSSIAN GRID'
        CALL GETHEADINF(CINGG,'K',2,23,NLON,ZLON,NLAT)
        NGP=0
        DO JLAT=1,NLAT
          NGP=NGP+NLON(JLAT)
        ENDDO 
      ELSE
        PRINT *,' INPUT GAUSSIAN GRID TYPE NOT RECOGNISED'
        CALL ABORT
      ENDIF 
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE GETNLEV(CINLEV,NLEVPAR)
      IMPLICIT NONE
      CHARACTER*128  CINLEV  
      INTEGER NLEVPAR
      REAL ZVAL
C  get number of model levels and check >0
      CALL GETHEADINF(CINLEV,'K',2,12,NLEVPAR,ZVAL,1)
      IF(NLEVPAR.EQ.0) THEN
        PRINT *,' NO VERTICAL COORDINATE PARAMETERS'
        CALL ABORT
      ENDIF
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE GETHEADINF(CINGG,CSEC,NSEC,NSEC1,IVAL,ZVAL,NVAL)
      IMPLICIT NONE
      INTEGER NBYTES, NGRIB
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER NSEC, NSEC1, NVAL, IVAL(NVAL)
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(1)
      REAL ZVAL(NVAL)
      INTEGER IUNIT1, NSEC2
      CHARACTER*128  CINGG 
      CHARACTER  CSEC*1
C
C     Open input file.
C
      CALL PBOPEN(IUNIT1, CINGG, 'r', KRET)
      IF ( KRET.NE.0 ) THEN
        PRINT *,' PBOPEN failed: KRET = ',KRET
        CALL ABORT
      ENDIF
C
C read grib field
C
      CALL PBGRIB(IUNIT1,IGRIB,NGRIB*NBYTES,KOUTLEN,KRET)
      IF(KRET.NE.0) THEN
        PRINT *,' ERROR IN INPUT GRIB FILE: KRET = ',KRET
        CALL ABORT
      ENDIF
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &               ZSEC4,1,IGRIB,NGRIB,KWORD,'I',KRET)
C
      IVAL=0
      ZVAL=0.0
      NSEC2=NSEC1+NVAL-1
      IF(CSEC.EQ.'K'.AND.NSEC.EQ.1.AND.NSEC1.LE.512) THEN
        IVAL(:)=ISEC1(NSEC1:NSEC2)
      ELSEIF(CSEC.EQ.'K'.AND.NSEC.EQ.2.AND.NSEC1.LE.1046) THEN
        IVAL(:)=ISEC2(NSEC1:NSEC2)
      ELSEIF(CSEC.EQ.'K'.AND.NSEC.EQ.3.AND.NSEC1.LE.2) THEN
        IVAL(:)=ISEC3(NSEC1:NSEC2)
      ELSEIF(CSEC.EQ.'K'.AND.NSEC.EQ.4.AND.NSEC1.LE.42) THEN
        IVAL(:)=ISEC4(NSEC1:NSEC2)
      ELSEIF(CSEC.EQ.'Z'.AND.NSEC.EQ.2.AND.NSEC1.LE.212) THEN
        ZVAL(:)=ZSEC2(NSEC1:NSEC2)
      ELSEIF(CSEC.EQ.'Z'.AND.NSEC.EQ.3.AND.NSEC1.LE.2) THEN
        ZVAL(:)=ZSEC3(NSEC1:NSEC2)
      ELSE
        PRINT *,' INCORRECT REQUEST FOR HEADER INFO'
        PRINT *,CSEC,NSEC,NSEC1
        CALL ABORT
      ENDIF 
C
      CALL PBCLOSE(IUNIT1, KRET)
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE READFLDS(CINGRIB,ZFLD,NGP,NLEV,IPAR)
      IMPLICIT NONE
      INTEGER NBYTES, NGRIB, NGP, NLEV, IPAR
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER JFLD
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(1)
      REAL ZFLD(NGP,NLEV)
      INTEGER IUNIT1
      CHARACTER*128  CINGRIB 
C
C     Open input file.
C
      CALL PBOPEN(IUNIT1, CINGRIB, 'r', KRET)
      IF ( KRET.NE.0 ) THEN
        PRINT *,' PBOPEN failed: KRET = ',KRET
        CALL ABORT
      ENDIF
C
C read grib field
C
      JFLD=0
      DOREAD: DO
        CALL PBGRIB(IUNIT1,IGRIB,NGRIB*NBYTES,KOUTLEN,KRET)
        IF(KRET.EQ.-1) THEN
C          PRINT *,' END OF INPUT GRIB FILE: KRET = ',KRET
          EXIT DOREAD
        ELSEIF(KRET.NE.0) THEN
          PRINT *,' ERROR IN INPUT GRIB FILE: KRET = ',KRET
          CALL ABORT
        ENDIF
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &               ZSEC4,1,IGRIB,NGRIB,KWORD,'I',KRET)
        IF(ISEC1(7) .NE. 109) THEN
          PRINT *,'ERROR IN FILE',CINGRIB
          PRINT *,'NOT MODEL LEVEL DATA. ISEC1(7) = ',ISEC1(7)
          CALL ABORT
        ENDIF       
        IF(ISEC1(6).EQ.IPAR) THEN
          JFLD=JFLD+1  
          IF(JFLD.NE.ISEC1(8)) THEN
            PRINT *,' MISMATCH LEVELS: EXPECTED,FOUND ',JFLD,ISEC1(8)
            CALL ABORT
          ENDIF
          CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &             ZFLD(1,JFLD),NGP,IGRIB,NGRIB,KWORD,'D',KRET)
          IF ( KRET.GT.0 ) THEN
            PRINT *,' GRIBEX failed: KRET = ',KRET
            CALL ABORT
          ENDIF
          IF ( ISEC4(1).NE.NGP ) THEN
            PRINT *,' GRIBEX: UNEXPECTED NUMBER OF DATA VALUES '
            PRINT*,'NGP = ',NGP,' ISEC4(1) = ',ISEC4(1)
            CALL ABORT
          ENDIF
          IF(JFLD.EQ.NLEV) EXIT DOREAD 
        ENDIF
      ENDDO DOREAD
      PRINT*,'PARAMETER ',IPAR
      PRINT*,'NUMBER OF FIELDS READ IN = ',JFLD
      IF ( JFLD.EQ.0 ) THEN
        PRINT *,' NO FIELDS FOUND'
        CALL ABORT
      ENDIF
C
      CALL PBCLOSE(IUNIT1, KRET)
C
      RETURN
      END

C=========================================================== 
      SUBROUTINE REPLACE(CINGRIB,COUTGRIB,ZREPAN,NGP,NLEV,NPAR,IPAR,
     &      IDWD,INCEP,IUKM,IMFR,ICONSENSUS,HEADEROPT)
      IMPLICIT NONE
      LOGICAL HEADEROPT
      INTEGER NBYTES, NGRIB, NGP, NLEV, NPAR
      INTEGER IDWD,INCEP,IUKM,IMFR,ICONSENSUS
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER JFLD, JPAR, JLEV, IREP
      INTEGER IPAR(NPAR)
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(1)
      REAL ZANA(NGP)
      REAL ZREPAN(NGP,NLEV,NPAR)
      INTEGER IUNIT1,IUNIT2
      CHARACTER*128  CINGRIB, COUTGRIB
C
C     Open input file.
C
      CALL PBOPEN(IUNIT1, CINGRIB, 'r', KRET)
      IF ( KRET.NE.0 ) THEN
        PRINT *,' PBOPEN failed: KRET = ',KRET
        CALL ABORT
      ENDIF
C
C     Open output file.
C
      CALL PBOPEN(IUNIT2, COUTGRIB, 'w', KRET)
      IF ( KRET.NE.0 ) THEN
        PRINT *,' PBOPEN failed: KRET = ',KRET
        CALL ABORT
      ENDIF 
C
C read grib field
C
      JFLD=0
      DOREAD: DO
        CALL PBGRIB(IUNIT1,IGRIB,NGRIB*NBYTES,KOUTLEN,KRET)
        IF(KRET.EQ.-1) THEN
          PRINT *,' END OF INPUT GRIB FILE: KRET = ',KRET
          EXIT DOREAD
        ELSEIF(KRET.NE.0) THEN
          PRINT *,' ERROR IN INPUT GRIB FILE: KRET = ',KRET
          CALL ABORT
        ENDIF
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &               ZANA,NGP,IGRIB,NGRIB,KWORD,'D',KRET)
        IF ( KRET.GT.0 ) THEN
          PRINT *,' GRIBEX failed: KRET = ',KRET
          CALL ABORT
        ENDIF
        JFLD=JFLD+1
C
C  replace fields if necessary
C
        JLEV=ISEC1(8)
        IREP=0
        DO JPAR=1,NPAR
          IF(ISEC1(6).EQ.IPAR(JPAR)) THEN
            IREP=1
            ZANA(:)=ZREPAN(:,JLEV,JPAR)
            PRINT*,'REPLACE FIELD FOR LEV, PAR ',JLEV,IPAR(JPAR)
          ENDIF
        ENDDO
        IF(IREP.EQ.0) THEN
          PRINT*,'UNCHANGED FIELD FOR LEV, PAR ',JLEV,ISEC1(6)
        ENDIF
C
C  update header info for multi-analysis
C
        IF( HEADEROPT ) THEN
          CALL MAHEADER(ISEC1,IDWD,INCEP,IUKM,IMFR,ICONSENSUS)
        ENDIF
C
C  encode and write out
C
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &             ZANA,NGP,IGRIB,NGRIB,KWORD,'C',KRET)
        IF ( KRET.NE.0 ) THEN
          PRINT *,' GRIBEX coding failed: KRET = ',KRET
          CALL ABORT
        ENDIF
        CALL PBWRITE(IUNIT2,IGRIB,KWORD*NBYTES,KRET)
        IF(KRET.EQ.-1) THEN
          PRINT *,' PBWRITE failed: KRET = ',KRET
        ENDIF
      ENDDO DOREAD
C
      PRINT*,'NUMBER OF FIELDS READ IN = ',JFLD
C
      CALL PBCLOSE(IUNIT1, KRET)
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE MAHEADER(ISEC1,IDWD,INCEP,IUKM,IMFR,ICONSENSUS)
      IMPLICIT NONE
      INTEGER IDWD,INCEP,IUKM,IMFR,ICONSENSUS
      INTEGER JCENTRE
      INTEGER ISEC1(512)
      CHARACTER CSEC*4
C
C  change header info to indicate multi-analysis data
C
      ISEC1(37)=18
      ISEC1(39)=2
      ISEC1(40)=1038
      ISEC1(42)=0
      ISEC1(43)=1
      CSEC="ECMF"
      READ(CSEC,'(A4)') ISEC1(45)
C
      IF(ICONSENSUS.EQ.0) THEN
C data from one centre
        ISEC1(46)=0
        IF(IDWD.EQ.1) THEN
          ISEC1(44)=78
        ELSEIF(INCEP.EQ.1) THEN
          ISEC1(44)=7
        ELSEIF(IUKM.EQ.1) THEN
          ISEC1(44)=74
        ELSEIF(IMFR.EQ.1) THEN
          ISEC1(44)=85
        ENDIF
      ELSE
C consensus
        ISEC1(44)=255
        JCENTRE=0
        IF(IDWD.EQ.1) THEN
          JCENTRE=JCENTRE+1
          CSEC="EDZW"
          READ(CSEC,'(A4)') ISEC1(46+JCENTRE)
        ENDIF
        IF(INCEP.EQ.1) THEN
          JCENTRE=JCENTRE+1
          CSEC="KWBC"
          READ(CSEC,'(A4)') ISEC1(46+JCENTRE)
        ENDIF
        IF(IUKM.EQ.1) THEN
          JCENTRE=JCENTRE+1
          CSEC="EGRR"
          READ(CSEC,'(A4)') ISEC1(46+JCENTRE)
        ENDIF
        IF(IMFR.EQ.1) THEN
          JCENTRE=JCENTRE+1
          CSEC="LFPW"
          READ(CSEC,'(A4)') ISEC1(46+JCENTRE)
        ENDIF
        ISEC1(46)=JCENTRE
      ENDIF
C
      RETURN
      END
