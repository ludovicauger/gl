      PROGRAM MA_VINTERP
C================================================================                                                                      
C    Program  ma_vinterp                                              
C    --------------------                                                     
C                                                                      
C    Purpose:   Interpolate multi-analysis perturbation from PL to ML
C    -------     
C                                                                      
C    Usage  : ma_vinterp [-i pert_in] [-o pert_out] [-p lnsp] [-l levs]
C    -----              
C
C    Parameters: -i: pert_in - input on pressure levels
C                              default fort.10
C                -o: pert_out - output on model levels
C                              default fort.11
C                -p: lnsp - ln(surface pressure)  
C                              default fort.20
C                -l: levs - grib field with model levels info
C                              default fort.20 (taken from lnsp) 
C
C    Restrictions:  only one parameter allowed on input file
C                   all fields must be on same (Gaussian) grid              
C                            
C===================================================================
C
      IMPLICIT NONE
C
      INTEGER OPTVAL
      INTEGER GETOPT
      CHARACTER OPTIONS*8
      DATA OPTIONS/'i:o:p:l:'/
      CHARACTER ARG*1000
      CHARACTER OPTLET*1
C
      INTEGER NPLEVMAX, NPLEVIN
      PARAMETER(NPLEVMAX=15)
      INTEGER NLAT, NLEVPAR, NMODLEV,NGP,JGP
      INTEGER, ALLOCATABLE :: NLON(:)
      REAL, ALLOCATABLE :: AML(:), BML(:), ZMLFLDS(:,:)
      REAL, ALLOCATABLE :: ZPSURF(:), ZPLFLDS(:,:)
      REAL ZPLEV(NPLEVMAX)
      CHARACTER*128  CINPLFLDS, CINLEV, CINPSURF, COUTMLFLDS
C
      PRINT*,'=================='
      PRINT*,'PROGRAM MA_VINTERP'
C
C     Set defaults
C
      CINPLFLDS='fort.10'
      CINPSURF='fort.20'
      COUTMLFLDS='fort.11'
      CINLEV='none'
C
C read input options
C
  10  CONTINUE
      OPTVAL=GETOPT(OPTIONS,ARG)
      OPTLET=CHAR(OPTVAL)
      IF(OPTVAL.GT.0) THEN
        IF(OPTLET.EQ.'i')  THEN
          CINPLFLDS=ARG
        ELSEIF(OPTLET.EQ.'o') THEN
          COUTMLFLDS=ARG
        ELSEIF(OPTLET.EQ.'p') THEN
          CINPSURF=ARG
        ELSEIF(OPTLET.EQ.'l') THEN
          CINLEV=ARG
        ELSE
          PRINT*,'MA_VINTERP: wrong input options'
          CALL ABORT
        ENDIF
        GOTO 10
      ENDIF

      IF(CINLEV.EQ.'none') THEN
        CINLEV=CINPSURF
      ENDIF
      PRINT*,'INPUT FILE = ',CINPLFLDS
      PRINT*,'OUTPUT FILE = ',COUTMLFLDS
      PRINT*,'SURFACE PRESSURE FILE = ',CINPSURF
      PRINT*,'MODEL LEVEL INFO FILE = ',CINLEV
C
C     Get grid info
C
      CALL GETGRID(CINPLFLDS,NLAT)
      ALLOCATE(NLON(NLAT))
      CALL GETGRIDPAR(CINPLFLDS,NLON,NLAT,NGP)
C
C     Get model level info
C
      CALL GETNLEV(CINLEV,NLEVPAR)
C
      NMODLEV=(NLEVPAR/2) - 1
      ALLOCATE(AML(0:NMODLEV))
      ALLOCATE(BML(0:NMODLEV))
      CALL GETLEVPAR(CINLEV,AML,BML,NMODLEV)
      PRINT*,'NMODLEV = ',NMODLEV
C
C     Read surface pressure
C
      ALLOCATE(ZPSURF(NGP))
      CALL READGRIB(CINPSURF,ZPSURF,NGP,1,152)
      DO JGP=1,NGP
        ZPSURF(JGP)=EXP(ZPSURF(JGP))
      ENDDO
C
C     Read pressure level increments
C
      ALLOCATE(ZPLFLDS(NGP,NPLEVMAX))
      CALL READPLFLDS(CINPLFLDS,ZPLFLDS,NGP,NPLEVMAX,NPLEVIN,ZPLEV)
C
C     Interpolate pressure level increments to model levels
C
      ALLOCATE(ZMLFLDS(NGP,NMODLEV))
      CALL VINTERP(ZPLFLDS,NGP,NPLEVIN,ZPLEV,
     &      ZMLFLDS,AML,BML,NMODLEV,ZPSURF)
C
C     Write out model level increments
C
      CALL WRITEMLFLDS(COUTMLFLDS,CINPLFLDS,ZMLFLDS,NGP,NMODLEV,
     &           AML,BML)
C
      PRINT*,'MA_VINTERP FINISHED'
      PRINT*,'==================='
C
      STOP
      END
C=========================================================== 
      SUBROUTINE GETGRID(CINGG,NLAT)
      IMPLICIT NONE
      CHARACTER*128  CINGG  
      INTEGER NLAT, IVAL
      REAL ZVAL
C  check that grid is gaussian
      CALL GETHEADINF(CINGG,'K',2,1,IVAL,ZVAL,1)
      IF(IVAL.NE.4) THEN
        PRINT *,' INPUT DATA NOT IN GAUSSIAN GRID'
        CALL ABORT
      ENDIF
C  get number of Gaussian latitudes
      CALL GETHEADINF(CINGG,'K',2,3,NLAT,ZVAL,1)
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
C        PRINT*,'REGULAR GAUSSIAN GRID'
        CALL GETHEADINF(CINGG,'K',2,2,IVAL,ZVAL,1)
        NLON(:)=IVAL
        NGP=NLAT*IVAL
      ELSEIF(IRED.EQ.1) THEN
C        PRINT*,'REDUCED GAUSSIAN GRID'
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
      SUBROUTINE GETLEVPAR(CINLEV,AML,BML,NMODLEV)
      IMPLICIT NONE
      CHARACTER*128  CINLEV  
      INTEGER NLEVPAR, NMODLEV
      INTEGER IML(0:NMODLEV)
      REAL ZVAL
      REAL AML(0:NMODLEV), BML(0:NMODLEV)
C
C  check number of model levels and get A and B values
      CALL GETHEADINF(CINLEV,'K',2,12,NLEVPAR,ZVAL,1)
      IF(NLEVPAR.NE.((NMODLEV+1)*2)) THEN
        PRINT *,' MIS-MATCH IN VERTICAL COORDINATE PARAMETERS'
        CALL ABORT
      ENDIF
      CALL GETHEADINF(CINLEV,'Z',2,11,IML,AML,NMODLEV+1)
      CALL GETHEADINF(CINLEV,'Z',2,11+NMODLEV+1,IML,BML,NMODLEV+1)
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
      SUBROUTINE READGRIB(CINGRIB,ZFLD,NGP,NFLD,IPAR)
      IMPLICIT NONE
      INTEGER NBYTES, NGRIB, NGP, NFLD, IPAR
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER JFLD
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(1)
      REAL ZFLD(NGP,NFLD)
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
        IF(KRET.NE.0) THEN
          PRINT *,' ERROR IN INPUT GRIB FILE: KRET = ',KRET
          CALL ABORT
        ENDIF
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &               ZSEC4,1,IGRIB,NGRIB,KWORD,'I',KRET)
        IF(ISEC1(6).EQ.IPAR) THEN
          JFLD=JFLD+1
          CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &               ZFLD(1,JFLD),NGP,IGRIB,NGRIB,KWORD,'D',KRET)
          IF ( KRET.GT.0 ) THEN
            PRINT *,' GRIBEX failed: KRET = ',KRET
            CALL ABORT
          ENDIF
          IF ( ISEC4(1).NE.NGP ) THEN
            PRINT *,' GRIBEX: UNEXPECTED NUMBER OF DATA VALUES '
            PRINT*,'NGP = ',NGP,' ISEC4(1) = ',ISEC4(1)
            CALL ABORT
          ENDIF
          IF(JFLD.EQ.NFLD) EXIT DOREAD 
        ENDIF
      ENDDO DOREAD
C
      CALL PBCLOSE(IUNIT1, KRET)
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE READPLFLDS(CINGRIB,ZFLD,NGP,NPLEVMAX,
     &           NPLEVIN,ZPLEV)
      IMPLICIT NONE
      INTEGER NBYTES, NGRIB, NGP, NPLEVMAX, IPAR, NPLEVIN
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER JFLD
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(1)
      REAL ZFLD(NGP,NPLEVMAX),ZPLEV(NPLEVMAX)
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
        IF(ISEC1(7) .NE. 100) THEN
          PRINT *,'ERROR IN FILE',CINGRIB
          PRINT *,'NOT PRESSURE LEVEL DATA. ISEC1(7) = ',ISEC1(7)
          CALL ABORT
        ENDIF
        JFLD=JFLD+1
        IF(JFLD.EQ.1) THEN
          IPAR=ISEC1(6)
        ELSEIF(ISEC1(6).NE.IPAR) THEN
          PRINT *,'ERROR IN FILE',CINGRIB
          PRINT *,'DIFFERENT PARAMETERS ON FILE',IPAR,ISEC1(6)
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
        ZPLEV(JFLD)=ISEC1(8)
        IF(JFLD.EQ.NPLEVMAX) EXIT DOREAD 
      ENDDO DOREAD
      PRINT*,'NUMBER OF PRESSURE LEVEL FIELDS READ IN = ',JFLD
      IF ( JFLD.EQ.0 ) THEN
        PRINT *,' NO PRESSURE LEVEL FIELDS FOUND'
        CALL ABORT
      ENDIF
      NPLEVIN=JFLD
C
      CALL PBCLOSE(IUNIT1, KRET)
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE VINTERP(ZPLFLDS,NGP,NPLEV,ZPLEV,
     &      ZMLFLDS,AML,BML,NMODLEV,ZPSURF)
      IMPLICIT NONE
      INTEGER NGP,NPLEV,NMODLEV,JLEV,JPLEV,JGP,JPRINT
      REAL ZPLFLDS(NGP,NPLEV), ZPLEV(NPLEV), ZPSURF(NGP)
      REAL ZMLFLDS(NGP,NMODLEV),AML(0:NMODLEV),BML(0:NMODLEV)
      REAL ZPDIFF, ZPD1, ZPD2, ZPETA
C
      JPRINT=0
      IF(JPRINT.GT.0) PRINT*,'GRIDPOINT TO PRINT IS ',JPRINT
C
      DO JGP=1,NGP
        DO JLEV=1,NMODLEV
          ZPETA=0.005*(AML(JLEV-1)+AML(JLEV) + 
     &                (BML(JLEV-1)+BML(JLEV))*ZPSURF(JGP))
          IF(JGP.EQ.JPRINT) THEN
            PRINT*,'JLEV = ',JLEV
            PRINT*,'A(JLEV) = ',AML(JLEV),'A(JLEV-1) = ',AML(JLEV-1)
            PRINT*,'B(JLEV) = ',BML(JLEV),'B(JLEV-1) = ',BML(JLEV-1)
            PRINT*,'ZPSURF = ',ZPSURF(JGP)
            PRINT*,'ZPETA = ',ZPETA
          ENDIF
C  check if ML is outside range of PLs
          IF(ZPETA.LT.ZPLEV(NPLEV)) THEN
            IF(JGP.EQ.JPRINT) THEN
              PRINT*,'Model level is above highest pressure level'
              PRINT*,'ML pressure =',ZPETA,', top PL = ',ZPLEV(NPLEV)
            ENDIF
            ZMLFLDS(JGP,JLEV)=ZPLFLDS(JGP,NPLEV)
            IF(JGP.EQ.JPRINT) THEN
              PRINT*,'ML increment taken as top PL increment'
              PRINT*,'ZMLFLDS(JGP,JLEV) = ',ZMLFLDS(JGP,JLEV)                
            ENDIF
          ELSEIF(ZPETA.GE.ZPLEV(1)) THEN
            IF(JGP.EQ.JPRINT) THEN
              PRINT*,'Model level is below lowest pressure level'
              PRINT*,'ML pressure=',ZPETA,', bottom PL=',ZPLEV(1)
            ENDIF
            ZMLFLDS(JGP,JLEV)=ZPLFLDS(JGP,1)
            IF(JGP.EQ.JPRINT) THEN
              PRINT*,'ML increment taken as bottom PL increment'
              PRINT*,'ZMLFLDS(JGP,JLEV) = ',ZMLFLDS(JGP,JLEV)                
            ENDIF
          ELSE 
C  ML lies between 2 pressure levels - interpolate between them
C  loop over pressure levels 
            LOOPPL: DO JPLEV=1,NPLEV-1
              IF(ZPETA.LT.ZPLEV(JPLEV).AND.ZPETA.GE.ZPLEV(JPLEV+1)) 
     &        THEN
C  interpolate between these pressure levels
                ZPDIFF=ZPLEV(JPLEV)-ZPLEV(JPLEV+1)
                ZPD1=(ZPLEV(JPLEV)-ZPETA)/ZPDIFF
                ZPD2=(ZPETA-ZPLEV(JPLEV+1))/ZPDIFF           
                ZMLFLDS(JGP,JLEV)=
     &            ZPD1*ZPLFLDS(JGP,JPLEV+1)+ZPD2*ZPLFLDS(JGP,JPLEV)
                IF(JGP.EQ.JPRINT) THEN
                  PRINT*,'interpolate between levels',ZPLEV(JPLEV),
     &           ' and ',ZPLEV(JPLEV+1)
                  PRINT*,'ZPD1 = ',ZPD1,' ZPD2 =',ZPD2
                  PRINT*,'ZPLFLDS(JGP,JPLEV) = ', ZPLFLDS(JGP,JPLEV)
                  PRINT*,'ZPLFLDS(JGP,JPLEV+1) = ', ZPLFLDS(JGP,JPLEV+1)
                  PRINT*,'ZMLFLDS(JGP,JLEV) = ',ZMLFLDS(JGP,JLEV)
                ENDIF
                EXIT LOOPPL
              ENDIF 
            ENDDO LOOPPL
          ENDIF 
        ENDDO
      ENDDO
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE WRITEMLFLDS(COUTGRIB,CINGRIB,ZFLD,NGP,NMODLEV,
     &           A,B)
      IMPLICIT NONE
      INTEGER NBYTES, NGRIB, NGP, NMODLEV
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER JLEV
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(NGP)
      REAL ZFLD(NGP,NMODLEV), A(0:NMODLEV), B(0:NMODLEV)
      INTEGER IUNIT1, IUNIT2
      CHARACTER*128  CINGRIB,COUTGRIB 
C
C     Open input file.
C
      CALL PBOPEN(IUNIT1, CINGRIB, 'r', KRET)
      IF ( KRET.NE.0 ) THEN
        PRINT *,' PBOPEN failed: KRET = ',KRET
        CALL ABORT
      ENDIF
C
C read grib field for header info

      CALL PBGRIB(IUNIT1,IGRIB,NGRIB*NBYTES,KOUTLEN,KRET)
      IF(KRET.NE.0) THEN
        PRINT *,' ERROR IN INPUT GRIB FILE: KRET = ',KRET
        CALL ABORT
      ENDIF
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &               ZSEC4,NGP,IGRIB,NGRIB,KWORD,'D',KRET)
C  
C  update header info
C
      ISEC1(7)=109
      ISEC2(12)=(NMODLEV+1)*2
      ZSEC2(11:11+NMODLEV)=A(0:NMODLEV)
      ZSEC2(11+NMODLEV+1:11+2*NMODLEV+1)=B(0:NMODLEV)
C
C     Open output file.
C
      CALL PBOPEN(IUNIT2, COUTGRIB, 'w', KRET)
      IF ( KRET.NE.0 ) THEN
        PRINT *,' PBOPEN failed: KRET = ',KRET
        CALL ABORT
      ENDIF
C
C     loop over fields
C
      DO JLEV=1,NMODLEV
        ISEC1(8)=JLEV
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &             ZFLD(1,JLEV),NGP,IGRIB,NGRIB,KWORD,'C',KRET)
        IF ( KRET.NE.0 ) THEN
          PRINT *,' GRIBEX coding failed: KRET = ',KRET
          CALL ABORT
        ENDIF
        CALL PBWRITE(IUNIT2,IGRIB,KWORD*NBYTES,KRET)
        IF(KRET.EQ.-1) THEN
          PRINT *,' PBWRITE failed: KRET = ',KRET
        ENDIF
      ENDDO
C
      CALL PBCLOSE(IUNIT1, KRET)
      CALL PBCLOSE(IUNIT2, KRET)
C
      RETURN
      END
