      PROGRAM MA_RHTOQ
C================================================================                                                                      
C    Program  ma_rhtoq                                              
C    --------------------                                                     
C                                                                      
C    Purpose:   Convert relative humidity to specific humidity
C    -------     
C                                                                      
C    Usage  : ma_rhtoq [-r rh_in] [-t t_in ] [-q q_out]
C    -----              
C
C    Parameters: -r: rh_in - input rh on pressure levels
C                              default fort.10
C                -t: t_in - input T on at least same pressure levels
C                              (any extra levels will be ignored)
C                              default same as rh_in
C                -q: q_out - output Q on same pressure levels as rh
C                              default fort.11
C
C    Restrictions:  all fields must be on same (Gaussian) grid
C                   max number of pressure levels is NPLEVMAX=15
C                            
C===================================================================
C
      IMPLICIT NONE
C
      INTEGER OPTVAL
      INTEGER GETOPT
      CHARACTER OPTIONS*8
      DATA OPTIONS/'r:t:q:'/
      CHARACTER ARG*1000
      CHARACTER OPTLET*1
C
      INTEGER NPLEVMAX, NPLEVIN
      PARAMETER(NPLEVMAX=15)
      INTEGER NLAT, NGP, IPAR
      INTEGER IPLEV(NPLEVMAX)
      INTEGER, ALLOCATABLE :: NLON(:)
      REAL, ALLOCATABLE :: ZRH(:,:), ZT(:,:), ZQ(:,:)
      CHARACTER*128  CINR, CINT, COUTQ
C
      PRINT*,'=================='
      PRINT*,'PROGRAM MA_RHTOQ'
C
C     Set defaults
C
      CINR='fort.10'
      CINT='none'
      COUTQ='fort.11'
C
C read input options
C
  10  CONTINUE
      OPTVAL=GETOPT(OPTIONS,ARG)
      OPTLET=CHAR(OPTVAL)
      IF(OPTVAL.GT.0) THEN
        IF(OPTLET.EQ.'r')  THEN
          CINR=ARG
        ELSEIF(OPTLET.EQ.'t') THEN
          CINT=ARG
        ELSEIF(OPTLET.EQ.'q') THEN
          COUTQ=ARG
        ELSE
          PRINT*,'MA_RHTOQ: wrong input options'
          CALL ABORT
        ENDIF
        GOTO 10
      ENDIF

      IF(CINT.EQ.'none') THEN
        CINT=CINR
      ENDIF
      PRINT*,'INPUT RH FILE = ',CINR
      PRINT*,'INPUT T FILE = ',CINT
      PRINT*,'OUTPUT FILE = ',COUTQ
C
C     Get grid info
C
      CALL GETGRID(CINR,NLAT)
      PRINT*,'NLAT = ',NLAT
      ALLOCATE(NLON(NLAT))
      CALL GETGRIDPAR(CINR,NLON,NLAT,NGP)
      PRINT*,'NGP = ',NGP
C
C     Read rel humidity
C
      ALLOCATE(ZRH(NGP,NPLEVMAX))
      IPAR=157
      CALL READPLFLDS(CINR,ZRH,NGP,NPLEVMAX,NPLEVIN,IPLEV,IPAR,1)
C
C     Read temperature
C
      ALLOCATE(ZT(NGP,NPLEVMAX))
      IPAR=130
      CALL READPLFLDS(CINT,ZT,NGP,NPLEVMAX,NPLEVIN,IPLEV,IPAR,0)
C
C     Calculate specific humidity
C
      ALLOCATE(ZQ(NGP,NPLEVMAX))
      CALL RHTOQ(ZRH,ZT,ZQ,NGP,NPLEVIN,IPLEV)
C
C     Write out specific humidity
C
      CALL WRITEPLFLDS(COUTQ,CINR,ZQ,NGP,NPLEVIN,IPLEV)
C
      PRINT*,'MA_RHTOQ FINISHED'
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
      SUBROUTINE READPLFLDS(CINGRIB,ZFLD,NGP,NPLEVMAX,
     &           NPLEVIN,IPLEV,IPAR,ISETLEV)
      IMPLICIT NONE
      INTEGER NBYTES, NGRIB, NGP, NPLEVMAX, IPAR, NPLEVIN
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER JFLD,ISETLEV, IREADLEV
      INTEGER IPLEV(NPLEVMAX)
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(1)
      REAL ZFLD(NGP,NPLEVMAX)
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
        IF(ISEC1(6).EQ.IPAR) THEN
          IREADLEV=0
          IF(ISETLEV.EQ.1) THEN
            IREADLEV=1
            IPLEV(JFLD+1)=ISEC1(8)
          ELSEIF(ISEC1(8).EQ.IPLEV(JFLD+1)) THEN
            IREADLEV=1
          ENDIF
          IF(IREADLEV.EQ.1) THEN
            JFLD=JFLD+1         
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
            PRINT*,'FIELD READ LEV ',IPLEV(JFLD)
          ENDIF
        ENDIF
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
      SUBROUTINE RHTOQ(ZRH,ZT,ZQ,NGP,NPLEV,IPLEV) 
      IMPLICIT NONE
      INTEGER NGP,NPLEV,JPLEV,JGP,JPRINT
      INTEGER IPLEV(NPLEV)
      REAL ZRH(NGP,NPLEV), ZT(NGP,NPLEV), ZQ(NGP,NPLEV)
      REAL PRES, TEMP
      REAL R,RD,RV,RETV,R2ES,R3LES,R3IES,R4LES,R4IES
      REAL RTT,RTWAT,RTICE
      REAL ALPHA,ZC1,ZES,ZRH1,ZQ1
C
C  Constants used in conversion
      R=1.380658*6.0221367
      RD=1000.*R/28.9644
      RV=1000.*R/18.0153
      RETV=RV/RD-1.0
      R2ES=611.21*RD/RV
      R3LES=17.502
      R3IES=22.587
      R4LES=32.19
      R4IES=-0.7

      RTT=273.16
      RTWAT=RTT
      RTICE=RTT-23.0
C
      PRINT*,'Constants in RHTOQ:'
      PRINT*,RETV,R2ES
C
      JPRINT=0
      IF(JPRINT.GT.0) PRINT*,'GRIDPOINT TO PRINT IS ',JPRINT
C
C  Loop over levels
      DO JPLEV=1,NPLEV
        PRES=100.*IPLEV(JPLEV)
        DO JGP=1,NGP
          TEMP=ZT(JGP,JPLEV)
          ALPHA = MIN(1.0,
     &      ((MAX(RTICE,MIN(RTWAT,TEMP))-RTICE)/(RTWAT-RTICE))**2)
          ZC1=R2ES*(ALPHA*EXP(R3LES*(TEMP-RTT)/(TEMP-R4LES))+
     &        (1.0-ALPHA)*EXP(R3IES*(TEMP-RTT)/(TEMP-R4IES)))
          ZES=(RETV+1.0)*ZC1
          ZRH1=ZRH(JGP,JPLEV)/100.
          ZQ1=ZES*ZRH1/((RETV+1.0)*PRES-RETV*ZES*ZRH1)
          ZQ(JGP,JPLEV)=MAX(ZQ1,0.0)
        ENDDO
      ENDDO
C
      RETURN
      END
C=========================================================== 
      SUBROUTINE WRITEPLFLDS(COUTGRIB,CINGRIB,ZFLD,NGP,NPLEV,IPLEV)
      IMPLICIT NONE
      INTEGER NBYTES, NGRIB, NGP, NPLEV
      PARAMETER ( NBYTES=4, NGRIB=500000*(8/NBYTES) )
      INTEGER ISEC0(2),ISEC1(512),ISEC2(22+1024),ISEC3(2),ISEC4(42)
      INTEGER IGRIB(NGRIB)
      INTEGER KRET, KOUTLEN, KWORD
      INTEGER JPLEV
      INTEGER IPLEV(NPLEV)
      REAL ZSEC2(10+202),ZSEC3(2),ZSEC4(NGP)
      REAL ZFLD(NGP,NPLEV)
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
C  reset parameter in header
C
      ISEC1(6)=133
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
      DO JPLEV=1,NPLEV
        ISEC1(8)=IPLEV(JPLEV)
        CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &             ZFLD(1,JPLEV),NGP,IGRIB,NGRIB,KWORD,'C',KRET)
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
