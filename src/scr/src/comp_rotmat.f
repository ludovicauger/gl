C=======================================================================
C
      PROGRAM ROTMAT
C
C=======================================================================
C     It computes the rotation matrix to create rotated perturbations
C     from the IFS SVs. 
C     Main steps: 1. Define parameters;
C                 2. Select SVs;
C                 3. Write indices of selected SVs;
C                 4. Computed coefficients of phase-space rotation;
C                 5. Write coefficients.
C
C     Authors: Roberto Buizza - Franco Molteni       *ECMWF*
C
C     Version: 2 December 1992
C     Modifications: R Buizza 2.4.96 F90, GRIB and magics
C                    N Wedi 23.07.96 Fujitsu,command line interface
C                    R Buizza 9.10.96 Analysis error estimates on model-lev
C                    A Beck 27.4.2000 Sampling technique
C-----------------------------------------------------------------------
      PARAMETER ( MAXOLP=4, NLON=60, LVER=5, NVAR=3, NBYTES=4,
     1            NLAT=30,    NGP=NLON*NLAT, 
     2            NLAT3DL=59, NGP3DL=NLON*NLAT3DL,
     3            NLATNEW=31, NGPNEW=NLON*NLATNEW )
      REAL,ALLOCATABLE :: PERT (:,:,:,:)
      REAL,ALLOCATABLE :: PERTNEW (:,:,:,:)
      REAL,ALLOCATABLE :: COEF (:,:)
      REAL,ALLOCATABLE :: COSTF (:,:)
      REAL,ALLOCATABLE :: AMPL (:,:)
      REAL,ALLOCATABLE :: PSPEC (:,:,:)
      INTEGER,ALLOCATABLE :: ISELSV(:)
      CHARACTER*80 FILENAMESV, FILENAMEAE, FILENAMERM, FILENAMEWR
      INTEGER IOLP(NGP,LVER), INDLEV(LVER), INDLEVAE(LVER),
     2        IOLPNEW(NGPNEW,LVER)
      LOGICAL LSEL,LEVO
      REAL RMSE(NLON,NLAT,LVER,NVAR,2),PTEMP(NGP,LVER,NVAR,2),
     2     RMSENEW(NLON,NLATNEW,LVER,NVAR,2),
     3     PTEMPNEW(NGPNEW,LVER,NVAR,2),
     4     WLAT(NLAT), WLATNEW(NLATNEW), WLEV(LVER)
      LOGICAL LDEBU, LSVGRIB, LSIMPLEX, LNEWANER
      LOGICAL LSAMP
      INTEGER GETOPT
      CHARACTER*128 CLARG
      CHARACTER CLOPT
      CHARACTER*10 yrnorm
      CHARACTER*3 ynens, ynsv, yres 
      CHARACTER*3 ynbasis
      CHARACTER*2 ylev
      CHARACTER*1 yhem

      INTEGER NINILEV

      NINILEV = -1
C-----------------------------------------------------------------------
C
C     LSVGRIB  : true  for SVs' file in GRIB format
C                false for old format
C     LDEBU    : true for more outpur messages (for debugging)
C     LSIMPLEX : true for simplex-type of rotation
C                false for simmetric perturbations (+/-, as in operations)
C     LNEWANER : true to read new analysis error estimates (model levels,
C                     grid from 90N to 90S every 6 deg)
C                false for OI analysis error estimate (pressure levels,
C                from 87N to 87S every 6 deg)
C
      LSVGRIB=.TRUE.
      LDEBU=.FALSE.
      LSIMPLEX=.FALSE.
      LNEWANER=.TRUE.
      LEVO=.FALSE.
      LSAMP=.FALSE.
      IARG=0
      GET_LOOP:DO
        CLARG='000000000000'
        IOPTVAL=GETOPT('i:o:e:a:r:l:L:t:n:dgsqy?',CLARG)
        CLOPT=CHAR(IOPTVAL)
        IF (IOPTVAL.EQ.-1) THEN
          IF(IARG.EQ.0) THEN
            print *,'NO OPTION SUPPLIED ...'
            print *,'USAGE: comp_rotmat -i svfile -o rmfile -e nens',
     S       ' [-s if simplex] -a rnorm -r SVresol [-q if oi-anerr]',
     S	     ' -l SVlevels [-d if debug] [-g if input not grib]',
     S       ' [-L ANLEVELS] [-t hem, if evo]',
     S       ' -n nbasis [-y if sampling]' 
            print *,'more help with "comp_rotmat -\?"'
            GOTO 999
          ELSE 
            EXIT GET_LOOP
          ENDIF
        ENDIF
        IF(CLOPT.EQ.'i') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMESV
        ENDIF
        IF(CLOPT.EQ.'o') THEN
          IARG=IARG+1
          READ(UNIT=CLARG,FMT='(A80)') FILENAMERM
        ENDIF
        IF(CLOPT.EQ.'a') THEN
          IARG=IARG+1
          yrnorm=CLARG(1:10)
          READ(yrnorm,'(F10.8)') RNORM
        ENDIF
        IF(CLOPT.EQ.'e') THEN
          IARG=IARG+1
          ynens=CLARG(1:3)
          READ(ynens,'(I3)') NENS
        ENDIF
        IF(CLOPT.EQ.'r') THEN
          IARG=IARG+1
          yres=CLARG(1:3)
          READ(yres,'(I3)') NRESOL
          NSH2=(NRESOL+1)*(NRESOL+2)
        ENDIF

        IF(CLOPT.EQ.'l') THEN
          IARG=IARG+1
          ylev=CLARG(1:2)
          READ(ylev,'(I2)') NLEV
        ENDIF

        IF(CLOPT.EQ.'L') THEN
          IARG=IARG+1
          ylev=CLARG(1:2)
          READ(ylev,'(I2)') NINILEV
        ENDIF

        IF(CLOPT.EQ.'t') THEN
           IARG=IARG+1
           IHEM=0
           LEVO=.TRUE.
           yhem=CLARG(1:1)
           IF(yhem.EQ.'s'.OR.yhem.EQ.'S') IHEM=1
        ENDIF
        IF(CLOPT.EQ.'n') THEN
          IARG=IARG+1
          ynbasis=CLARG(1:3)
          READ(ynbasis,'(I3)') NBASIS
        ENDIF
        IF(CLOPT.EQ.'d') THEN
          IARG=IARG+1
          LDEBU=.TRUE.      
        ENDIF
        IF(CLOPT.EQ.'g') THEN
          IARG=IARG+1
          LSVGRIB=.FALSE.
        ENDIF
        IF(CLOPT.EQ.'s') THEN
          IARG=IARG+1
          LSIMPLEX=.TRUE.
        ENDIF
        IF(CLOPT.EQ.'q') THEN
          IARG=IARG+1
          LNEWANER=.FALSE.
        ENDIF
        IF(CLOPT.EQ.'y') THEN
          IARG=IARG+1
          LSAMP=.TRUE.
        ENDIF
        IF(CLOPT.EQ.'?') THEN
          print *,
     S     'comp_rotmat computes a rotation matrix from SV-files'
          print *,'USAGE: comp_rotmat -i svfile -o rmfile -e nens',
     S     ' [-s if simplex] -a rnorm -r SVresol [-q if oi-anerr]',
     S	   ' -l SVlevels [-d if debug] [-g if input not grib]',
     S     ' -n nbasis [-y if sampling]'
          GOTO 999
        ENDIF
      ENDDO GET_LOOP

      IF( NINILEV .EQ. -1 ) THEN
        NINILEV = NLEV
      ENDIF

      IF( IARG.LT.6 ) THEN
        print *,'INSUFFICIENT OPTIONS SUPPLIED ...'
        print *,'USAGE: comp_rotmat -i svfile -o rmfile -e nens',
     S     ' [-s if simplex] -a rnorm -r SVresol [-q if oi-anerr]',
     S     ' -l SVlevels [-d if debug] [-g if input not grib]',
     S     ' -n nbasis [-y if sampling]'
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
      
!
!--- SAMPLING: NPERT AND NSV INDEPENDENT OF NENS
!                    LSIMPLEX RESET TO .FALSE.

      IF ( LSAMP ) THEN
           NPERT = NBASIS
           NSV   = NBASIS
           LSIMPLEX = .FALSE.
      ENDIF

      WRITE (IOUPR,*) 'SAMPLING: LSIMPLEX=',LSIMPLEX,'LSAMP=',LSAMP
      WRITE (IOUPR,*) 'SAMPLING: NPERT=',NPERT,'NSV=',NSV
!
!---
!

      IF(LNEWANER) THEN
        NDEG=NGPNEW*LVER*NVAR
      ELSE
        NDEG=NGP*LVER*NVAR
      ENDIF
C

C Allocate arrays ....

      ALLOCATE(PERT(NGP,LVER,NVAR,NPERT))
      ALLOCATE(PERTNEW(NGPNEW,LVER,NVAR,NPERT))
      ALLOCATE(COEF(NPERT,NPERT))
      ALLOCATE(COSTF(0:NPERT,2))
      ALLOCATE(AMPL(NPERT,2))
      ALLOCATE(PSPEC(NSH2,LVER,NVAR))
      ALLOCATE(ISELSV(NPERT))
C
C     1.0 Define input/output units
C         - IINSV: input unit for SVs
C         - IINAE: input unit for analysis error
C         - IOUPR: output unit for prints
C         - IOURM: output unit for rotation matrix
C         - IUWRK: working unit (subroutine ROTSIMP)
C
      IF(.NOT.LSVGRIB) IINSV=11
      IOUPR= 6
      IOURM= 7
      IUWRK=10
C
C     1.1 Define file names
C
      FILENAMEAE='marsaner'
      FILENAMEWR='wrfile'
C
C     1.1 Open input/output units
C
      IF(LSVGRIB) THEN
        KRET=0
        CALL PBOPEN(IINSV,FILENAMESV,'R',KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,'('' >> ROTMAT: PBOPEN FAILED on SVs'')')
          WRITE(IOUPR,'(''            KRET='',I10)') KRET
          CALL SETRCD(1)
          STOP 'PBOPEN FAILED'
        ENDIF
      ELSE
        OPEN(UNIT=IINSV,FORM='UNFORMATTED',
     2       FILE=FILENAMESV)
      ENDIF
      OPEN(UNIT=IOURM,FORM='UNFORMATTED',
     2     FILE=FILENAMERM)
      OPEN(UNIT=IUWRK,FORM='UNFORMATTED',
     2     FILE=FILENAMEWR)
C 
C     1.1 Define level index for SV's depending on vertical resolution 
C 
      IF (NLEV.EQ.19) THEN
        INDLEV(1)=7
        INDLEV(2)=9
        INDLEV(3)=11
        INDLEV(4)=13
        INDLEV(5)=15
      ELSEIF (NLEV.EQ.31) THEN
        INDLEV(1)=10
        INDLEV(2)=14
        INDLEV(3)=18
        INDLEV(4)=22
        INDLEV(5)=26
      ELSEIF (NLEV.EQ.40) THEN
        INDLEV(1)=10
        INDLEV(2)=14
        INDLEV(3)=19
        INDLEV(4)=24
        INDLEV(5)=29
      ELSE
        WRITE(IOUPR,9990)
        CALL SETRCD(1)
        STOP
      ENDIF		 
C
C     1.2 Define model levels for new analysis error estimates
C
      IF (NINILEV.EQ.31) THEN
        INDLEVAE(1)=10
        INDLEVAE(2)=14
        INDLEVAE(3)=18
        INDLEVAE(4)=22
        INDLEVAE(5)=26
      ELSEIF (NINILEV.EQ.50) THEN
        INDLEVAE(1)=29
        INDLEVAE(2)=33
        INDLEVAE(3)=37
        INDLEVAE(4)=41
        INDLEVAE(5)=45
      ELSEIF (NINILEV.EQ.60) THEN
        INDLEVAE(1)=30
        INDLEVAE(2)=34
        INDLEVAE(3)=39
        INDLEVAE(4)=44
        INDLEVAE(5)=49       
      ELSE
        WRITE(IOUPR,*) 'Plaah NINILEV wrong ',NINILEV
        CALL SETRCD(1)
        STOP
      ENDIF		 
C
C     1.3 Initialize control parameters:
C         - LSIMPLEX: false for +/- perturnations
C                     true for SIMPLEX perturbations
C         - NITER : number of iterations in the minimization procedure
C         - IDANG : delta-angle
C         - ENOLP : energy threshold used to define the overlap function
C
      IF (LSIMPLEX) THEN
        NITER=5
        IDANG=5
        ENOLP=0.04
      ELSE
        NITER=3
        IDANG=3
        ENOLP=0.01
      ENDIF
C
C     1.4 Define weights
C
      CALL INIROT (LNEWANER,IOUPR,WLAT,WLATNEW,WLEV,NLON,
     2             NLAT,NLAT3DL,NLATNEW,LVER,NRESOL)
C
C     2. Selection of SVs
C
      MOLP=MAXOLP-2
  201 CONTINUE
C
      MOLP=MOLP+2
      WRITE(IOUPR,9900) MOLP
C
      IF(LSVGRIB) THEN
        KRET=0
        CALL PBSEEK(IINSV,0,0,KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,'('' >> ROTMAT: PBSEEK FAILED on SVs'')')
          WRITE(IOUPR,'(''            KRET='',I10)') KRET
          CALL SETRCD(1)
          STOP 'PBSEEK FAILED'
        ENDIF
      ELSE
        REWIND (IINSV)
        READ (IINSV) MAXSV
      ENDIF
C
      IF(LNEWANER) THEN
        DO JLEV=1,LVER
          DO JGP=1,NGPNEW
            IOLPNEW(JGP,JLEV)=0
          END DO
        END DO
      ELSE
        DO JLEV=1,LVER
          DO JGP=1,NGP
            IOLP(JGP,JLEV)=0
          END DO
        END DO
      ENDIF
C
      ISV=0
      IPERT=0
C
  202 CONTINUE
      ISV=ISV+1
C
C     2.1 Read one SV
C
      IF(LNEWANER) THEN
        IF(LSVGRIB) THEN
          CALL GETPERTGRNEW (LDEBU,IINSV,IOUPR,PTEMPNEW,
     2                      EVAL,PSPEC,
     3                      MAXSV,NSH2,NLON,NLATNEW,NGPNEW,NGP3DL,
     4                      LVER,NVAR,INDLEV,NLEV,NBYTES)
        ELSE
          CALL GETPERTNEW   (LDEBU,IINSV,IOUPR,PTEMPNEW,
     2                       EVAL,PSPEC,
     3                       NSH2,NLON,NLATNEW,NGPNEW,NGP3DL,
     4                       LVER,NVAR,INDLEV,NLEV)
        ENDIF
C
C       - Check whether to select it or not
C
        CALL SELECTNEW (PTEMPNEW,IOLPNEW,MOLP,ENOLP,WLATNEW,WLEV,
     2                  NLON,NLATNEW,LVER,NVAR,LSEL)
C
        IF (LSEL) THEN
          IPERT=IPERT+1
          ISELSV(IPERT)=ISV
          AMPL(IPERT,1)=EVAL
          DO JVAR=1,NVAR
            DO JLEV=1,LVER
              DO JGP =1,NGPNEW
                PERTNEW(JGP,JLEV,JVAR,IPERT)=PTEMPNEW(JGP,JLEV,JVAR,1)
              END DO
            END DO
          END DO
          WRITE(IOUPR,9910) ISV
        ELSE
          WRITE(IOUPR,9920) ISV
        ENDIF
      ELSE
        IF(LSVGRIB) THEN
          CALL GETPERTGR    (LDEBU,IINSV,IOUPR,PTEMP,
     2                       EVAL,PSPEC,
     3                       MAXSV,NSH2,NLON,NLAT,NGP,NGP3DL,
     4                       LVER,NVAR,INDLEV,NLEV,NBYTES)
        ELSE
          CALL GETPERT      (LDEBU,IINSV,IOUPR,PTEMP,
     2                       EVAL,PSPEC,
     3                       NSH2,NLON,NLAT,NGP,NGP3DL,
     4                       LVER,NVAR,INDLEV,NLEV)
        ENDIF
C
C       - Check whether to select it or not
C
        CALL SELECT (PTEMP,IOLP,MOLP,ENOLP,WLAT,WLEV,
     2               NLON,NLAT,LVER,NVAR,LSEL)
C
        IF (LSEL) THEN
          IPERT=IPERT+1
          ISELSV(IPERT)=ISV
          AMPL(IPERT,1)=EVAL
          DO JVAR=1,NVAR
            DO JLEV=1,LVER
              DO JGP =1,NGP
                PERT(JGP,JLEV,JVAR,IPERT)=PTEMP(JGP,JLEV,JVAR,1)
              END DO
            END DO
          END DO
          WRITE(IOUPR,9910) ISV
        ELSE
          WRITE(IOUPR,9920) ISV
        ENDIF
      ENDIF
C
C     2.3 Check whether enough SVs have been selected or not,
C         and whether there are more among which to choose
C     

      IF( LEVO ) THEN
        MAXSVOLD=MAXSV
        IF(IHEM.EQ.0) MAXSV=MIN(35,MAXSVOLD)
        IF(IHEM.EQ.1) MAXSV=MIN(25,MAXSVOLD)
!
!--- SAMPLING
!
        IF ( LSAMP ) THEN
          IF(IHEM.EQ.0) MAXSV=MIN(NSV+10,MAXSVOLD)
          IF(IHEM.EQ.1) MAXSV=MIN(NSV,MAXSVOLD)
        ENDIF
!
!---
!
        WRITE(IOUPR,*) 'MAXSV = ',MAXSV
      ENDIF
C
      IF (IPERT.LT.NSV.AND.ISV.LT.MAXSV) GO TO 202
      IF (IPERT.LT.NSV.AND.ISV.EQ.MAXSV) GO TO 201
C
C     3. Write into output unit IOURM the indices of the selected SVs
C
      WRITE (IOURM) ISELSV
C
C     4. Phase-space rotation and re-normalization using 
C        analysis error estimate (from OI)
C
C     4.1 Read analysis error estimate on model levels
C
      IF (LNEWANER) THEN
        CALL GETNEWANER (LDEBU,IOUPR,FILENAMEAE,RMSENEW,NGPNEW,LVER,
     2                   NVAR,NBYTES,INDLEVAE)
      ELSE
        CALL GETANER (LDEBU,IOUPR,FILENAMEAE,RMSE,NGP,LVER,
     2                NVAR,NBYTES)
      ENDIF
C
C     4.2 Define rms of analysis error estimate
C
      IF(LNEWANER) THEN
        DO JVAR=1,NVAR
          DO JLEV=1,LVER
            CALL SMOOTH (RMSENEW(1,1,JLEV,JVAR,1),
     2                   WLATNEW,NLON,NLATNEW)
          END DO
        END DO
C
        RSUMW=ASIN(1.)/NLATNEW
        DO JLAT=1,NLATNEW
          WLATNEW(JLAT)=WLATNEW(JLAT)*RSUMW
        END DO
C
        DO JVAR=1,NVAR
          DO JLEV=1,LVER
            DO JLAT=1,NLATNEW
              WW=WLATNEW(JLAT)*WLEV(JLEV)/(NLON*NVAR)
              DO JLON=1,NLON
                RMSENEW(JLON,JLAT,JLEV,JVAR,2)=WW/
     2                  RMSENEW(JLON,JLAT,JLEV,JVAR,1)**8
              END DO
            END DO
          END DO
        END DO
      ELSE
        DO JVAR=1,NVAR
          DO JLEV=1,LVER
            CALL SMOOTH (RMSE(1,1,JLEV,JVAR,1),WLAT,NLON,NLAT)
          END DO
        END DO
C
        RSUMW=ASIN(1.)/NLAT
        DO JLAT=1,NLAT
          WLAT(JLAT)=WLAT(JLAT)*RSUMW
        END DO
C
        DO JVAR=1,NVAR
          DO JLEV=1,LVER
            DO JLAT=1,NLAT
              WW=WLAT(JLAT)*WLEV(JLEV)/(NLON*NVAR)
              DO JLON=1,NLON
                RMSE(JLON,JLAT,JLEV,JVAR,2)=WW/
     2                     RMSE(JLON,JLAT,JLEV,JVAR,1)**8
              END DO
            END DO
          END DO
        END DO
      ENDIF
C
C     4.3 Compute coefficients of the phase-space rotation
C
      IF(LNEWANER) THEN
        IF (LSIMPLEX) THEN
          CALL ROTSIMPNEW (LDEBU,IOUPR,IUWRK,PERTNEW,PTEMPNEW,
     2                     COEF,AMPL,
     3                     RMSENEW(1,1,1,1,2),COSTF,
     4                     NDEG,NPERT,NITER,IDANG,RNORM)
        ELSE
          CALL ROTPERTNEW (LDEBU,IOUPR,PERTNEW,PTEMPNEW,
     2                     COEF,AMPL,
     3                     RMSENEW(1,1,1,1,2),COSTF,
     4                     NDEG,NPERT,NITER,IDANG,RNORM)
        ENDIF
      ELSE
        IF (LSIMPLEX) THEN
          CALL ROTSIMP    (LDEBU,IOUPR,IUWRK,PERT,PTEMP,
     2                     COEF,AMPL,
     3                     RMSE(1,1,1,1,2),COSTF,
     4                     NDEG,NPERT,NITER,IDANG,RNORM)
        ELSE
          CALL ROTPERT    (LDEBU,IOUPR,PERT,PTEMP,
     2                     COEF,AMPL,
     3                     RMSE(1,1,1,1,2),COSTF,
     4                     NDEG,NPERT,NITER,IDANG,RNORM)
        ENDIF
      ENDIF
C
C     5. Write rotation matrix in output unit IOURM
C
      WRITE(IOUPR,9930)
C
      DO JPERT=1,NPERT
        WRITE(IOURM) (COEF(JSV,JPERT),JSV=1,NSV), AMPL(JPERT,2)
        WRITE(IOUPR,9940) JPERT, AMPL(JPERT,2), 
     2                    (COEF(JSV,JPERT),JSV=1,NSV)
      END DO   
C
C     - control
C
      IF(LDEBU) THEN
        DO JPERT=1,NPERT
          ANORM2=0.0
          DO JSV=1,NSV
            ANORM2=ANORM2+COEF(JSV,JPERT)*COEF(JSV,JPERT)
          END DO
          WRITE(IOUPR,9950) JPERT, ANORM2
        END DO
      ENDIF
C
C     6. Close input/output units
C
      IF(LSVGRIB) THEN
        KRET=0
        CALL PBCLOSE(IINSV,KRET)
        IF(KRET.NE.0) THEN
          WRITE(IOUPR,'('' ROTMAT: PBCLOSE FAILED on SVs'')')
          WRITE(IOUPR,'(''         KRET='',I10)') KRET
          CALL SETRCD(1)
          STOP 'PBCLOSE FAILED'
        ENDIF
      ELSE
        CLOSE(IINSV)
      ENDIF
      CLOSE(IOURM)
      CLOSE(IUWRK)
C-----------------------------------------------------------------------
 9900 FORMAT(' >> ROTMAT: selection of SVs - MAX. OVERLAP =',I3)
 9910 FORMAT(/' >> ROTMAT: SV n.',I3,' selected')
 9920 FORMAT(/' >> ROTMAT: SV n.',I3,' REJECTED')
 9930 FORMAT(' >> ROTMAT: projection of IC perturbations ONTO SVs')
 9940 FORMAT(/' >> ROTMAT: perturbation n.',I3,5X,'AMPL. FACTOR =',F6.2
     2       //(8F10.5))
 9950 FORMAT(/' >> ROTMAT: JPERT= ',I3,' - ANORM2= ',E12.5)
 9990 FORMAT(' >>  ROTMAT: ERROR check number of vertical levels')
C-----------------------------------------------------------------------
      GOTO 1000

 999  CONTINUE
      CALL SETRCD(1)

 1000 CONTINUE
      DEALLOCATE(PERT)
      DEALLOCATE(COEF)
      DEALLOCATE(COSTF)
      DEALLOCATE(AMPL)
      DEALLOCATE(PSPEC)
      DEALLOCATE(ISELSV)

      STOP
      END

C=======================================================================
C
      SUBROUTINE INIROT (LNEWANER,IOUPR,WLAT,WLATNEW,WLEV,NLON,
     2                   NLAT,NLAT3DL,NLATNEW,LVER,NRESOL)
C
C=======================================================================
C     Define weights and parameters for tranforming the singular vectors
C     spectral (vor,div) to grid point (u,v), and spectral T to grid point
C     T, where the grid is the same as the analysis error.
C-----------------------------------------------------------------------
      REAL WLAT(NLAT), WLEV(LVER), WLATNEW(NLATNEW)
      REAL REALV(4)
      INTEGER INTV(4)
      CHARACTER*20 CHARV(4)
      LOGICAL LNEWANER
C-----------------------------------------------------------------------
C 
C     1. Define parameters
C
      DLOND=360/NLON
      IF(LNEWANER) THEN
        DLATR=2.*ASIN(1.)/NLATNEW
        DLATD=180./(NLATNEW-1)
        PLATD=90.
C
C     - Define latitudinal weights
C
        DO JLAT=1,NLATNEW
          WLATNEW(JLAT)=SIN(DLATR*(JLAT-0.5))
        END DO
      ELSE
        DLATR=2.*ASIN(1.)/NLAT
        DLATD3DL=180./(NLAT3DL+1)
        PLATD3DL=90.-DLATD3DL
C
C     - Define latitudinal weights
C
        DO JLAT=1,NLAT
          WLAT(JLAT)=SIN(DLATR*(JLAT-0.5))
        END DO
      ENDIF
C
C     3. Define vertical weights
C
      IF (LVER.EQ.3) THEN
        WLEV(1)=.20/.80
        WLEV(2)=.35/.80
        WLEV(3)=.25/.80
      ELSEIF (LVER.EQ.5) THEN
        WLEV(1)=.10/.80
        WLEV(2)=.15/.80
        WLEV(3)=.20/.80
        WLEV(4)=.20/.80
        WLEV(5)=.15/.80
      ENDIF
C
C     4. Set parameters for interpolation and vordiv to uv transformation
C
C     4.1 Input to interpolation
C
C         - unpacked array of values
C
      IRET=INTIN('form',INTV,REALV,'unpacked')
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub INIROT: INTIN form failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
C         - input truncation
C
      IRET=INTIN('truncation',NRESOL,REALV,CHARV)
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub INIROT: INTIN trunc failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
C     4.2 Output from interpolation
C
C         - unpacked array of values
C
      IRET=INTOUT('form',INTV,REALV,'unpacked')
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub INIROT: INTOUT form failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
C         - output area (1:North boundary;2:West b;3:South b;4:East b)
C
      IF(LNEWANER) THEN
C
C           - lat: interpolate on a 6 deg grid, from 90N to 90S (31 rows);
C           - lon: interpolate on a 6 deg grid.
C
        REALV(1)= PLATD
        REALV(2)=0.
        REALV(3)=-PLATD
        REALV(4)=-DLOND
      ELSE
C
C           - lat: interpolate on a 3 deg grid, from 87N to 87S (59 rows);
C           - lon: interpolate on a 6 deg grid.
C
        REALV(1)= PLATD3DL
        REALV(2)=0.
        REALV(3)=-PLATD3DL
        REALV(4)=-DLOND
      ENDIF
      IRET=INTOUT('area',INTV,REALV,CHARV)
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub INIROT: INTOUT area failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
C          - output grid
C
      IF(LNEWANER) THEN
C
C           - lat: interpolate on a 6 deg grid, from 90N to 90S (31 rows);
C           - lon: interpolate on a 6 deg grid.
C
        REALV(1)= DLOND
        REALV(2)= DLATD
      ELSE
C
C           - lat: interpolate on a 3 deg grid, from 87N to 87S (59 rows);
C           - lon: interpolate on a 6 deg grid.
C
        REALV(1)= DLOND
        REALV(2)= DLATD3DL
      ENDIF
      IRET=INTOUT('grid',INTV,REALV,CHARV)
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub INIROT: INTOUT grid failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE GETPERT (LDEBU,IINSV,IOUPR,PERT,
     2                    EVAL,PSPEC,
     3                    NSH2,NLON,NLAT,NGP,NGP3DL,
     4                    LVER,NVAR,INDLEV,NLEV)
C
C=======================================================================
C     Read SVs from a file with the old style format.
C-----------------------------------------------------------------------
      INTEGER INDLEV(LVER),NLEV
      REAL PERT(NGP,LVER,NVAR), PSPEC(NSH2,LVER,NVAR)
     2    ,PERT3DL(NGP3DL,2)
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Read SVs.
C
C     1.1 Read header
C
      READ (IINSV) ISV, EVAL
      IF(LDEBU) WRITE(IOUPR,'('' >> GETPERT: reading ISV,EVAL='',1X,I5,
     2                1X,E12.5)') ISV, EVAL
C
C     1.2 Read SVs at defined vertical levels
C
      DO JVAR=1,NVAR
        DO JLEV=1,LVER
          IF (JLEV.EQ.1) THEN
            NSKIP=INDLEV(1)-1
          ELSE
            NSKIP=INDLEV(JLEV)-(INDLEV(JLEV-1)+1)
          ENDIF
          DO JREC=1,NSKIP
            READ (IINSV) IDUMMY
          END DO
          READ(IINSV) ILEV, IVAR, 
     2                (PSPEC(JSH,JLEV,JVAR),JSH=1,NSH2)
        END DO
        NSKIP=NLEV-INDLEV(LVER)
        DO JREC=1,NSKIP
          READ (IINSV) IDUMMY
        END DO
      END DO
      NSKIP=NLEV*(4-NVAR)+1
      DO JREC=1,NSKIP
        READ (IINSV) IDUMMY
      END DO
C
C     2. Rescaling (squared norm = energy per unit mass)
C
      FACT=SQRT(101300./9.81)
      DO JVAR=1,NVAR
        DO JLEV=1,LVER
          DO JSH =1,NSH2
            PSPEC(JSH,JLEV,JVAR)=FACT*PSPEC(JSH,JLEV,JVAR)
          END DO
        END DO
      END DO
C   
C     3. Conversion from spectral vor-div to grid-point u-v
C
      DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 3 deg,
C       starting from 87 down to the equator and the soth pole
C
        IRET=INTUVU(PSPEC(1,JLEV,1),PSPEC(1,JLEV,2),NSH2,
     2              PERT3DL(1,1),PERT3DL(1,2),NGP3DL)
        IF(IRET.NE.0) THEN
          WRITE(IOUPR,'('' >> Sub GETPERT: INTUVU failed - JLEV='',
     2          I4)') JLEV
          CALL SETRCD(1)
          STOP
        ENDIF
C
C    - copy only the grid points of latitude rows spaced 6-deg,
C      starting from 87 to -87, to match the analysis error grid
C
        DO JLAT=1,NLAT
          DO JLON=1,NLON
            JGP   =(   JLAT   -1)*NLON+JLON
            JGP3DL=((2*JLAT-1)-1)*NLON+JLON
            PERT(JGP,JLEV,1)=PERT3DL(JGP3DL,1)
            PERT(JGP,JLEV,2)=PERT3DL(JGP3DL,2)
          END DO
        END DO
      END DO
C
C     4. Conversion from spectral to grid-point for scalar variables
C
C     - set no-wind type of interpolation
C
      IRET=INTIN('usewind',INTV,REALV,'no')
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub GETPERT: INTIN usewind failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
      DO JVAR=3,NVAR
        DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 3 deg,
C       starting from 87 down to the equator and the soth pole
C
          IRET=INTF(INGRIB,NSH2,PSPEC(1,JLEV,JVAR),
     2              OUTGRIB,NGP3DL,PERT3DL(1,1))
          IF(IRET.NE.0) THEN
            WRITE(IOUPR,'('' >> Sub GETPERT: INTF failed - JVAR='',
     2            I4,'' - JLEV'',I4)') JVAR, JLEV
            CALL SETRCD(1)
            STOP
          ENDIF
C
C    - copy only the grid points of latitude rows spaced 6-deg,
C      starting from 87 to -87, to match the analysis error grid
C
          DO JLAT=1,NLAT
            DO JLON=1,NLON
              JGP   =(   JLAT   -1)*NLON+JLON
              JGP3DL=((2*JLAT-1)-1)*NLON+JLON
              PERT(JGP,JLEV,JVAR)=PERT3DL(JGP3DL,1)
            END DO
          END DO
        END DO   
      END DO   
      IF(LDEBU) WRITE(IOUPR,'('' >> GETPERT: SV read'')')
C-----------------------------------------------------------------------
 9910 FORMAT(' >> Sub GETPERT: ERROR IERR(U)=',I5,'JLEV=',I3)
 9920 FORMAT(' >> Sub GETPERT: ERROR IERR(V)=',I5,'JLEV=',I3)
 9930 FORMAT(' >> Sub GETPERT: ERROR IERR(S)=',I5,'JLEV=',I3,'JVAR=',I3)
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE GETPERTNEW (LDEBU,IINSV,IOUPR,PERTNEW,
     2                    EVAL,PSPEC,
     3                    NSH2,NLON,NLATNEW,NGPNEW,NGP3DL,
     4                    LVER,NVAR,
     5                    INDLEV,NLEV)
C
C=======================================================================
C     Read SVs from a file with the old style format.
C-----------------------------------------------------------------------
      INTEGER INDLEV(LVER),NLEV
      REAL PERTNEW(NGPNEW,LVER,NVAR), PSPEC(NSH2,LVER,NVAR)
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Read SVs.
C
C     1.1 Read header
C
      READ (IINSV) ISV, EVAL
      IF(LDEBU) WRITE(IOUPR,'('' >> GETPERTNEW: reading ISV,EVAL='',
     2                1X,I5,1X,E12.5)') ISV, EVAL
C
C     1.2 Read SVs at defined vertical levels
C
      DO JVAR=1,NVAR
        DO JLEV=1,LVER
          IF (JLEV.EQ.1) THEN
            NSKIP=INDLEV(1)-1
          ELSE
            NSKIP=INDLEV(JLEV)-(INDLEV(JLEV-1)+1)
          ENDIF
          DO JREC=1,NSKIP
            READ (IINSV) IDUMMY
          END DO
          READ(IINSV) ILEV, IVAR, 
     2                (PSPEC(JSH,JLEV,JVAR),JSH=1,NSH2)
        END DO
        NSKIP=NLEV-INDLEV(LVER)
        DO JREC=1,NSKIP
          READ (IINSV) IDUMMY
        END DO
      END DO
      NSKIP=NLEV*(4-NVAR)+1
      DO JREC=1,NSKIP
        READ (IINSV) IDUMMY
      END DO
C
C     2. Rescaling (squared norm = energy per unit mass)
C
      FACT=SQRT(101300./9.81)
      DO JVAR=1,NVAR
        DO JLEV=1,LVER
          DO JSH =1,NSH2
            PSPEC(JSH,JLEV,JVAR)=FACT*PSPEC(JSH,JLEV,JVAR)
          END DO
        END DO
      END DO
C   
C     3. Conversion from spectral vor-div to grid-point u-v
C
      DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 6 deg,
C       starting from 90 down to the equator and the soth pole
C
        IRET=INTUVU(PSPEC(1,JLEV,1),PSPEC(1,JLEV,2),NSH2,
     2              PERTNEW(1,JLEV,1),PERTNEW(1,JLEV,2),NGP)
        IF(IRET.NE.0) THEN
          WRITE(IOUPR,'('' >> Sub GETPERTNEW: INTUVU failed-JLEV='',
     2          I4)') JLEV
          CALL SETRCD(1)
          STOP
        ENDIF
      END DO
C
C     4. Conversion from spectral to grid-point for scalar variables
C
C     - set no-wind type of interpolation
C
      IRET=INTIN('usewind',INTV,REALV,'no')
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub GETPERTNEW: INTIN usewind failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
      DO JVAR=3,NVAR
        DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 6 deg,
C       starting from 90 down to the equator and the soth pole
C
          IRET=INTF(INGRIB,NSH2,PSPEC(1,JLEV,JVAR),
     2              OUTGRIB,NGP,PERTNEW(1,JLEV,JVAR))
          IF(IRET.NE.0) THEN
            WRITE(IOUPR,'('' >> Sub GETPERTNEW: INTF failed-JVAR='',
     2            I4,'' - JLEV'',I4)') JVAR, JLEV
            CALL SETRCD(1)
            STOP
          ENDIF
        END DO
      END DO   
      IF(LDEBU) WRITE(IOUPR,'('' >> GETPERTNEW: SV read'')')
C-----------------------------------------------------------------------
 9910 FORMAT(' >> Sub GETPERTNEW: ERROR IERR(U)=',I5,'JLEV=',I3)
 9920 FORMAT(' >> Sub GETPERTNEW: ERROR IERR(V)=',I5,'JLEV=',I3)
 9930 FORMAT(' >> Sub GETPERTNEW: ERROR IERR(S)=',I5,'JLEV=',I3,
     2       'JVAR=',I3)
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE GETPERTGR (LDEBU,IINSV,IOUPR,PERT,
     2                    EVAL,PSPEC,
     3                    MAXSV,NSH2,NLON,NLAT,NGP,NGP3DL,
     4                    LVER,NVAR,INDLEV,NLEV,NBYTES)
C
C=======================================================================
C     Read SVs from a GRIB file.
C-----------------------------------------------------------------------
      INTEGER INDLEV(LVER),NLEV
      INTEGER KSEC0(2),KSEC1(512),KSEC2(512),KSEC3(2),KSEC4(512)
      INTEGER IGRIB(NSH2)
C
      REAL PSEC2(512),PSEC3(2),ZFPDAT(NSH2)
      REAL ZSPVOR(NSH2,NLEV)
     2    ,ZSPDIV(NSH2,NLEV)
     3    ,ZSPT(NSH2,NLEV)
     4    ,ZSPQ(NSH2,NLEV)
     5    ,ZSPP0(NSH2)
      REAL PERT(NGP,LVER,NVAR), PSPEC(NSH2,LVER,NVAR)
     2    ,PERT3DL(NGP3DL,2)
C
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Read the wanted variables
C
C     1.1 Read 1 full field (SV)
C
      NSPVOR=0
      NSPDIV=0
      NSPT=0
      NSPQ=0
      NSPP0=0
C
      NFIELD=4*NLEV+1
      IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGR: NFIELD='',I5)')
     2             NFIELD
C
      DO JFIELD=1,NFIELD
        IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGR: read JFIELD='',
     2                 I5)') JFIELD
        CALL PBGRIB (IINSV,IGRIB,NSH2*NBYTES,KSIZE,KRET)
        IF(KRET.EQ.0) THEN
          IF(LDEBU) CALL GRSVCK(0)
          KRET=0
          CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,           
     2                ZFPDAT,NSH2,IGRIB,NSH2,IWORD,'D',KRET)
          IF(KRET.NE.0) THEN
            WRITE(IOUPR,9915) KRET
            CALL SETRCD(1)
            STOP 'GRIBEX decoding ERROR'
          ENDIF
C
C     - identify singular vector number KSEC1(42), ritz value KSEC1(54-55),
C       number of SVs contained in the file KSEC1(44), parameter 
C       KSEC1(6), and level KSEC1(8)
C
          NPARAM=KSEC1(6)
          NLEVEL=KSEC1(8)
          IF(JFIELD.EQ.1) THEN
            NSINV=KSEC1(42)
            MAXSV=KSEC1(44)
            EVAL=KSEC1(55)*EXP( LOG(10.)*KSEC1(54) )
            IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGR: MAXSV,'',
     2       ''NSINV,RITZ='',2(1X,I5),1X,E12.5)') MAXSV,NSINV,EVAL
          ELSE
C
C     - check that all NFIELD refer to the same SVs
C
            IF(KSEC1(42).NE.NSINV) THEN
           WRITE(IOUPR,'(''>> Sub GETPERTGR: ERROR - wrong SV index''
     2        '' - NPARAM,NLEVEL='',2(1X,I5),
     3        '' - NSINV,KSEC1(42)='',2(1X,I5))') 
     4        NPARAM,NLEVEL,NSINV,KSEC1(42)
              CALL SETRCD(1)
              STOP 'ERROR: wrong SV index'
            ENDIF
          ENDIF
          IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGR: found'',
     2        '' NPARAM'',I5,'' - NLEVEL='',I5)') NPARAM,NLEVEL
          IF(NPARAM.EQ.138) THEN
            NSPVOR=NSPVOR+1
            DO JSH=1,NSH2
              ZSPVOR(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.155) THEN
            NSPDIV=NSPDIV+1
            DO JSH=1,NSH2
              ZSPDIV(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.130) THEN
            NSPT=NSPT+1
            DO JSH=1,NSH2
              ZSPT(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.152) THEN
            NSPP0=NSPP0+1
            DO JSH=1,NSH2
              ZSPP0(JSH)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.133) THEN
            NSPQ=NSPQ+1
            DO JSH=1,NSH2
              ZSPQ(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSE
            WRITE(IOUPR,'('' Sub GETPERTGR: ERROR - '',
     2                    '' param or level not expected'')')
            CALL SETRCD(1)
            STOP 'ERROR: parameter not expected'
          ENDIF
        ELSE
          WRITE(IOUPR,'('' >> Sub GETPERTGR: PBGRIB ERROR - JFIELD'',
     2                  I5)') JFIELD
          WRITE(IOUPR,'(''   KRET NE 0 - KRET='',I9)') KRET
          CALL SETRCD(1)
          STOP 'PBGRIB ERROR'                  
        ENDIF
      ENDDO
C
C     - check that all expected variables and levels have been read
C
      IF( (NSPVOR.NE.NLEV).OR.(NSPDIV.NE.NLEV).OR.
     2    (NSPT.NE.NLEV).OR.(NSPP0.NE.1).OR.(NSPQ.NE.NLEV) ) THEN
        WRITE(IOUPR,'(''  >> Sub GETPERTGR: ERROR - something is''
     2  '' missing - NSPVOR,NSPDIV,NSPT,NSPP0,NSPQ='',5(1X,I5))')
     3  NSPVOR,NSPDIV,NSPT,NSPP0,NSPQ
        CALL SETRCD(1)
        STOP 'ERROR: something is missing'
      ENDIF
C
C     1.2 Copy in PSPEC the wanted variables
C
      DO JSH=1,NSH2
        DO JLEV=1,LVER
        PSPEC(JSH,JLEV,1)=ZSPVOR(JSH,INDLEV(JLEV))
        PSPEC(JSH,JLEV,2)=ZSPDIV(JSH,INDLEV(JLEV))
        PSPEC(JSH,JLEV,3)=ZSPT  (JSH,INDLEV(JLEV))
        ENDDO
      ENDDO
C
C     2. Rescaling (squared norm = energy per unit mass)
C
      FACT=SQRT(101300./9.81)
      DO JVAR=1,NVAR
        DO JLEV=1,LVER
          DO JSH =1,NSH2
            PSPEC(JSH,JLEV,JVAR)=FACT*PSPEC(JSH,JLEV,JVAR)
          END DO
        END DO
      END DO
C   
C     3. Conversion from spectral vor-div to grid-point u-v
C
      DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 3 deg,
C       starting from 87 down to the equator and the soth pole
C
        IRET=INTUVU(PSPEC(1,JLEV,1),PSPEC(1,JLEV,2),NSH2,
     2              PERT3DL(1,1),PERT3DL(1,2),NGP3DL)
        IF(IRET.NE.0) THEN
          WRITE(IOUPR,'('' >> Sub GETPERT: INTUVU failed - JLEV='',
     2          I4)') JLEV
          CALL SETRCD(1)
          STOP
        ENDIF
C
C    - copy only the grid points of latitude rows spaced 6-deg,
C      starting from 87 to -87, to match the analysis error grid
C
        DO JLAT=1,NLAT
          DO JLON=1,NLON
            JGP   =(   JLAT   -1)*NLON+JLON
            JGP3DL=((2*JLAT-1)-1)*NLON+JLON
            PERT(JGP,JLEV,1)=PERT3DL(JGP3DL,1)
            PERT(JGP,JLEV,2)=PERT3DL(JGP3DL,2)
          END DO
        END DO
      END DO
C
C     4. Conversion from spectral to grid-point for scalar variables
C
C     - set no-wind type of interpolation
C
      IRET=INTIN('usewind',INTV,REALV,'no')
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub GETPERT: INTIN usewind failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
      DO JVAR=3,NVAR
        DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 3 deg,
C       starting from 87 down to the equator and the soth pole
C
          IRET=INTF(INGRIB,NSH2,PSPEC(1,JLEV,JVAR),
     2              OUTGRIB,NGP3DL,PERT3DL(1,1))
          IF(IRET.NE.0) THEN
            WRITE(IOUPR,'('' >> Sub GETPERTGR: INTF failed - JVAR='',
     2            I4,'' - JLEV'',I4)') JVAR, JLEV
            CALL SETRCD(1)
            STOP
          ENDIF
C
C    - copy only the grid points of latitude rows spaced 6-deg,
C      starting from 87 to -87, to match the analysis error grid
C
          DO JLAT=1,NLAT
            DO JLON=1,NLON
              JGP   =(   JLAT   -1)*NLON+JLON
              JGP3DL=((2*JLAT-1)-1)*NLON+JLON
              PERT(JGP,JLEV,JVAR)=PERT3DL(JGP3DL,1)
            END DO
          END DO
        END DO   
      END DO   
      IF(LDEBU) WRITE(IOUPR,'('' >> GETPERTGR: SV read'')')
C-----------------------------------------------------------------------
 9910 FORMAT(' >> Sub GETPERTGR: ERROR IERR(U)=',I5,'JLEV=',I3)
 9915 FORMAT(' >> Sub GETPERTGR: GRIBEX ERROR - KRET=',I5)
 9920 FORMAT(' >> Sub GETPERTGR: ERROR IERR(V)=',I5,'JLEV=',I3)
 9930 FORMAT(' >> Sub GETPERTGR: ERROR IERR(S)=',I5,'JLEV=',I3,
     2       'JVAR=',I3)
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE GETPERTGRNEW (LDEBU,IINSV,IOUPR,PERTNEW,
     2                         EVAL,PSPEC,
     3                         MAXSV,NSH2,NLON,NLATNEW,NGPNEW,NGP3DL,
     4                         LVER,NVAR,INDLEV,NLEV,NBYTES)
C
C=======================================================================
C     Read SVs from a GRIB file.
C-----------------------------------------------------------------------
      INTEGER INDLEV(LVER),NLEV
      INTEGER KSEC0(2),KSEC1(512),KSEC2(512),KSEC3(2),KSEC4(512)
      INTEGER IGRIB(NSH2)
C
      REAL PSEC2(512),PSEC3(2),ZFPDAT(NSH2)
      REAL ZSPVOR(NSH2,NLEV)
     2    ,ZSPDIV(NSH2,NLEV)
     3    ,ZSPT(NSH2,NLEV)
     4    ,ZSPQ(NSH2,NLEV)
     5    ,ZSPP0(NSH2)
      REAL PERTNEW(NGPNEW,LVER,NVAR), PSPEC(NSH2,LVER,NVAR)
C
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Read the wanted variables
C
C     1.1 Read 1 full field (SV)
C
      NSPVOR=0
      NSPDIV=0
      NSPT=0
      NSPQ=0
      NSPP0=0
C
      NFIELD=4*NLEV+1
      IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGRNEW: NFIELD='',I5)')
     2             NFIELD
C
      DO JFIELD=1,NFIELD
        IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGRNEW: read JFIELD='',
     2                 I5)') JFIELD
        CALL PBGRIB (IINSV,IGRIB,NSH2*NBYTES,KSIZE,KRET)
        IF(KRET.EQ.0) THEN
          IF(LDEBU) CALL GRSVCK(0)
          KRET=0
          CALL GRIBEX(KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,           
     2                ZFPDAT,NSH2,IGRIB,NSH2,IWORD,'D',KRET)
          IF(KRET.NE.0) THEN
            WRITE(IOUPR,9915) KRET
            CALL SETRCD(1)
            STOP 'GRIBEX decoding ERROR'
          ENDIF
C
C     - identify singular vector number KSEC1(42), ritz value KSEC1(54-55),
C       number of SVs contained in the file KSEC1(44), parameter 
C       KSEC1(6), and level KSEC1(8)
C
          NPARAM=KSEC1(6)
          NLEVEL=KSEC1(8)
          IF(JFIELD.EQ.1) THEN
            NSINV=KSEC1(42)
            MAXSV=KSEC1(44)
            EVAL=KSEC1(55)*EXP( LOG(10.)*KSEC1(54) )
            IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGRNEW: MAXSV,'',
     2       ''NSINV,RITZ='',2(1X,I5),1X,E12.5)') MAXSV,NSINV,EVAL
          ELSE
C
C     - check that all NFIELD refer to the same SVs
C
            IF(KSEC1(42).NE.NSINV) THEN
           WRITE(IOUPR,'(''>> Sub GETPERTGRNEW: ERROR - wrong SV index''
     2        '' - NPARAM,NLEVEL='',2(1X,I5),
     3        '' - NSINV,KSEC1(42)='',2(1X,I5))') 
     4        NPARAM,NLEVEL,NSINV,KSEC1(42)
              CALL SETRCD(1)
              STOP 'ERROR: wrong SV index'
            ENDIF
          ENDIF
          IF(LDEBU) WRITE(IOUPR,'('' >> Sub GETPERTGRNEW: found'',
     2        '' NPARAM'',I5,'' - NLEVEL='',I5)') NPARAM,NLEVEL
          IF(NPARAM.EQ.138) THEN
            NSPVOR=NSPVOR+1
            DO JSH=1,NSH2
              ZSPVOR(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.155) THEN
            NSPDIV=NSPDIV+1
            DO JSH=1,NSH2
              ZSPDIV(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.130) THEN
            NSPT=NSPT+1
            DO JSH=1,NSH2
              ZSPT(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.152) THEN
            NSPP0=NSPP0+1
            DO JSH=1,NSH2
              ZSPP0(JSH)=ZFPDAT(JSH)
            ENDDO
          ELSEIF(NPARAM.EQ.133) THEN
            NSPQ=NSPQ+1
            DO JSH=1,NSH2
              ZSPQ(JSH,NLEVEL)=ZFPDAT(JSH)
            ENDDO
          ELSE
            WRITE(IOUPR,'('' Sub GETPERTGRNEW: ERROR - '',
     2                    '' param or level not expected'')')
            CALL SETRCD(1)
            STOP 'ERROR: parameter not expected'
          ENDIF
        ELSE
          WRITE(IOUPR,'('' >> Sub GETPERTGRNEW: PBGRIB ERROR - JFIELD'',
     2                  I5)') JFIELD
          WRITE(IOUPR,'(''   KRET NE 0 - KRET='',I9)') KRET
          CALL SETRCD(1)
          STOP 'PBGRIB ERROR'                  
        ENDIF
      ENDDO
C
C     - check that all expected variables and levels have been read
C
      IF( (NSPVOR.NE.NLEV).OR.(NSPDIV.NE.NLEV).OR.
     2    (NSPT.NE.NLEV).OR.(NSPP0.NE.1).OR.(NSPQ.NE.NLEV) ) THEN
        WRITE(IOUPR,'(''  >> Sub GETPERTGRNEW: ERROR - something''
     2  '' missing - NSPVOR,NSPDIV,NSPT,NSPP0,NSPQ='',5(1X,I5))')
     3  NSPVOR,NSPDIV,NSPT,NSPP0,NSPQ
        CALL SETRCD(1)
        STOP 'ERROR: something is missing'
      ENDIF
C
C     1.2 Copy in PSPEC the wanted variables
C
      DO JSH=1,NSH2
        DO JLEV=1,LVER
          PSPEC(JSH,JLEV,1)=ZSPVOR(JSH,INDLEV(JLEV))
          PSPEC(JSH,JLEV,2)=ZSPDIV(JSH,INDLEV(JLEV))
          PSPEC(JSH,JLEV,3)=ZSPT  (JSH,INDLEV(JLEV))
        ENDDO
      ENDDO
C
C     2. Rescaling (squared norm = energy per unit mass)
C
      FACT=SQRT(101300./9.81)
      DO JVAR=1,NVAR
        DO JLEV=1,LVER
          DO JSH =1,NSH2
            PSPEC(JSH,JLEV,JVAR)=FACT*PSPEC(JSH,JLEV,JVAR)
          END DO
        END DO
      END DO
C   
C     3. Conversion from spectral vor-div to grid-point u-v
C
      DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 6 deg,
C       starting from 90N to 90S
C
        IRET=INTUVU(PSPEC(1,JLEV,1),PSPEC(1,JLEV,2),NSH2,
     2              PERTNEW(1,JLEV,1),PERTNEW(1,JLEV,2),NGPNEW)
        IF(IRET.NE.0) THEN
          WRITE(IOUPR,'('' >> Sub GETPERT: INTUVU failed-JLEV='',
     2          I4)') JLEV
          CALL SETRCD(1)
          STOP
        ENDIF
      END DO
C
C     4. Conversion from spectral to grid-point for scalar variables
C
C     - set no-wind type of interpolation
C
      IRET=INTIN('usewind',INTV,REALV,'no')
      IF(IRET.NE.0) THEN
        WRITE(IOUPR,'('' >> Sub GETPERT: INTIN usewind failed'')')
        CALL SETRCD(1)
        STOP
      ENDIF
C
      DO JVAR=3,NVAR
        DO JLEV=1,LVER
C
C     - from spectral to grid point, with latitude rows spaced 6 deg,
C       starting from 90N to 90S
C
          IRET=INTF(INGRIB,NSH2,PSPEC(1,JLEV,JVAR),
     2              OUTGRIB,NGPNEW,PERTNEW(1,JLEV,JVAR))
          IF(IRET.NE.0) THEN
            WRITE(IOUPR,'('' >> Sub GETPERTGRNEW: INTF failed-JVAR='',
     2            I4,'' - JLEV'',I4)') JVAR, JLEV
            CALL SETRCD(1)
            STOP
          ENDIF
        END DO   
      END DO   
      IF(LDEBU) WRITE(IOUPR,'('' >> GETPERTGRNEW: SV read'')')
C-----------------------------------------------------------------------
 9910 FORMAT(' >> Sub GETPERTGRNEW: ERROR IERR(U)=',I5,'JLEV=',I3)
 9915 FORMAT(' >> Sub GETPERTGRNEW: GRIBEX ERROR - KRET=',I5)
 9920 FORMAT(' >> Sub GETPERTGRNEW: ERROR IERR(V)=',I5,'JLEV=',I3)
 9930 FORMAT(' >> Sub GETPERTGRNEW: ERROR IERR(S)=',I5,'JLEV=',I3,
     2       'JVAR=',I3)
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE SELECT (PERT,IOLP,MOLP,ENOLP,WLAT,WLEV,
     2                   NLON,NLAT,LVER,NVAR,LSEL)
C
C=======================================================================
C     Select non-overlaping SVs.
C-----------------------------------------------------------------------
      INTEGER IOLP(NLON,NLAT,LVER)
      LOGICAL LSEL
      REAL PERT(NLON,NLAT,LVER,NVAR+1), WLAT(NLAT), WLEV(LVER)
C-----------------------------------------------------------------------
C
C     1. Define weight for Temperatute component
C
      WT=1004./300.
C
C     2. Compute the SV total energy, defined as (u**2+v**2+wT*T**2)
C
      DO JLEV=1,LVER
        DO JLAT=1,NLAT
          DO JLON=1,NLON
            PERT(JLON,JLAT,JLEV,NVAR+1)=PERT(JLON,JLAT,JLEV,1)**2+
     2                                  PERT(JLON,JLAT,JLEV,2)**2
          END DO
          IF (NVAR.EQ.3) THEN
            DO JLON=1,NLON
              PERT(JLON,JLAT,JLEV,NVAR+1)=PERT(JLON,JLAT,JLEV,NVAR+1)+
     2                                    WT*PERT(JLON,JLAT,JLEV,3)**2
            END DO
          ENDIF
        END DO
      END DO
C
C     3. Check whether more than half of the SV energy is located
C        where less than MOLP of the already selected SVs are
C
      ENMAX=0.
      EN1=0.
      EN2=0.
      DO JLEV=1,LVER
        DO JLAT=1,NLAT
          WW=WLAT(JLAT)*WLEV(JLEV)
          DO JLON=1,NLON
            ENMAX=MAX(ENMAX,PERT(JLON,JLAT,JLEV,NVAR+1))
            IF (IOLP(JLON,JLAT,JLEV).GT.MOLP) THEN
              EN1=EN1+PERT(JLON,JLAT,JLEV,NVAR+1)*WW
            ELSE
              EN2=EN2+PERT(JLON,JLAT,JLEV,NVAR+1)*WW
            ENDIF
          END DO
        END DO
      END DO
C
      LSEL=(EN2.GT.EN1)
C
C     4. Update the overlap function, ie add 1 to the grid-points
C        where the local total energy is greater than ENMAX
C
      IF (LSEL) THEN
        ENMAX=ENOLP*ENMAX
        DO JLEV=1,LVER
          DO JLAT=1,NLAT
            DO JLON=1,NLON
            IF (PERT(JLON,JLAT,JLEV,NVAR+1).GT.ENMAX)
     2        IOLP(JLON,JLAT,JLEV)=IOLP(JLON,JLAT,JLEV)+1
            END DO
          END DO
        END DO
      ENDIF
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE SELECTNEW (PERTNEW,IOLPNEW,MOLP,ENOLP,WLATNEW,WLEV,
     2                      NLON,NLATNEW,LVER,NVAR,LSEL)
C
C=======================================================================
C     Select non-overlaping SVs.
C-----------------------------------------------------------------------
      INTEGER IOLPNEW(NLON,NLATNEW,LVER)
      LOGICAL LSEL
      REAL PERTNEW(NLON,NLATNEW,LVER,NVAR+1), WLATNEW(NLATNEW), 
     2     WLEV(LVER)
C-----------------------------------------------------------------------
C
C     1. Define weight for Temperature component
C
      WT=1004./300.
C
C     2. Compute the SV total energy, defined as (u**2+v**2+wT*T**2)
C
      DO JLEV=1,LVER
        DO JLAT=1,NLATNEW
          DO JLON=1,NLON
            PERTNEW(JLON,JLAT,JLEV,NVAR+1)=
     2                   PERTNEW(JLON,JLAT,JLEV,1)**2+
     2                   PERTNEW(JLON,JLAT,JLEV,2)**2
          END DO
          IF (NVAR.EQ.3) THEN
            DO JLON=1,NLON
              PERTNEW(JLON,JLAT,JLEV,NVAR+1)=
     2                   PERTNEW(JLON,JLAT,JLEV,NVAR+1)+
     2                   WT*PERTNEW(JLON,JLAT,JLEV,3)**2
            END DO
          ENDIF
        END DO
      END DO
C
C     3. Check whether more than half of the SV energy is located
C        where less than MOLP of the already selected SVs are
C
      ENMAX=0.
      EN1=0.
      EN2=0.
      DO JLEV=1,LVER
        DO JLAT=1,NLATNEW
          WW=WLATNEW(JLAT)*WLEV(JLEV)
          DO JLON=1,NLON
            ENMAX=MAX(ENMAX,PERTNEW(JLON,JLAT,JLEV,NVAR+1))
            IF (IOLPNEW(JLON,JLAT,JLEV).GT.MOLP) THEN
              EN1=EN1+PERTNEW(JLON,JLAT,JLEV,NVAR+1)*WW
            ELSE
              EN2=EN2+PERTNEW(JLON,JLAT,JLEV,NVAR+1)*WW
            ENDIF
          END DO
        END DO
      END DO
C
      LSEL=(EN2.GT.EN1)
C
C     4. Update the overlap function, ie add 1 to the grid-points
C        where the local total energy is greater than ENMAX
C
      IF (LSEL) THEN
        ENMAX=ENOLP*ENMAX
        DO JLEV=1,LVER
          DO JLAT=1,NLATNEW
            DO JLON=1,NLON
            IF (PERTNEW(JLON,JLAT,JLEV,NVAR+1).GT.ENMAX)
     2        IOLPNEW(JLON,JLAT,JLEV)=IOLPNEW(JLON,JLAT,JLEV)+1
            END DO
          END DO
        END DO
      ENDIF
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE GETANER (LDEBU,IOUPR,FILENAMEAE,RMSE,NGP,
     2                    LVER,NVAR,NBYTES)
C
C=======================================================================
C     Read analysis error estimate (from OI).
C-----------------------------------------------------------------------
      PARAMETER (NARRAY=500000,NLEVANER=3)
C
      INTEGER KSEC0(2),KSEC1(512),KSEC2(512),KSEC3(2),KSEC4(512)
      INTEGER IARRAY(NARRAY)
      INTEGER NPAREX(NVAR),NLEVEX(NLEVANER)
C
      REAL PSEC2(512), PSEC3(2)
      REAL RMSE(NGP,LVER,NVAR)
C
      CHARACTER*50 FILENAMEAE
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     0. Define expected parameters and levels (to match mars request)
C        Now: U,V and geopotential height at 1000,500 and 200 hPa
C
      NPAREX(1)=131
      NPAREX(2)=132
      NPAREX(3)=156
      NLEVEX(1)=200
      NLEVEX(2)=500
      NLEVEX(3)=1000
C
C     1. Read OI analysis error estimate for u, v and phi at three model
C        levels.
C
C     1.1 Open file
C
      KRET=0
      CALL PBOPEN (IIN_AE,FILENAMEAE,'R',KRET)
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9910) IIN_AE,FILENAMEAE,KRET
        CALL SETRCD(1)
        STOP
      ENDIF
C
C     1.2 Read/write analysis error estimate
C
      DO JLEV=NLEVANER,1,-1
        DO JVAR=1,NVAR
          KRET=0
          CALL PBGRIB (IIN_AE,IARRAY,NARRAY*NBYTES,KSIZE,KRET)
          IF(KRET.EQ.0) THEN
            KRET=0
            CALL GRIBEX (KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,
     2             RMSE(1,JLEV,JVAR),NGP,IARRAY,NARRAY,KWORD,'D',KRET)
C
C     - check that the expected param and level are read
C
            NPARAM=KSEC1(6)
            NLEVEL=KSEC1(8)
            IF( (NPARAM.NE.NPAREX(JVAR)).OR.
     2          (NLEVEL.NE.NLEVEX(JLEV)) ) THEN
              WRITE(IOUPR,'('' >> GETANER: ERROR - no match ''
     2     '' between expected and read parameter or level'')')
              WRITE(IOUPR,'('' NPARAM,NPAREX='',2(1X,I5))')
     2          NPARAM,NPAREX(JVAR)
              WRITE(IOUPR,'('' NLEVEL,NLEVEX='',2(1X,I5))')
     2          NLEVEL,NLEVEX(JLEV)
              CALL SETRCD(1)
              STOP 'ERROR no match on anal-err file'
            ENDIF
            IF(KRET.NE.0) THEN
              WRITE(IOUPR,9915) KRET
              CALL SETRCD(1)
              STOP 'GRIBEX decoding ERROR'
            ENDIF
            KLEN=KSEC4(1)
            IF(KSEC4(1).NE.NGP) THEN
              WRITE(IOUPR,9925) KSEC4(1),NGP
              CALL SETRCD(1)
              STOP
            ENDIF
            IF(LDEBU) THEN
              WRITE(IOUPR,9930) JLEV,JVAR
              CALL GRPRS1(KSEC0,KSEC1)
              CALL GRPRS2(KSEC0,KSEC2,PSEC2)
            ENDIF
          ELSE
            WRITE(IOUPR,9920) IIN_AE,FILENAMEAE,KRET
          ENDIF
        END DO
      END DO
C
C     2. Vertical interpolation of wind error
C
      IF (LVER.EQ.3) THEN
        DO JVAR=1,2
          DO JGP=1,NGP
            RMSE(JGP,3,JVAR)=.75*RMSE(JGP,3,JVAR)+.25*RMSE(JGP,2,JVAR)
          END DO
        END DO
      ELSE IF (LVER.EQ.5) THEN
        DO JVAR=1,2
          DO JGP=1,NGP
            RMSE(JGP,5,JVAR)=.75*RMSE(JGP,3,JVAR)+.25*RMSE(JGP,2,JVAR)
            RMSE(JGP,4,JVAR)=.50*RMSE(JGP,3,JVAR)+.50*RMSE(JGP,2,JVAR)
            RMSE(JGP,3,JVAR)=    RMSE(JGP,2,JVAR)
            RMSE(JGP,2,JVAR)=.50*RMSE(JGP,2,JVAR)+.50*RMSE(JGP,1,JVAR)
          END DO
        END DO
      ENDIF
C
C     3. Computation of temperature error from geopotential error
C
      IF (NVAR.EQ.3) THEN
        COST1=9.81/(287.*LOG(2.5))
        COST2=9.81/(287.*LOG(2.0))
        IF (LVER.EQ.3) THEN
          DO JGP=1,NGP
            RMSE(JGP,1,3)=COST1*SQRT(RMSE(JGP,1,3)**2+RMSE(JGP,2,3)**2)
            RMSE(JGP,3,3)=COST2*SQRT(RMSE(JGP,2,3)**2+RMSE(JGP,3,3)**2)
            RMSE(JGP,2,3)=0.5*(RMSE(JGP,1,3)+RMSE(JGP,3,3))
          END DO
        ELSE IF (LVER.EQ.5) THEN
          DO JGP=1,NGP
            RMSE(JGP,1,3)=COST1*SQRT(RMSE(JGP,1,3)**2+RMSE(JGP,2,3)**2)
            RMSE(JGP,5,3)=COST2*SQRT(RMSE(JGP,2,3)**2+RMSE(JGP,3,3)**2)
            RMSE(JGP,2,3)=RMSE(JGP,1,3)
            RMSE(JGP,3,3)=0.5*(RMSE(JGP,1,3)+RMSE(JGP,5,3))
            RMSE(JGP,4,3)=RMSE(JGP,5,3)
          END DO
        ENDIF
      ENDIF
C
C     4 Close units
C
      KRET=0
      CALL PBCLOSE (IIN_AE,KRET)
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9940) IIN_AE,FILENAMEAE,KRET
        CALL SETRCD(1)
        STOP
      ENDIF
C-----------------------------------------------------------------------
 9910 FORMAT(' >> Sub GETANER: ERROR - PBOPEN failed, UNIT=',I8,
     2       ' FILE=',A50,' KRET=',I5)
 9915 FORMAT(' >> Sub GETANER: GRIBEX ERROR - KRET=',I5)
 9920 FORMAT(' >> Sub GETANER: ERROR - PBGRIB failed, UNIT=',I8,
     2       ' FILE=',A50,' KRET=',I5)
 9925 FORMAT(' >> Sub GETANER: ERROR - DIMEN NE NGP - KSEC24(1)= ',I8,
     2       ' - NGP= ',I8)
 9930 FORMAT(' >> Sub GETANER: JLEV=',I5,' - JVAR=',I5,
     2       ' - print sections  KSEC1 and KSEC2')
 9940 FORMAT(' >> Sub GETANER: ERROR - PBCLOSE failed, UNIT=',I8,
     2       ' FILE=',A50,' KRET=',I5)
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE GETNEWANER (LDEBU,IOUPR,FILENAMEAE,RMSENEW,NGPNEW,
     2                       LVER,NVAR,NBYTES,INDLEVAE)
C
C=======================================================================
C     Read analysis error estimate (from OI).
C-----------------------------------------------------------------------
      PARAMETER (NARRAY=600000)
C
      INTEGER KSEC0(2),KSEC1(512),KSEC2(512),KSEC3(2),KSEC4(512)
      INTEGER IARRAY(NARRAY)
      INTEGER NPAREX(NVAR),INDLEVAE(LVER)
C
      REAL PSEC2(512), PSEC3(2)
      REAL RMSENEW(NGPNEW,LVER,NVAR)
C
      CHARACTER*50 FILENAMEAE
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     0. Define expected parameters and levels (to match mars request)
C        Now: U,V and geopotential height at 1000,500 and 200 hPa
C
      NPAREX(1)=130
      NPAREX(2)=131
      NPAREX(3)=132
C
C     1. Read OI analysis error estimate for u, v and phi at three model
C        levels.
C
C     1.1 Open file
C
      KRET=0
      CALL PBOPEN (IIN_AE,FILENAMEAE,'R',KRET)
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9910) IIN_AE,FILENAMEAE,KRET
        CALL SETRCD(1)
        STOP
      ENDIF
C
C     1.2 Read/write analysis error estimate
C
      DO JLEV=1,LVER
        DO JVAR=1,NVAR
          IF(JVAR.EQ.1) JJVAR=3
          IF(JVAR.EQ.2) JJVAR=1
          IF(JVAR.EQ.3) JJVAR=2
          KRET=0
          CALL PBGRIB (IIN_AE,IARRAY,NARRAY*NBYTES,KSIZE,KRET)
          IF(KRET.EQ.0) THEN
            KRET=0
            CALL GRIBEX (KSEC0,KSEC1,KSEC2,PSEC2,KSEC3,PSEC3,KSEC4,
     2                   RMSENEW(1,JLEV,JJVAR),NGPNEW,
     3                   IARRAY,NARRAY,KWORD,'D',KRET)
C
C     - check that the expected param and level are read
C
            NPARAM=KSEC1(6)
            NLEVEL=KSEC1(8)
            IF( (NPARAM.NE.NPAREX(JVAR)).OR.
     2          (NLEVEL.NE.INDLEVAE(JLEV)) ) THEN
              WRITE(IOUPR,'('' >> GETNEWANER: ERROR - no match ''
     2     '' between expected and read parameter or level'')')
              WRITE(IOUPR,'('' NPARAM,NPAREX='',2(1X,I5))')
     2          NPARAM,NPAREX(JVAR)
              WRITE(IOUPR,'('' NLEVEL,INDLEVAE='',2(1X,I5))')
     2          NLEVEL,INDLEVAE(JLEV)
              CALL SETRCD(1)
              STOP 'ERROR no match on anal-err file'
            ENDIF
            IF(KRET.NE.0) THEN
              WRITE(IOUPR,9915) KRET
              CALL SETRCD(1)
              STOP 'GRIBEX decoding ERROR'
            ENDIF
            KLEN=KSEC4(1)
            IF(KSEC4(1).NE.NGPNEW) THEN
              WRITE(IOUPR,9925) KSEC4(1),NGPNEW
              CALL SETRCD(1)
              STOP
            ENDIF
            IF(LDEBU) THEN
              WRITE(IOUPR,9930) JLEV,JVAR
              CALL GRPRS1(KSEC0,KSEC1)
              CALL GRPRS2(KSEC0,KSEC2,PSEC2)
            ENDIF
          ELSE
            WRITE(IOUPR,9920) IIN_AE,FILENAMEAE,KRET
          ENDIF
        END DO
      END DO
C
C     2. Close units
C
      KRET=0
      CALL PBCLOSE (IIN_AE,KRET)
      IF(KRET.NE.0) THEN
        WRITE(IOUPR,9940) IIN_AE,FILENAMEAE,KRET
        CALL SETRCD(1)
        STOP
      ENDIF
C-----------------------------------------------------------------------
 9910 FORMAT(' >> Sub GETNEWANER: ERROR - PBOPEN failed, UNIT=',I8,
     2       ' FILE=',A50,' KRET=',I5)
 9915 FORMAT(' >> Sub GETNEWANER: GRIBEX ERROR - KRET=',I5)
 9920 FORMAT(' >> Sub GETNEWANER: ERROR - PBGRIB failed, UNIT=',I8,
     2       ' FILE=',A50,' KRET=',I5)
 9925 FORMAT(' >> Sub GETNEWANER: ERROR - DIM NE NGPNEW - KSEC24(1)= ',
     2       I8,' - NGPNEW= ',I8)
 9930 FORMAT(' >> Sub GETNEWANER: JLEV=',I5,' - JVAR=',I5,
     2       ' - print sections  KSEC1 and KSEC2')
 9940 FORMAT(' >> Sub GETNEWANER: ERROR - PBCLOSE failed, UNIT=',I8,
     2       ' FILE=',A50,' KRET=',I5)
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE SMOOTH (XX,COSLAT,NLON,NLAT)
C
C=======================================================================
C     Spatial smoothing by running average (NLON < OR = 360).
C-----------------------------------------------------------------------
      REAL XX(NLON,NLAT), COSLAT(NLAT), XF(-15:380)
C-----------------------------------------------------------------------
      NL1=NLON+1
      DO JLAT=1,NLAT
        NF2=MIN(15,NINT(1./COSLAT(JLAT)))
        RNF=1./(2.*NF2+1.)
        DO JLON=1,NF2
          XF(1-JLON)=XX(NL1-JLON,JLAT)
          XF(NLON+JLON)=XX(JLON,JLAT)
        END DO
        DO JLON=1,NLON
          XF(JLON)=XX(JLON,JLAT)
          XX(JLON,JLAT)=0.
        END DO
        DO JFIL=-NF2,NF2
          DO JLON=1,NLON
            XX(JLON,JLAT)=XX(JLON,JLAT)+XF(JLON+JFIL)
          END DO
        END DO
        DO JLON=1,NLON
          XX(JLON,JLAT)=XX(JLON,JLAT)*RNF
        END DO
      END DO
C
      DO JLON=1,NLON
        XF(JLON)=XX(JLON,1)
      END DO
C
      DO JLAT=1,NLAT-2
        RSUMW=1./(COSLAT(JLAT)+COSLAT(JLAT+1)+COSLAT(JLAT+2))
        DO JLON=1,NLON
          XX(JLON,JLAT)=RSUMW*(COSLAT(JLAT  )*XX(JLON,JLAT  )+
     2                  COSLAT(JLAT+1)*XX(JLON,JLAT+1)+
     3                  COSLAT(JLAT+2)*XX(JLON,JLAT+2))
        END DO
      END DO
C
      DO JLAT=NLAT-1,2,-1
        DO JLON=1,NLON
          XX(JLON,JLAT)=XX(JLON,JLAT-1)
        END DO
      END DO
C
      DO JLON=1,NLON
        XX(JLON,1)=XF(JLON)
      END DO
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE ROTPERT  (LDEBU,IOUPR,PERT,PTEMP,
     2                     COEF,AMPL,
     3                     RMSE,COSTF,
     4                     NDEG,NPERT,NITER,IDANG,RNORM)
C
C=======================================================================
C     Define phase-space rotation coefficients for +/- perturbations.
C-----------------------------------------------------------------------
      REAL PERT(NDEG,NPERT), PTEMP(NDEG,2), COEF(NPERT,NPERT),
     2     AMPL(NPERT,2), RMSE(NDEG), COSTF(0:NPERT)
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Initialization
C
      CRAD=ASIN(1.)/90.
      COSTF(0)=0.
C
      DO JPERT=1,NPERT
        COSTF(JPERT)=CSTFUN(PERT(1,JPERT),RMSE,NDEG)
        COSTF(0)=COSTF(0)+COSTF(JPERT)
        DO JSV=1,NPERT
          COEF(JSV,JPERT)=0.
        END DO
        COEF(JPERT,JPERT)=1.
      END DO
C
      IF(LDEBU)
     2  WRITE(IOUPR,9900) COSTF(0)/NPERT, (COSTF(JPERT),JPERT=1,NPERT)
C
C     2. Rotation based on iterative minimization of the cost function
C
      DO JITER=1,NITER
        DO JP1=1,NPERT-1
          DO JP2=JP1+1,NPERT
            MINANG=0
            FMIN=COSTF(JP1)+COSTF(JP2)
            DO IANG=IDANG,90-IDANG,IDANG
              IF (IANG.LE.45) THEN
                ANG=CRAD*IANG
              ELSE
                ANG=CRAD*(IANG-90)
              ENDIF
              CALL ROT2VEC (PERT(1,JP1),PERT(1,JP2),
     2                      PTEMP,NDEG,NDEG,ANG)
              FP1=CSTFUN(PTEMP(1,1),RMSE,NDEG)
              FP2=CSTFUN(PTEMP(1,2),RMSE,NDEG)
              FSUM=FP1+FP2
              IF (FSUM.LT.FMIN) THEN
                COSTF(0)=COSTF(0)+FSUM-FMIN
                COSTF(JP1)=FP1
                COSTF(JP2)=FP2
                FMIN=FSUM
                MINANG=IANG
              ENDIF
            END DO
            IF (MINANG.GT.45) MINANG=MINANG-90
            IF (MINANG.NE.0) THEN
              ANG=CRAD*MINANG
              CALL ROT2VEC (PERT(1,JP1),PERT(1,JP2),
     2                      PTEMP,NDEG,NDEG,ANG)
              DO JDEG=1,NDEG
                PERT(JDEG,JP1)=PTEMP(JDEG,1)
                PERT(JDEG,JP2)=PTEMP(JDEG,2)
              END DO
              CALL ROT2VEC (COEF(1,JP1),COEF(1,JP2),
     2                      PTEMP,NPERT,NDEG,ANG)
              DO JSV=1,NPERT
                COEF(JSV,JP1)=PTEMP(JSV,1)
                COEF(JSV,JP2)=PTEMP(JSV,2)
              END DO
            ENDIF
          END DO
        END DO
        IF(LDEBU) WRITE(IOUPR,9910) JITER, COSTF(0)/NPERT, 
     2                    (COSTF(JPERT),JPERT=1,NPERT)
      END DO
C
C     3. Renormalization of the rotated perturbations
C        and computation of the amplification factors
C
      SCP=SQRT(NPERT*ABS(RNORM)/COSTF(0))
C
      DO JPERT=1,NPERT
        IF (RNORM.GT.0.0) SCP=SQRT(RNORM/COSTF(JPERT))
        AMPL(JPERT,2)=0.
        DO JSV=1,NPERT
          AMPL(JPERT,2)=AMPL(JPERT,2)+AMPL(JSV,1)*COEF(JSV,JPERT)**2
          COEF(JSV,JPERT)=COEF(JSV,JPERT)*SCP
        END DO
        AMPL(JPERT,2)=SQRT(AMPL(JPERT,2))
        DO JDEG=1,NDEG
          PERT(JDEG,JPERT)=PERT(JDEG,JPERT)*SCP
        END DO
      END DO
C
C     4. Computation of r.m.s. amplitude of the ensemble of perturbations
C
      DO JDEG=1,NDEG
        RMSE(JDEG)=0.
      END DO
      DO JPERT=1,NPERT
        DO JDEG=1,NDEG
          RMSE(JDEG)=RMSE(JDEG)+PERT(JDEG,JPERT)**2
        END DO
      END DO
      DO JDEG=1,NDEG
        RMSE(JDEG)=SQRT(RMSE(JDEG)/NPERT)
      END DO
C-----------------------------------------------------------------------
 9900 FORMAT (' >> Sub ROTPERT: initial value of cost function:',
     2        F10.5//(8F10.5))
 9910 FORMAT (//'  >> Sub ROTPERT: cost function after iteration', I3,
     2        ' :',F10.5//(8F10.5))
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE ROTPERTNEW (LDEBU,IOUPR,PERTNEW,PTEMPNEW,
     2                       COEF,AMPL,
     3                       RMSENEW,COSTF,
     4                       NDEG,NPERT,NITER,IDANG,RNORM)
C
C=======================================================================
C     Define phase-space rotation coefficients for +/- perturbations.
C-----------------------------------------------------------------------
      REAL PERTNEW(NDEG,NPERT), PTEMPNEW(NDEG,2), COEF(NPERT,NPERT),
     2     AMPL(NPERT,2), RMSENEW(NDEG), COSTF(0:NPERT)
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Initialization
C
      CRAD=ASIN(1.)/90.
      COSTF(0)=0.
C
      DO JPERT=1,NPERT
        COSTF(JPERT)=CSTFUN(PERTNEW(1,JPERT),RMSENEW,NDEG)
        COSTF(0)=COSTF(0)+COSTF(JPERT)
        DO JSV=1,NPERT
          COEF(JSV,JPERT)=0.
        END DO
        COEF(JPERT,JPERT)=1.
      END DO
C
      IF(LDEBU)
     2  WRITE(IOUPR,9900) COSTF(0)/NPERT, (COSTF(JPERT),JPERT=1,NPERT)
C
C     2. Rotation based on iterative minimization of the cost function
C
      DO JITER=1,NITER
        DO JP1=1,NPERT-1
          DO JP2=JP1+1,NPERT
            MINANG=0
            FMIN=COSTF(JP1)+COSTF(JP2)
            DO IANG=IDANG,90-IDANG,IDANG
              IF (IANG.LE.45) THEN
                ANG=CRAD*IANG
              ELSE
                ANG=CRAD*(IANG-90)
              ENDIF
              CALL ROT2VEC (PERTNEW(1,JP1),PERTNEW(1,JP2),
     2                      PTEMPNEW,NDEG,NDEG,ANG)
              FP1=CSTFUN(PTEMPNEW(1,1),RMSENEW,NDEG)
              FP2=CSTFUN(PTEMPNEW(1,2),RMSENEW,NDEG)
              FSUM=FP1+FP2
              IF (FSUM.LT.FMIN) THEN
                COSTF(0)=COSTF(0)+FSUM-FMIN
                COSTF(JP1)=FP1
                COSTF(JP2)=FP2
                FMIN=FSUM
                MINANG=IANG
              ENDIF
            END DO
            IF (MINANG.GT.45) MINANG=MINANG-90
            IF (MINANG.NE.0) THEN
              ANG=CRAD*MINANG
              CALL ROT2VEC (PERTNEW(1,JP1),PERTNEW(1,JP2),
     2                      PTEMPNEW,NDEG,NDEG,ANG)
              DO JDEG=1,NDEG
                PERTNEW(JDEG,JP1)=PTEMPNEW(JDEG,1)
                PERTNEW(JDEG,JP2)=PTEMPNEW(JDEG,2)
              END DO
              CALL ROT2VEC (COEF(1,JP1),COEF(1,JP2),
     2                      PTEMPNEW,NPERT,NDEG,ANG)
              DO JSV=1,NPERT
                COEF(JSV,JP1)=PTEMPNEW(JSV,1)
                COEF(JSV,JP2)=PTEMPNEW(JSV,2)
              END DO
            ENDIF
          END DO
        END DO
        IF(LDEBU) WRITE(IOUPR,9910) JITER, COSTF(0)/NPERT, 
     2                    (COSTF(JPERT),JPERT=1,NPERT)
      END DO
C
C     3. Renormalization of the rotated perturbations
C        and computation of the amplification factors
C
      SCP=SQRT(NPERT*ABS(RNORM)/COSTF(0))
C
      DO JPERT=1,NPERT
        IF (RNORM.GT.0.0) SCP=SQRT(RNORM/COSTF(JPERT))
        AMPL(JPERT,2)=0.
        DO JSV=1,NPERT
          AMPL(JPERT,2)=AMPL(JPERT,2)+AMPL(JSV,1)*COEF(JSV,JPERT)**2
          COEF(JSV,JPERT)=COEF(JSV,JPERT)*SCP
        END DO
        AMPL(JPERT,2)=SQRT(AMPL(JPERT,2))
        DO JDEG=1,NDEG
          PERTNEW(JDEG,JPERT)=PERTNEW(JDEG,JPERT)*SCP
        END DO
      END DO
C
C     4. Computation of r.m.s. amplitude of the ensemble of perturbations
C
      DO JDEG=1,NDEG
        RMSENEW(JDEG)=0.
      END DO
      DO JPERT=1,NPERT
        DO JDEG=1,NDEG
          RMSENEW(JDEG)=RMSENEW(JDEG)+PERTNEW(JDEG,JPERT)**2
        END DO
      END DO
      DO JDEG=1,NDEG
        RMSENEW(JDEG)=SQRT(RMSENEW(JDEG)/NPERT)
      END DO
C-----------------------------------------------------------------------
 9900 FORMAT (' >> Sub ROTPERTNEW: initial value of cost function:',
     2        F10.5//(8F10.5))
 9910 FORMAT (//'  >> Sub ROTPERTNEW: cost function after iteration', 
     2        I3,' :',F10.5//(8F10.5))
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE ROTSIMP (LDEBU,IOUPR,IUWRK,PERT,PTEMP,COEF,AMPL,
     2                    RMSE,COSTF,NDEG,NPERT,NITER,IDANG,RNORM)
C
C=======================================================================
C     Define phase-space rotation coefficients for SIMPLEX perturbations.
C-----------------------------------------------------------------------
      REAL PERT(NDEG,NPERT), PTEMP(NDEG,2), COEF(NPERT,NPERT),
     2     AMPL(NPERT,2), RMSE(NDEG), COSTF(0:NPERT,2)
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Initialization
C
      CRAD=ASIN(1.)/90.
C
      CALL SIMPLEX (COEF,NSV)
C
      JITER=0
      COSTF(0,1)=0.
      COSTF(0,2)=0.
C
      DO JSV=1,NSV
        COSTF(JSV,1)=CSTFUN(PERT(1,JSV),RMSE,NDEG)
        COSTF(0,1)=COSTF(0,1)+COSTF(JSV,1)
        COSTF(JSV,2)=COSTF(JSV,1)*VARSQ(COEF(1,JSV),NPERT)
        COSTF(0,2)=COSTF(0,2)+COSTF(JSV,2)
      END DO
C
      IF(LDEBU) THEN
        WRITE(IOUPR,9900) COSTF(0,1)/NSV, (COSTF(JSV,1),JSV=1,NSV)
        WRITE(IOUPR,9910) JITER, COSTF(0,2)/COSTF(0,1),
     2            (COSTF(JSV,2)/COSTF(JSV,1),JSV=1,NSV)
      ENDIF
C
C     2. Rotation of simplex axes based on iterative minimization 
C        of the weighted variance of squared coefficients
C
      DO JITER=1,NITER
        DO JSV1=1,NSV-1
          DO JSV2=JSV1+1,NSV
            MINANG=0
            FMIN=COSTF(JSV1,2)+COSTF(JSV2,2)
            DO IANG=IDANG,180,IDANG
              ANG=CRAD*IANG
              CALL ROT2VEC (COEF(1,JSV1),COEF(1,JSV2),
     2                      PTEMP,NPERT,NDEG,ANG)
              FP1=COSTF(JSV1,1)*VARSQ(PTEMP(1,1),NPERT)
              FP2=COSTF(JSV2,1)*VARSQ(PTEMP(1,2),NPERT)
              FSUM=FP1+FP2
              IF (FSUM.LT.FMIN) THEN
                COSTF(0,2)=COSTF(0,2)+FSUM-FMIN
                COSTF(JSV1,2)=FP1
                COSTF(JSV2,2)=FP2
                FMIN=FSUM
                MINANG=IANG
              ENDIF
            END DO
            IF (MINANG.NE.0) THEN
              ANG=CRAD*MINANG
              CALL ROT2VEC (COEF(1,JSV1),COEF(1,JSV2),
     2                      PTEMP,NPERT,NDEG,ANG)
              DO JPERT=1,NPERT
                COEF(JPERT,JSV1)=PTEMP(JPERT,1)
                COEF(JPERT,JSV2)=PTEMP(JPERT,2)
              END DO
            ENDIF
          END DO
        END DO
        IF(LDEBU) WRITE(IOUPR,9910) JITER, COSTF(0,2)/COSTF(0,1),
     2                    (COSTF(JSV,2)/COSTF(JSV,1),JSV=1,NSV)
      END DO
C
C     3. Transposition of the coefficient matrix
C
      DO JP2=2,NPERT
        DO JP1=1,JP2-1
          CTEMP=COEF(JP1,JP2)
          COEF(JP1,JP2)=COEF(JP2,JP1)
          COEF(JP2,JP1)=CTEMP
        END DO
      END DO
C
C     4. Computation of simplex perturbations in physical space
C
      COSTF(0,1)=0.
C
      DO JPERT=1,NPERT
        CALL LCOVEC (PERT,COEF(1,JPERT),NDEG,NSV,PTEMP)
        COSTF(JPERT,1)=CSTFUN(PTEMP,RMSE,NDEG)
        COSTF(0,1)=COSTF(0,1)+COSTF(JPERT,1)
        WRITE (IUWRK) (PTEMP(JDEG,1),JDEG=1,NDEG)
      END DO
      REWIND (IUWRK)
      IF(LDEBU) WRITE(IOUPR,9920) COSTF(0,1)/NPERT, 
     2                  (COSTF(JPERT,1),JPERT=1,NPERT)
C
C     5. Renormalization of the rotated perturbations
C        and computation of the amplification factors
C
      SCP=SQRT(NPERT*ABS(RNORM)/COSTF(0,1))
      DO JPERT=1,NPERT
        READ (IUWRK) (PERT(JDEG,JPERT),JDEG=1,NDEG)
        IF (RNORM.GT.0.0) SCP=SQRT(RNORM/COSTF(JPERT,1))
        AMPL(JPERT,2)=0.
        DO JSV=1,NPERT
          AMPL(JPERT,2)=AMPL(JPERT,2)+AMPL(JSV,1)*COEF(JSV,JPERT)**2
          COEF(JSV,JPERT)=COEF(JSV,JPERT)*SCP
        END DO   
        AMPL(JPERT,2)=SQRT(AMPL(JPERT,2))
        DO JDEG=1,NDEG
          PERT(JDEG,JPERT)=PERT(JDEG,JPERT)*SCP
        END DO
      END DO
C
C     6. Computation of r.m.s. amplitude of the ensemble of perturbations
C
      DO JDEG=1,NDEG
        RMSE(JDEG)=0.
      END DO
      DO JPERT=1,NPERT
        DO JDEG=1,NDEG
          RMSE(JDEG)=RMSE(JDEG)+PERT(JDEG,JPERT)**2
        END DO
      END DO
      DO JDEG=1,NDEG
        RMSE(JDEG)=SQRT(RMSE(JDEG)/NPERT)
      END DO
C-----------------------------------------------------------------------
 9900 FORMAT (' >> Sub ROTSIMP: initial value of cost function:',
     2        F10.5//(8F10.5))
 9910 FORMAT (//' >> Sub ROTSIMP: variance of sq. coef. after iteratn',
     2         I3,' :',F10.5//(8F10.5))
 9920 FORMAT (' >> Sub ROTSIMP: final value of the cost function :',
     2        F10.5//(8F10.5))
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------
      

C=======================================================================
C
      SUBROUTINE ROTSIMPNEW (LDEBU,IOUPR,IUWRK,PERTNEW,PTEMPNEW,
     2                     COEF,AMPL,
     3                     RMSENEW,COSTF,
     4                     NDEG,NPERT,NITER,IDANG,RNORM)
C
C=======================================================================
C     Define phase-space rotation coefficients for SIMPLEX perturbations.
C-----------------------------------------------------------------------
      REAL PERTNEW(NDEG,NPERT), PTEMPNEW(NDEG,2), COEF(NPERT,NPERT),
     2     AMPL(NPERT,2), RMSENEW(NDEG), COSTF(0:NPERT,2)
      LOGICAL LDEBU
C-----------------------------------------------------------------------
C
C     1. Initialization
C
      CRAD=ASIN(1.)/90.
C
      CALL SIMPLEX (COEF,NSV)
C
      JITER=0
      COSTF(0,1)=0.
      COSTF(0,2)=0.
C
      DO JSV=1,NSV
        COSTF(JSV,1)=CSTFUN(PERTNEW(1,JSV),RMSENEW,NDEG)
        COSTF(0,1)=COSTF(0,1)+COSTF(JSV,1)
        COSTF(JSV,2)=COSTF(JSV,1)*VARSQ(COEF(1,JSV),NPERT)
        COSTF(0,2)=COSTF(0,2)+COSTF(JSV,2)
      END DO
C
      IF(LDEBU) THEN
        WRITE(IOUPR,9900) COSTF(0,1)/NSV, (COSTF(JSV,1),JSV=1,NSV)
        WRITE(IOUPR,9910) JITER, COSTF(0,2)/COSTF(0,1),
     2            (COSTF(JSV,2)/COSTF(JSV,1),JSV=1,NSV)
      ENDIF
C
C     2. Rotation of simplex axes based on iterative minimization 
C        of the weighted variance of squared coefficients
C
      DO JITER=1,NITER
        DO JSV1=1,NSV-1
          DO JSV2=JSV1+1,NSV
            MINANG=0
            FMIN=COSTF(JSV1,2)+COSTF(JSV2,2)
            DO IANG=IDANG,180,IDANG
              ANG=CRAD*IANG
              CALL ROT2VEC (COEF(1,JSV1),COEF(1,JSV2),
     2                      PTEMPNEW,NPERT,NDEG,ANG)
              FP1=COSTF(JSV1,1)*VARSQ(PTEMPNEW(1,1),NPERT)
              FP2=COSTF(JSV2,1)*VARSQ(PTEMPNEW(1,2),NPERT)
              FSUM=FP1+FP2
              IF (FSUM.LT.FMIN) THEN
                COSTF(0,2)=COSTF(0,2)+FSUM-FMIN
                COSTF(JSV1,2)=FP1
                COSTF(JSV2,2)=FP2
                FMIN=FSUM
                MINANG=IANG
              ENDIF
            END DO
            IF (MINANG.NE.0) THEN
              ANG=CRAD*MINANG
              CALL ROT2VEC (COEF(1,JSV1),COEF(1,JSV2),
     2                      PTEMPNEW,NPERT,NDEG,ANG)
              DO JPERT=1,NPERT
                COEF(JPERT,JSV1)=PTEMPNEW(JPERT,1)
                COEF(JPERT,JSV2)=PTEMPNEW(JPERT,2)
              END DO
            ENDIF
          END DO
        END DO
        IF(LDEBU) WRITE(IOUPR,9910) JITER, COSTF(0,2)/COSTF(0,1),
     2                    (COSTF(JSV,2)/COSTF(JSV,1),JSV=1,NSV)
      END DO
C
C     3. Transposition of the coefficient matrix
C
      DO JP2=2,NPERT
        DO JP1=1,JP2-1
          CTEMP=COEF(JP1,JP2)
          COEF(JP1,JP2)=COEF(JP2,JP1)
          COEF(JP2,JP1)=CTEMP
        END DO
      END DO
C
C     4. Computation of simplex perturbations in physical space
C
      COSTF(0,1)=0.
C
      DO JPERT=1,NPERT
        CALL LCOVEC (PERTNEW,COEF(1,JPERT),NDEG,NSV,PTEMP)
        COSTF(JPERT,1)=CSTFUN(PTEMPNEW,RMSENEW,NDEG)
        COSTF(0,1)=COSTF(0,1)+COSTF(JPERT,1)
        WRITE (IUWRK) (PTEMPNEW(JDEG,1),JDEG=1,NDEG)
      END DO
      REWIND (IUWRK)
      IF(LDEBU) WRITE(IOUPR,9920) COSTF(0,1)/NPERT, 
     2                  (COSTF(JPERT,1),JPERT=1,NPERT)
C
C     5. Renormalization of the rotated perturbations
C        and computation of the amplification factors
C
      SCP=SQRT(NPERT*ABS(RNORM)/COSTF(0,1))
      DO JPERT=1,NPERT
        READ (IUWRK) (PERTNEW(JDEG,JPERT),JDEG=1,NDEG)
        IF (RNORM.GT.0.0) SCP=SQRT(RNORM/COSTF(JPERT,1))
        AMPL(JPERT,2)=0.
        DO JSV=1,NPERT
          AMPL(JPERT,2)=AMPL(JPERT,2)+AMPL(JSV,1)*COEF(JSV,JPERT)**2
          COEF(JSV,JPERT)=COEF(JSV,JPERT)*SCP
        END DO   
        AMPL(JPERT,2)=SQRT(AMPL(JPERT,2))
        DO JDEG=1,NDEG
          PERTNEW(JDEG,JPERT)=PERTNEW(JDEG,JPERT)*SCP
        END DO
      END DO
C
C     6. Computation of r.m.s. amplitude of the ensemble of perturbations
C
      DO JDEG=1,NDEG
        RMSENEW(JDEG)=0.
      END DO
      DO JPERT=1,NPERT
        DO JDEG=1,NDEG
          RMSENEW(JDEG)=RMSENEW(JDEG)+PERTNEW(JDEG,JPERT)**2
        END DO
      END DO
      DO JDEG=1,NDEG
        RMSENEW(JDEG)=SQRT(RMSENEW(JDEG)/NPERT)
      END DO
C-----------------------------------------------------------------------
 9900 FORMAT (' >> Sub ROTSIMPNEW: initial value of cost function:',
     2        F10.5//(8F10.5))
 9910 FORMAT (//' >> Sub ROTSIMPNEW: varian of sq. coef. after iteratn',
     2         I3,' :',F10.5//(8F10.5))
 9920 FORMAT (' >> Sub ROTSIMPNEW: final value of the cost function :',
     2        F10.5//(8F10.5))
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------
      

C=======================================================================
C
      SUBROUTINE SIMPLEX (COEF,NSV)
C
C=======================================================================
C-----------------------------------------------------------------------
      REAL COEF(0:NSV,NSV+1)
C-----------------------------------------------------------------------
      RNSV=REAL(NSV+1)/REAL(NSV)
      DO JSV=1,NSV+1
        DO JPERT=0,NSV
          COEF(JPERT,JSV)=0.
        END DO
      END DO
C
      DO JSV=1,NSV
        CSV=SQRT(RNSV/(JSV*(JSV+1)))
        COEF(JSV,JSV)=JSV*CSV
        DO JPERT=0,JSV-1
          COEF(JPERT,JSV)=-CSV
        END DO
      END DO
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE ROT2VEC (V1,V2,VOUT,NDEG,NOUT,ANG)
C
C=======================================================================
      REAL V1(NDEG), V2(NDEG), VOUT(NOUT,2)
C-----------------------------------------------------------------------
      COSANG=COS(ANG)
      SINANG=SIN(ANG)
      DO JDEG=1,NDEG
        VOUT(JDEG,1)=COSANG*V1(JDEG)-SINANG*V2(JDEG)
        VOUT(JDEG,2)=SINANG*V1(JDEG)+COSANG*V2(JDEG)
      END DO   
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      SUBROUTINE LCOVEC (V1,CV,NDAT,NVEC,V2)
C
C=======================================================================
C     Linear combination of vectors
C-----------------------------------------------------------------------
C
      REAL V1(NDAT,NVEC), CV(NVEC), V2(NDAT)
C-----------------------------------------------------------------------
      DO J=1,NDAT
        V2(J)=CV(1)*V1(J,1)
      END DO
      DO JVEC=2,NVEC
        DO J=1,NDAT
          V2(J)=V2(J)+CV(JVEC)*V1(J,JVEC)
        END DO
      END DO
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      FUNCTION CSTFUN (PERT,RMSE,NDEG)
C
C=======================================================================
      REAL PERT(NDEG), RMSE(NDEG)
C-----------------------------------------------------------------------
      CSTFUN=0.
      DO JDEG=1,NDEG
        CSTFUN=CSTFUN+RMSE(JDEG)*PERT(JDEG)**8
      END DO
      CSTFUN=SQRT(SQRT(CSTFUN))
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------


C=======================================================================
C
      FUNCTION VARSQ (V1,NDEG)
C
C=======================================================================
      REAL V1(NDEG)
C-----------------------------------------------------------------------
      SUMSQ=0.
      VARSQ=0.
      DO JDEG=1,NDEG
        SUMSQ=SUMSQ+V1(JDEG)**2
        VARSQ=VARSQ+V1(JDEG)**4
      END DO
      VARSQ=VARSQ-SUMSQ**2/NDEG
C-----------------------------------------------------------------------
      RETURN
      END
C-----------------------------------------------------------------------
