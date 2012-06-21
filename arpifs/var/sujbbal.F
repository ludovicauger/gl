      SUBROUTINE SUJBBAL(CDJBTYPE,KPRT)


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG   ,NSMAX    ,NCMAX    ,NUMP
      USE YOMCT0   , ONLY : NPROC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMJG    , ONLY : LINBAL   ,LGSA     ,NFGMASS  ,NFGGRAV  ,
     &            NGEOBAL  ,NBIGEPS  ,NSMAEPS  ,SMAEPSM  ,SMAEPSW  ,
     &            BIGEPSM  ,BIGEPSW  ,EPSBALM  ,EPSBALW  ,STPS     ,
     &            SDIV     ,BFACT1   ,BFACT2
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMGEM   , ONLY : RSTRET
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMMP    , ONLY : MYPROC

#ifdef DOC
!**** *SUJBBAL* - Prepare balance specifications for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUJBBAL
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : KPRT = print level

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     96-03-06 F.Bouttier : write original
!     96-01-03 J-N Thepaut (was in sugerco) : constant EPSBAL when stretching
!     96-07-18 F.Bouttier : implement John Derber's statistical balance
!     97-11-13 J-N Thepaut IFLEV initialization
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Temporary data arrays
      INTEGER,ALLOCATABLE :: IASM0(:)
      REAL,ALLOCATABLE :: ZSTPS(:,:,:),ZSDIV(:,:,:)
      REAL,ALLOCATABLE :: ZBFACT1(:),ZBFACT2(:)
!        GSA file-specific data
      CHARACTER CLID*10,CLCOM*70

!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
!     -----------------------------------------------------------------

!        0. Preliminary printouts

      WRITE(NULOUT,*) 'SUJBBAL: Jb balance, config=',CDJBTYPE
      IF(CDJBTYPE=='NONSEP93') THEN
        IF(LINBAL)THEN
          WRITE(NULOUT,*) ' Beta-plane linear balance (BALADS)'
          IF(NGEOBAL.EQ.2) WRITE(NULOUT,*) '   on unstretched sphere'
        ELSE
          WRITE(NULOUT,*) ' Semi-implicit NMI balance (FLTMODE)'
        ENDIF
        IF(NCMAX.EQ.NSMAX)THEN
          WRITE(NULOUT,*) ' Weight of unbalanced part=f(n)    (EPSBAL)'
        ELSE
          WRITE(NULOUT,*) ' Stretching -> EPSBAL is constant'
        ENDIF
        WRITE(NULOUT,*) ' Tides treatment in spectral space (COSTRAJG)'
      ELSEIF(CDJBTYPE=='STABAL96') THEN
        WRITE(NULOUT,*) ' Statistical linear balance (BALSTAT)'
      ELSE
        CALL ABORT('Unknown Jb balance config')
      ENDIF
!-----------------------------------------------------------------------

!         1. Initialize weighting of balanced/unbalanced parts

      IF(CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '1. Initializing weight of unbalanced 
     &   departures'

!        M=mass  W=wind      
!        NBIGEPS,NSMAEPS = wavenumbers n defining 'large' and 'small' scales
!        ZSMAEPSx,ZLAREPSx = values of EPSBALx at large and small scales
!        EPSBALx is piecewise linear, constant at small scale, linearly 
!                extrapolated for small scales
        DO JN=0,NSMAX
          EPSBALM(JN) = MAX(BIGEPSM, 
     &      (SMAEPSM-BIGEPSM)*(JN-NBIGEPS)/(NSMAEPS-NBIGEPS)+BIGEPSM)
          EPSBALW(JN) = MAX(BIGEPSW, 
     &      (SMAEPSW-BIGEPSW)*(JN-NBIGEPS)/(NSMAEPS-NBIGEPS)+BIGEPSW)
        ENDDO

!       Diagnostic of EPSBALM/W
        IF(KPRT.GE.2)THEN
111       FORMAT('N=',I3,'   EPSBALM=',F9.3,'   EPSBALW=',F9.3)
          DO JN=0,NSMAX
            WRITE(NULOUT,111) JN,EPSBALM(JN),EPSBALW(JN)
          ENDDO
        ENDIF
      ENDIF
!-----------------------------------------------------------------------

!         2. Diagnose treatment of tidal waves

      IF(CDJBTYPE=='NONSEP93') THEN
        WRITE(NULOUT,*) '2. Treatment of tidal waves :'
!       Excerpt from COSTRAJG code - check if it is consistent !
!       Those parameters should be in the namelist
        NFGMASS=2
        IGRAV0 = NFGGRAV
        IGRAV1 = NFGGRAV+1
        IGRAV2 = NFGGRAV+2
        IF (ABS(RSTRET-1.) .LE. 0.01) THEN 
          IMODEU=NFLEVG-10
          IGRAV0W=11
        ELSE
          IMODEU=0
          IGRAV0W=IGRAV0
        ENDIF
        WRITE(NULOUT,*) '     univariate if m=0      and n<=',IGRAV0
        WRITE(NULOUT,*) '     univariate if abs(m)=1 and n<=',IGRAV1
        WRITE(NULOUT,*) '     univariate if abs(m)=2 and n<=',IGRAV2
        WRITE(NULOUT,*) ' NB. analysis is also univariate for some',
     &                  ' vertical modes.'
        WRITE(NULOUT,*) '     IMODEU= ',IMODEU,'  IGRAV0W= ',IGRAV0W
        WRITE(NULOUT,*) ' For more information look at COSTRAJG code.'
      ENDIF
!-----------------------------------------------------------------------

!         2. Setup of the statistical balance operator (John Derber)

      IF(CDJBTYPE=='STABAL96')THEN
        WRITE(NULOUT,*) '3. Read data for statistical balance operator'

!                2.1 Allocate input arrays

        ITRUNC=106
        IFLEV=NFLEVG
        WRITE(NULOUT,*) '   assumed file geometry : ',
     &                 ' nsmax=',itrunc,' nflev=',iflev
        ISPEC2=(ITRUNC+1)*(ITRUNC+2)
        ALLOCATE(IASM0(0:ITRUNC))
        ALLOCATE(ZSDIV(IFLEV,IFLEV,0:ITRUNC),
     &           ZSTPS(IFLEV+1,2*IFLEV,0:ITRUNC),
     &           ZBFACT1(ISPEC2),ZBFACT2(ISPEC2)  )
        WRITE(NULOUT,9990) 'IASM0   ',SIZE(IASM0)
        WRITE(NULOUT,9990) 'ZSTPS   ',SIZE(ZSTPS),SHAPE(ZSTPS)
        WRITE(NULOUT,9990) 'ZSDIV   ',SIZE(ZSDIV),SHAPE(ZSDIV)
        WRITE(NULOUT,9990) 'ZBFACT1 ',SIZE(ZBFACT1),SHAPE(ZBFACT1)
        WRITE(NULOUT,9990) 'ZBFACT2 ',SIZE(ZBFACT2),SHAPE(ZBFACT2)
 9990   FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!                 2.2.1 Read STABAL file, binary style

        IF (MYPROC==1) THEN
          IF (.NOT.LGSA) THEN
            OPEN(UNIT=NULTMP,FILE='stps',FORM='UNFORMATTED')
            READ(NULTMP) ZSTPS
            READ(NULTMP) ZSDIV
            READ(NULTMP) ZBFACT1
            READ(NULTMP) ZBFACT2
            CLOSE(UNIT=NULTMP)
          ELSE

!                 2.2.2 Read STABAL file, GSA style

!             GSA file header
            OPEN(NULTMP,FILE='stabal96.bal',FORM='unformatted')
            READ(NULTMP) CLID
            WRITE(NULOUT,*) 'GSA ID=',CLID
            IF(CLID.NE.'STABAL96') CALL ABOR1('Bad ID in GSA file')
            READ(NULTMP) CLCOM
            WRITE(NULOUT,*) ' Description : ',CLCOM
            READ(NULTMP) IORIG,IDATE,ITIME,INBSET
            WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,ITIME

!             GSA set 1 : header and (fact1,fact2) coefficients
            WRITE(NULOUT,*) ' reading GSA set 1'
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF(ITYPMAT/=4) CALL ABOR1('Not horiz balance in GSA set 1')
            IF(IDIM2/=ISPEC2) CALL ABOR1('Bad resolution in GSA set 1')
            READ(NULTMP)
            READ(NULTMP) (ZBFACT1(JJ),JJ=1,ISPEC2),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            READ(NULTMP)
            READ(NULTMP) (ZBFACT2(JJ),JJ=1,ISPEC2),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')

!             GSA set 2 : SDIV matrices
            WRITE(NULOUT,*) ' reading GSA set 2'
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF(ITYPMAT/=5) CALL ABOR1('Not vert balance in GSA set 2')
            IF((IDIM1/=IFLEV).OR.(IDIM2/=IFLEV)) 
     &              CALL ABOR1('Bad vertical resolution in GSA set 2')
            IF((IPAR1/=11).OR.(IPAR2/=15))
     &              CALL ABOR1('Not Pb->divb operator in GSA set 2')
            DO JN=0,ITRUNC
              READ(NULTMP)
              READ(NULTMP) ((ZSDIV(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV),
     &         ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO

!         GSA set 3 : STPS/T matrices
            WRITE(NULOUT,*) ' reading GSA set 3'
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF((IPAR1/=13).OR.(IPAR2/=15))
     &              CALL ABOR1('Not Pb->Tpsb operator in GSA set 3')
            DO JN=0,ITRUNC
              READ(NULTMP)
              READ(NULTMP) ((ZSTPS(JJ,JK,JN),JK=1,IFLEV),JJ=1,IFLEV+1),
     &         ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO

!             GSA set 4 : STPS/div matrices
            WRITE(NULOUT,*) ' reading GSA set 4'
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF((IPAR1/=13).OR.(IPAR2/=12))
     &              CALL ABOR1('Not divu->Tpsb operator in GSA set 4')
            DO JN=0,ITRUNC
              READ(NULTMP)
              READ(NULTMP) ((ZSTPS(JJ,IFLEV+JK,JN)
     &                      ,JK=1,IFLEV),JJ=1,IFLEV+1),ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO

            CLOSE(NULTMP)
          ENDIF
        ENDIF

!                 2.3 Distribute to other processors

        IF (NPROC>1) THEN
          CALL COMMJBBAL(IFLEV,ITRUNC,ISPEC2,
     &                   ZBFACT1,ZBFACT2,ZSDIV,ZSTPS)
        ENDIF

!                 2.4 Convert into model geometry

        IF (IFLEV/=NFLEV) 
     &         CALL ABOR1(' Vertical balance interpol not implemented')
        IF (NSMAX>ITRUNC) CALL ABOR1(' Stat balance is only up to T106')
        IF (NSMAX<ITRUNC) WRITE(NULOUT,*) 'Truncating balance'
        SDIV(:,:,:)=ZSDIV(:,:,0:NSMAX)
        STPS(:,:,:)=ZSTPS(:,:,0:NSMAX)
        INSM=1
        DO JM=0,ITRUNC
          IASM0(JM)=INSM
          INSM=INSM+(ITRUNC+1-JM)*2
        ENDDO
        DO JMLOC=1,NUMP
          JM=MYMS(JMLOC)
          DO IRI=0,MIN(1,JM)
            DO IM=JM,NSMAX
              INM=NASM0(JM)+(IM-JM)*2+IRI
              ININM=IASM0(JM)+(IM-JM)*2+IRI
              BFACT1(INM)=ZBFACT1(ININM)
              BFACT2(INM)=ZBFACT2(ININM)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE SUJBBAL
