      SUBROUTINE SUEJBBAL(CDJBTYPE,KPRT)


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG   ,NSMAX    ,NCMAX    ,
     &                      NUMP     ,NSPEC2G
      USE YOMCT0   , ONLY : NPROC
      USE YOMJG    , ONLY : LINBAL   ,LGSA     ,NFGMASS  ,NFGGRAV  ,
     &            NGEOBAL  ,NBIGEPS  ,NSMAEPS  ,SMAEPSM  ,SMAEPSW  ,
     &            BIGEPSM  ,BIGEPSW  ,EPSBALM  ,EPSBALW  ,STPS     ,
     &            SDIV     ,SHUM     ,BFACT
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMGEM   , ONLY : RSTRET
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMMP    , ONLY : MYPROC

#ifdef DOC
!**** *SUEJBBAL* - Prepare balance specifications for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBBAL
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : KPRT = print level

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------

!     Externals: see below.
!     ----------

!     Author : Andras Horanyi *CNRM/GMAP/EXT*
!     --------

!     Modifications :
!     ---------------
!     97-11-21 ORIGINAL
!     98-04-20 Modified : M. Siroka - new Jb - reading bal files (beta,q)
!     98-06-24 Modified : M. Siroka - checking domain params. (EDOG routine) 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Temporary data arrays
      INTEGER,ALLOCATABLE :: IASM0(:)
      REAL,ALLOCATABLE :: ZSTPS(:,:,:),ZSDIV(:,:,:),ZSHUM(:,:,:)
      REAL,ALLOCATABLE :: ZBFACT(:)
!        GSA file-specific data
      CHARACTER CLID*10,CLCOM*70

!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
!     -----------------------------------------------------------------

!        0. Preliminary printouts

      WRITE(NULOUT,*) 'SUEJBBAL: Jb balance, config=',CDJBTYPE
      IF(CDJBTYPE=='NONSEP93') THEN
        IF(LINBAL)THEN
          WRITE(NULOUT,*) ' Beta-plane linear balance (EBALADS)'
          IF(NGEOBAL.EQ.2) WRITE(NULOUT,*) '   on unstretched sphere'
        ELSE
          WRITE(NULOUT,*) ' Semi-implicit NMI balance (FLTMODE)'
           CALL ABOR1('NOT VALID OPTION FOR ALADIN')
        ENDIF
        IF(NCMAX.EQ.NSMAX)THEN
          WRITE(NULOUT,*) ' Weight of unbalanced part=f(n)    (EPSBAL)'
        ELSE
          WRITE(NULOUT,*) ' Stretching -> EPSBAL is constant'
        ENDIF
        WRITE(NULOUT,*) ' Tides treatment in spectral space (ECOSTRAJG)'
      ELSEIF(CDJBTYPE=='STABAL96') THEN
        WRITE(NULOUT,*) ' Statistical linear balance (BALSTAT)'
!        CALL ABOR1('NOT YET IMPLEMENTED FOR ALADIN') 
      ELSE
        CALL ABOR1('Unknown Jb balance config')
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
        WRITE(NULOUT,*) ' For more information look at ECOSTRAJG code.'
      ENDIF
!-----------------------------------------------------------------------

!         2. Setup of the statistical balance operator (John Derber)

      IF(CDJBTYPE=='STABAL96')THEN
!
        WRITE(NULOUT,*) '3. Read data for statistical balance operator'

!                2.1 Allocate input arrays

        ITRUNC=NSMAX
        IFLEV=NFLEVG
        WRITE(NULOUT,*) '   assumed file geometry : ',
     &                 ' nsmax=',itrunc,' nflev=',iflev
        ISPEC2=NSPEC2G
        ALLOCATE(IASM0(0:ITRUNC))
        ALLOCATE(ZSDIV(IFLEV,IFLEV,0:ITRUNC),
     &           ZSTPS(IFLEV+1,2*IFLEV,0:ITRUNC),
     &           ZSHUM(IFLEV,3*IFLEV+1,0:ITRUNC),ZBFACT(ISPEC2)  )
        WRITE(NULOUT,9990) 'IASM0   ',SIZE(IASM0)
        WRITE(NULOUT,9990) 'ZSTPS   ',SIZE(ZSTPS),SHAPE(ZSTPS)
        WRITE(NULOUT,9990) 'ZSDIV   ',SIZE(ZSDIV),SHAPE(ZSDIV)
        WRITE(NULOUT,9990) 'ZSHUM   ',SIZE(ZSHUM),SHAPE(ZSHUM)
        WRITE(NULOUT,9990) 'ZBFACT  ',SIZE(ZBFACT),SHAPE(ZBFACT)
 9990   FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!                 2.2.1 Read STABAL file, binary style

        IF (MYPROC==1) THEN
          IF (.NOT.LGSA) THEN
            CALL ABOR1
     &        ('Option ".NOT. LGSA" is not implemented for ALADIN')
          ELSE

!                 2.2.2 Read STABAL file, GSA style
!
!  GSA file header
!
            OPEN(NULTMP,FILE='stabal96.bal',FORM='unformatted')
            READ(NULTMP) CLID
            WRITE(NULOUT,*) 'GSA ID=',CLID
            IF(CLID/='ALADIN98') CALL ABOR1('Bad ID in GSA file')
            READ(NULTMP) CLCOM
            WRITE(NULOUT,*) ' Description : ',CLCOM
            READ(NULTMP) IORIG,IDATE,ITIME,INBSET
            WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,ITIME
!
!         GSA set 0 header : model geometry definition (LAM case !)
!
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
!
            IF (ITYPMAT/=0) CALL ABOR1('No model geometry description')
            IF ((IDIM1/=1).OR.(IDIM2/=13).OR.(IPAR1/=50).OR.(IPAR2/=0)
     &         .OR.(ITYPDI1/=0).OR.(ITYPDI2/=0)) CALL ABOR1
     &         ('Nonexpected parameters for model geometry description')

            READ(NULTMP)
            READ(NULTMP)

            READ(NULTMP) PLON1,PLAT1,PLON2,PLAT2,PLON0,PLAT0,
     &                   KDGL,KDLON,KDGUX,KDLUX,KSMAX,KMSMAX,KFLEVG,
     &                   ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
!
!  check model geometry description 
!    (LELAM case, adapted for VPP files only, for CRAY files will not work !!!)
!
            CALL EDOG(PLON0,PLAT0,PLON1,PLAT1,PLON2,PLAT2,
     &                KDGL,KDLON,KDGUX,KDLUX,KSMAX,KMSMAX,KFLEVG)
!
!  GSA set 1 : header and (fact) coefficients
!
            WRITE(NULOUT,*) ' reading GSA set 1'
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF(ITYPMAT/=4) CALL ABOR1('Not horiz balance in GSA set 1')
            IF(IDIM2/=ISPEC2) CALL ABOR1('Bad resolution in GSA set 1')
            READ(NULTMP)
            READ(NULTMP) (ZBFACT(JJ),JJ=1,ISPEC2),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
!
!  GSA set 2 : SDIV matrices
!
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
     &                     ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO
!
!  GSA set 3 : STPS/Pb matrices
!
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
     &                     ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO
!
!  GSA set 4 : STPS/divu matrices
!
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
!
!  GSA set 5 : SHUM/Pb matrices
!
            WRITE(NULOUT,*) ' reading GSA set 5 '
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF((IPAR1/=16).OR.(IPAR2/=15))
     &              CALL ABOR1('Not Pb->qb operator in GSA set 5')
            DO JN=0,ITRUNC
              READ(NULTMP)
              READ(NULTMP) ((ZSHUM(JJ,JK,JN)
     &                      ,JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO
!
!  GSA set 6 : SHUM/divu matrices
!            WRITE(NULOUT,*) ' reading GSA set 6 '
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF((IPAR1/=16).OR.(IPAR2/=12))
     &              CALL ABOR1('Not divu->qb operator in GSA set 6')
            DO JN=0,ITRUNC
              READ(NULTMP)
              READ(NULTMP) ((ZSHUM(JJ,JK+IFLEV,JN)
     &                      ,JK=1,IFLEV),JJ=1,IFLEV),ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO
!
!  GSA set 7 : SHUM/Tpsu matrices
!
            WRITE(NULOUT,*) ' reading GSA set 7 '
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF((IPAR1/=16).OR.(IPAR2/=14))
     &              CALL ABOR1('Not Tpsu->qb operator in GSA set 7')
            DO JN=0,ITRUNC
              READ(NULTMP)
              READ(NULTMP) ((ZSHUM(JJ,JK+2*IFLEV,JN)
     &                      ,JK=1,IFLEV+1),JJ=1,IFLEV),ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            ENDDO
            CLOSE(NULTMP)
          ENDIF
        ENDIF

!                 2.3 Distribute to other processors

        IF (NPROC>1) THEN
          CALL ECOMMJBBAL(IFLEV,ITRUNC,ISPEC2,
     &                   ZBFACT,ZSDIV,ZSTPS,ZSHUM)
        ENDIF

!                 2.4 Convert into model geometry

        IF (IFLEV/=NFLEVG) 
     &         CALL ABOR1(' Vertical balance interpol not implemented')
        IF (NSMAX>ITRUNC) CALL ABOR1(' Stat balance is only up to T106')
        IF (NSMAX<ITRUNC) WRITE(NULOUT,*) 'Truncating balance'
        SDIV(:,:,:)=ZSDIV(:,:,0:NSMAX)
        STPS(:,:,:)=ZSTPS(:,:,0:NSMAX)
        SHUM(:,:,:)=ZSHUM(:,:,0:NSMAX)

        BFACT(:)=ZBFACT(:)

!!        INSM=1
!!        DO JM=0,ITRUNC
!!          IASM0(JM)=INSM
!!          INSM=INSM+(ITRUNC+1-JM)*2
!!        ENDDO
!!        DO JMLOC=1,NUMP
!!          JM=MYMS(JMLOC)
!!          DO IRI=0,MIN(1,JM)
!!            DO IM=JM,NSMAX
!!              INM=NASM0(JM)+(IM-JM)*2+IRI
!!              ININM=IASM0(JM)+(IM-JM)*2+IRI
!!              BFACT1(INM)=ZBFACT1(ININM)
!!              BFACT2(INM)=ZBFACT2(ININM)
!!            ENDDO
!!          ENDDO
!!        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE SUEJBBAL
