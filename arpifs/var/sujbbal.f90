      SUBROUTINE SUJBBAL(CDJBTYPE,KPRT)


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG   ,NSMAX    ,NCMAX    ,
     &            NUMP     ,LSPO3
      USE YOMCT0   , ONLY : NPROC    ,LMESSP   
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMJG    , ONLY : LINBAL   ,LGSA     ,NFGMASS  ,NFGGRAV  ,
     &            NGEOBAL  ,NBIGEPS  ,NSMAEPS  ,SMAEPSM  ,SMAEPSW  ,
     &            BIGEPSM  ,BIGEPSW  ,EPSBALM  ,EPSBALW  ,STPS     ,
     &            SDIV     ,SO3      ,BFACT1   ,BFACT2
      USE YOMLUN   , ONLY : NULOUT   ,NULTMP
      USE YOMGEM   , ONLY : RSTRET
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMMP    , ONLY : MYPROC
      USE YOMTAG   , ONLY : MTAGFCE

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
!     97-09-25 E.Holm     : include ozone
!     98-01-15 M.Hamrud : changed some reading for efficiency
!     97-11-13 J-N Thepaut IFLEV initialization
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Temporary data arrays
      INTEGER,ALLOCATABLE :: IASM0(:)
      REAL,ALLOCATABLE :: ZSTPS(:,:,:),ZSDIV(:,:,:),ZSO3(:,:,:)
      REAL,ALLOCATABLE :: ZBFACT1(:),ZBFACT2(:)
      REAL ZWK1(NFLEVG,NFLEVG),ZWK2(NFLEVG,NFLEVG+1)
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
        WRITE(NULOUT,*) ' For more information look at COSTRAJG code.'
      ENDIF
!-----------------------------------------------------------------------

!         3. Setup of the statistical balance operator (John Derber)

      IOMASTER=1
      IF(CDJBTYPE=='STABAL96')THEN
        WRITE(NULOUT,*) '3. Read data for statistical balance operator'
!
!              3.1 Determine resolution of file data
!
        IF ((.NOT.LMESSP).OR.(MYPROC==IOMASTER)) THEN
          OPEN(NULTMP,FILE='stabal96.bal',FORM='unformatted')
          READ(NULTMP) CLID
          WRITE(NULOUT,*) 'GSA ID=',CLID
          IF (CDJBTYPE/=CLID) CALL ABOR1('Bad Jb ID in GSA bal file')
          READ(NULTMP) CLCOM
          WRITE(NULOUT,*) ' Description : ',CLCOM
          READ(NULTMP) IORIG,IDATE,ITIME,INBSET
          WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME
!         GSA set 1 header : horizontal balance definition
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ICOR1,ICOR2
          READ(NULTMP)
          READ(NULTMP)
          ISPECF=IDIM2                     ! number of horiz bal coeffs
          IF (INBMAT/=2) CALL ABOR1('Bad matrix count in GSA set 1')
          IF (ITYPMAT/=4) CALL ABOR1('Not horiz balance in GSA set 1')
!          Skip GSA set 1
          READ(NULTMP)
          READ(NULTMP)
          READ(NULTMP)
          READ(NULTMP)
!         GSA set 2 header : vertical level definition
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ICOR1,ICOR2
          READ(NULTMP)
          READ(NULTMP)
          IF (ITYPMAT/=5) CALL ABOR1('Not vert balance in GSA set 2')
          IF (IDIM1/=IDIM2) CALL ABOR1('Not square balance matrices')
          IF (IDIM1/=NFLEVG) 
     &       CALL ABOR1('Cannot interpolate balance operators.')
          INMAXF=INBMAT-1                 ! matrices go from n=0 to itruncf
          WRITE(NULOUT,*) ' Found on GSA file : nspec2=',ISPECF,
     &             ' nsmax=',INMAXF
          IF ( ISPECF/=((INMAXF+1)*(INMAXF+2)) )
     &       CALL ABOR1('Inconsistent dimensions in GSA balance file.')
          REWIND(NULTMP)
        ENDIF
!                          Broadcast dimensions if necessary
        IF (LMESSP.AND.(NPROC>1))
     &    CALL BROADCINT(INMAXF,1,IOMASTER,MTAGFCE+202)
        ISPECF=(INMAXF+1)*(INMAXF+2)
!
!         3.2 Allocate input arrays
!
        ALLOCATE(IASM0(0:INMAXF))
        ALLOCATE(ZSDIV(NFLEVG,NFLEVG,0:INMAXF),
     &           ZSO3 (NFLEVG,NFLEVG,0:INMAXF),
     &           ZSTPS(NFLEVG+1,2*NFLEVG,0:INMAXF),
     &           ZBFACT1(ISPECF),ZBFACT2(ISPECF)  )
        WRITE(NULOUT,9990) 'IASM0   ',SIZE(IASM0)
        WRITE(NULOUT,9990) 'ZSTPS   ',SIZE(ZSTPS),SHAPE(ZSTPS)
        WRITE(NULOUT,9990) 'ZSDIV   ',SIZE(ZSDIV),SHAPE(ZSDIV)
        WRITE(NULOUT,9990) 'ZSO3    ',SIZE(ZSO3) ,SHAPE(ZSO3)
        WRITE(NULOUT,9990) 'ZBFACT1 ',SIZE(ZBFACT1),SHAPE(ZBFACT1)
        WRITE(NULOUT,9990) 'ZBFACT2 ',SIZE(ZBFACT2),SHAPE(ZBFACT2)
 9990   FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!           3.3 Read balance operators from GSA file

        IF ((.NOT.LMESSP).OR.(MYPROC==IOMASTER)) THEN

!             GSA file header
          READ(NULTMP) CLID
          READ(NULTMP) CLCOM
          READ(NULTMP) IORIG,IDATE,ITIME,INBSET

!             GSA set 1 : header and (fact1,fact2) coefficients
          WRITE(NULOUT,*) ' reading GSA set 1'
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          READ(NULTMP)
          READ(NULTMP)
          IF (ITYPMAT/=4) CALL ABOR1('Not horiz balance in GSA set 1')
          IF (IDIM2/=ISPECF) CALL ABOR1('Bad resolution in GSA set 1')
          READ(NULTMP)
          READ(NULTMP) (ZBFACT1(JJ),JJ=1,ISPECF),ICHKWD
          IF (ICHKWD/=3141592) CALL ABOR1('Bad GSA control word')
          READ(NULTMP)
          READ(NULTMP) (ZBFACT2(JJ),JJ=1,ISPECF),ICHKWD
          IF (ICHKWD/=3141592) CALL ABOR1('Bad GSA control word')

!             GSA set 2 : SDIV matrices
          WRITE(NULOUT,*) ' reading GSA set 2'
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          READ(NULTMP)
          READ(NULTMP)
          IF(ITYPMAT/=5) CALL ABOR1('Not vert balance in GSA set 2')
          IF((IDIM1/=NFLEVG).OR.(IDIM2/=NFLEVG)) 
     &              CALL ABOR1('Bad vertical resolution in GSA set 2')
          IF((IPAR1/=11).OR.(IPAR2/=15))
     &              CALL ABOR1('Not Pb->divb operator in GSA set 2')
          DO JN=0,INMAXF
            READ(NULTMP)
!            READ(NULTMP) ((ZSDIV(JJ,JK,JN),JK=1,NFLEVG),JJ=1,NFLEVG),
!     &         ICHKWD
            READ(NULTMP) ZWK1(:,:),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            DO JK=1,NFLEVG
              DO JJ=1,NFLEVG
                ZSDIV(JJ,JK,JN)=ZWK1(JK,JJ)
              ENDDO
            ENDDO
          ENDDO

!             GSA set 3 : STPS/T matrices
          WRITE(NULOUT,*) ' reading GSA set 3'
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          READ(NULTMP)
          READ(NULTMP)
          IF((IPAR1/=13).OR.(IPAR2/=15))
     &            CALL ABOR1('Not Pb->Tpsb operator in GSA set 3')
          DO JN=0,INMAXF
            READ(NULTMP)
!            READ(NULTMP) ((ZSTPS(JJ,JK,JN),JK=1,NFLEVG),JJ=1,NFLEVG+1),
!     &       ICHKWD
            READ(NULTMP) ZWK2(:,:),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            DO JK=1,NFLEVG
              DO JJ=1,NFLEVG+1
                ZSTPS(JJ,JK,JN)=ZWK2(JK,JJ)
              ENDDO
            ENDDO
          ENDDO
 
!             GSA set 4 : STPS/div matrices
          WRITE(NULOUT,*) ' reading GSA set 4'
          READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
          READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
          READ(NULTMP)
          READ(NULTMP)
          IF((IPAR1/=13).OR.(IPAR2/=12))
     &            CALL ABOR1('Not divu->Tpsb operator in GSA set 4')
          DO JN=0,INMAXF
            READ(NULTMP)
!            READ(NULTMP) ((ZSTPS(JJ,NFLEVG+JK,JN)
!     &                    ,JK=1,NFLEVG),JJ=1,NFLEVG+1),ICHKWD
            READ(NULTMP) ZWK2(:,:),ICHKWD
            IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
            DO JK=1,NFLEVG
              DO JJ=1,NFLEVG+1
                ZSTPS(JJ,NFLEVG+JK,JN)=ZWK2(JK,JJ)
              ENDDO
            ENDDO
          ENDDO

!             GSA set 5 : SO3 matrices
          IF(LSPO3)THEN
            WRITE(NULOUT,*) ' reading GSA set 5'
            READ(NULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
            READ(NULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
            READ(NULTMP)
            READ(NULTMP)
            IF(ITYPMAT/=5) CALL ABOR1('Not vert balance in GSA set 5')
            IF((IDIM1/=NFLEVG).OR.(IDIM2/=NFLEVG))
     &              CALL ABOR1('Bad vertical resolution in GSA set 5')
            IF((IPAR1/=17).OR.(IPAR2/=15))
     &                 CALL ABOR1('Not Pb->O3b operator in GSA set 5')
            DO JN=0,INMAXF
              READ(NULTMP)
!              READ(NULTMP) ((ZSO3(JJ,JK,JN),JK=1,NFLEVG),JJ=1,NFLEVG),
!     &           ICHKWD
              READ(NULTMP) ZWK1(:,:),ICHKWD
              IF(ICHKWD.NE.3141592) CALL ABOR1('Bad GSA control word')
              DO JK=1,NFLEVG
                DO JJ=1,NFLEVG
                  ZSO3(JJ,JK,JN)=ZWK1(JK,JJ)
                ENDDO
              ENDDO
            ENDDO
          ENDIF

          CLOSE(NULTMP)
        ENDIF

!                 3.3 Distribute to other processors

        IF (LMESSP.AND.(NPROC>1)) CALL COMMJBBAL(NFLEVG,INMAXF,ISPECF,
     &                                ZBFACT1,ZBFACT2,ZSDIV,ZSTPS,ZSO3)

!                 3.4 Convert to model truncation

        IF (NSMAX>INMAXF) CALL ABOR1(' Stat balance is only up to T106')
        IF (NSMAX<INMAXF) WRITE(NULOUT,*) 'Truncating balance'
        SDIV(:,:,:)=ZSDIV(:,:,0:NSMAX)
        STPS(:,:,:)=ZSTPS(:,:,0:NSMAX)
        IF(LSPO3) SO3 (:,:,:)=ZSO3 (:,:,0:NSMAX)
        INSM=1
        DO JM=0,INMAXF
          IASM0(JM)=INSM
          INSM=INSM+(INMAXF+1-JM)*2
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
