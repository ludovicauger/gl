      SUBROUTINE SUJBSTD(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,
     &                   PCOVO3,KLEV,KNUMB)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,LSPO3
      USE YOMCT0   , ONLY : LMESSP   ,NPROC
      USE YOMJG    , ONLY : NFCEMVO  ,NFCEMU   ,NFCEMZ   ,NFCEMQ   ,
     &            NFCEMT   ,NFCEMTU  ,NFCEMD   ,NFCEMO3  ,REDNMC   ,
     &            FCEMN    ,FCEMNP   ,FCEMNPU
      USE YOMLAP   , ONLY : RLAPDI   ,RLAPIN
      USE YOMGEM   , ONLY : VP00     ,VAH      ,VBH
      USE YOMDYN   , ONLY : NLOSP
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *SUJBSTD* - Prepare gdpt standard errors for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUJBSTD
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : KPRT = print level
!                          In : PCOVx   = covariances for parameter x
!                               (only used by CDJBTYPE=NONSEP93)

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------
!         Compute total variance vertical profiles (sometimes using
!          an f-plane balance assumption).
!         Empirically reduce NMC-method variances to agree with 6-h
!          forecast std devs.
!         Compute length-scales as a parameter in the correlation model:
!          f(r)=A.exp(-r^2/(2a^2)) --> a=\sqrt{ \frac{-2 f(0)}{f''(0)} }
!          There is a 2 because we are in 2-D.

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     96-02-07 F.Bouttier : write original
!     96-07-18 F.Bouttier : Implement STABAL96 tricks
!     96-08-01 M.Fisher   : calculate background errors for vorticity
!     96-11-06 M.Fisher   : Added variance profiles for total Tps and z
!     97-04-24 F.Bouttier : Support changing NFLEVG
!     97-10-27 F.Bouttier : Bugfix rlapin bounds and adjust mass fudge factor
!     97-09-25 E.Holm     : Included ozone
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL, INTENT(IN) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     &    PCOVP (KLEV,KLEV,0:KNUMB-1), PCOVU(KLEV,KLEV,0:KNUMB-1),
     &    PCOVD (KLEV,KLEV,0:KNUMB-1), PCOVQ(KLEV,KLEV,0:KNUMB-1),
     &    PCOVO3(KLEV,KLEV,0:KNUMB-1)
!        Local
      REAL ZVARP(NFLEVG),ZVARD(NFLEVG),ZVARQ(NFLEVG),ZVARO3(NFLEVG),
     &     ZVART(NFLEVG),ZVARTU(NFLEVG),ZVARSP,ZVARSPU
      REAL ZVARVO(NFLEVG),ZVARU(NFLEVG)
      REAL ZLENP(NFLEVG),ZLENVO(NFLEVG)
      REAL ZPRESF(NFLEVG+1),ZPRESH(0:NFLEVG+1)
      REAL ZFUDGE
      INTEGER, PARAMETER :: JPKZ = KIND(ZFUDGE)
!     -----------------------------------------------------------------

!        0. Preliminary checks

      WRITE(NULOUT,*) 'SUJBSTD: Jb std errors, config=',CDJBTYPE
      IF ((CDJBTYPE=='NONSEP93').OR.(CDJBTYPE=='STABAL96').OR.
     &    (CDJBTYPE=='TOTENRGY') ) THEN
        IF((KLEV.NE.NFLEVG).OR.(KNUMB-1.NE.NSMAX))
     &      CALL ABOR1('BAD INTERFACE TO SUJBCOR')
      ELSE
        CALL ABOR1('SUJBCOR: Unknown Jb std errors config')
      ENDIF
!     Dummy use of PCOVU to avoid compiler complaints
!     (in NONSEP it is equal to PCOVP, in STABAL it is not used at all)
      ZDUMMY=PCOVU(1,1,1)
!-----------------------------------------------------------------------

!        1. Standard errors, NONSEP93-style

      IF ((CDJBTYPE=='NONSEP93')) THEN
        WRITE(NULOUT,*) '1.Setup vertical profiles from covariances'
        WRITE(NULOUT,*) '  using f-plane balance with mass'

!         1.1 Total variances

        DO J1=1,NFLEVG
          ZVARP(J1) = SUM(PCOVP(J1,J1,:))
          ZVARD(J1) = SUM(PCOVD(J1,J1,:))
          ZVARQ(J1) = SUM(PCOVQ(J1,J1,:))
          ZVART(J1) = SUM(PCOVTPS(J1,J1,:))
        ENDDO
        ZVARSP=SUM(PCOVTPS(NFLEVG+1,NFLEVG+1,:))

!         1.2 Length-scales = sqrt(-2 f(0)/f''(0) )
!             Laplacian of mass is used as vorticity

        DO JJ=1,NFLEVG
          ZLENP(JJ)=SUM( -RLAPDI(0:NSMAX)*PCOVP(JJ,JJ,0:NSMAX) )
     &                                   /ZVARP(JJ)
          ZLENP(JJ)=SQRT(2./ZLENP(JJ))
          ZLENVO(JJ)=SUM( (RLAPDI(0:NSMAX)**2)*PCOVP(JJ,JJ,0:NSMAX))
     &                                         /ZVARP(JJ)
          ZLENVO(JJ)=SQRT(2./ZLENVO(JJ))
        ENDDO
        IF (KPRT>=1) THEN
          WRITE(NULOUT,*) ' Mass Length-Scale: '
          WRITE(NULOUT,'(7(1X,F10.1))') (ZLENP(JJ),JJ=1,NFLEVG)
          WRITE(NULOUT,*) ' Balanced Vort Length-Scale: '
          WRITE(NULOUT,'(7(1X,E10.3))') (ZLENVO(JJ),JJ=1,NFLEVG)
        ENDIF

!         1.3 Load vertical profile arrays:
!             REDNMC is an empirical reduction of NMC stdevs

        NFCEMVO=1
        NFCEMD =HUGE(1)
        NFCEMU =2
        NFCEMZ =3
        NFCEMQ =4
        NFCEMT =5
        WRITE(NULOUT,*) 'Wind stdev : 0.0001 is an approximation for f'
        DO JJ=1,NFLEVG
          FCEMN(JJ,NFCEMVO)=REDNMC*SQRT(ZVARP(JJ))/(ZLENVO(JJ)*.0001)
          FCEMN(JJ,NFCEMU )=REDNMC*SQRT(ZVARP(JJ))/(ZLENP(JJ)*.0001)
          FCEMN(JJ,NFCEMZ )=REDNMC*SQRT(ZVARP(JJ))
          FCEMN(JJ,NFCEMQ )=REDNMC*SQRT(ZVARQ(JJ))
          FCEMN(JJ,NFCEMT )=REDNMC*SQRT(ZVART(JJ))
        ENDDO
        FCEMNP = REDNMC*SQRT(ZVARSP)
        IF (NLOSP.EQ.1) FCEMNP=FCEMNP*VP00

!          1.4 Diagnostics

        IF(KPRT>=1)THEN
          WRITE(NULOUT,*) 'Reducing NMC stdev by factor ',REDNMC
          WRITE(NULOUT,*) 'Jb preliminary vertical stdev profiles:'
          IF (NLOSP==0) WRITE(NULOUT,*) ' ps : ',FCEMNP*VP00
          IF (NLOSP==1) WRITE(NULOUT,*) ' ps : ',FCEMNP
          WRITE(NULOUT,*) '      Vor        Wind    ',
     &      '    Mass         Q           T'
          DO JJ=1,NFLEVG
            WRITE(NULOUT,'(I3,5(1X,G11.4))') JJ,FCEMN(JJ,NFCEMVO),
     &        FCEMN(JJ,NFCEMU),FCEMN(JJ,NFCEMZ),FCEMN(JJ,NFCEMQ),
     &        FCEMN(JJ,NFCEMT)
          ENDDO
        ENDIF

      ENDIF
!-----------------------------------------------------------------------

!        2. Standard errors, STABAL96-style (John Derber's balance)


      IF ((CDJBTYPE=='STABAL96').OR.(CDJBTYPE=='TOTENRGY')) THEN
        WRITE(NULOUT,*) ' Setup vertical profiles from covariances'

!         2.1 Total variances implied by the 24/48 NMC method

!        Note that total T,ps,P and D are NOT Jb variables.
!        However, total D can be safely identified with  D.
        DO J1=1,NFLEVG
          ZVARVO(J1) = SUM(PCOVP(J1,J1,:))
          ZVARD(J1)  = SUM(PCOVD(J1,J1,:))
          ZVARTU(J1) = SUM(PCOVTPS(J1,J1,:))
          ZVARQ(J1)  = SUM(PCOVQ(J1,J1,:))
        ENDDO
        IF(LSPO3)THEN
          DO J1=1,NFLEVG
            ZVARO3(J1) = SUM(PCOVO3(J1,J1,:))
          ENDDO
        ENDIF
        ZVARSPU=SUM(PCOVTPS(NFLEVG+1,NFLEVG+1,:))

!         2.2 Estimate variances for missing fields

!        The following massaging of the sigma-b profiles has no impact
!       on the Jb term, but it will affect the threshold for screening
!       and VarQC in the next analysis cycle. Weaknesses in the currently
!       assumed sigma-b's are compensated by the tuning of rejection
!       thresholds.  In the longer term, genuine 6-h sigma-b profiles shall 
!       be read from separate files, produced with the help of 
!       Hollingsworth/Lonnberg diagnostics. In the meantime, do not change
!       these values without retuning the screening/QC thresholds
!       accordingly. /FB

        WRITE(NULOUT,*) ' Total (T,ps) profile is given by',
     &                  ' scaling (T,ps)u'
        ZVART(:)=ZVARTU(:)*4.
        ZVARSP=ZVARSPU*4.

        WRITE(NULOUT,*) ' Wind profile is given by ',
     &                  ' inverse Laplacian of vorticity'
!       The factor 0.5 is necessary in 2-D.
        DO J1=1,NFLEVG
          ZVARU(J1)  = SUM(-0.5*RLAPIN(0:NSMAX)*PCOVP(J1,J1,0:NSMAX))
        ENDDO

        WRITE(NULOUT,*) ' Total mass profile is given by ',
     &                  ' scaled streamfunction above 950hPa'
!       Find lowest level above 950hPa in std atm (alt 630m)
        ZPRESH(NFLEVG)=VP00
        CALL GPPRE(1,1,1,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
        ILV950=-HUGE(ILV950)
        DO JLEV=1,NFLEVG
          IF(ZPRESF(JLEV)<95000.) ILV950=JLEV
        ENDDO
        WRITE(NULOUT,*) '   profile is extrapolated below level ',ILV950
        DO J1=1,NFLEVG
          IL=MIN(J1,ILV950)
!         Do not try to understand this formula
          ZFUDGE=(1.6+REAL(IL,JPKZ)/REAL(NFLEVG,JPKZ)*(1.3-1.6))*0.00005
          ZVARP(J1)  = SUM( (RLAPIN(0:NSMAX)**2)*PCOVP(IL,IL,0:NSMAX) )
     &                 * (ZFUDGE**2)
        ENDDO

!         2.3 Load vertical profile arrays:
!             REDNMC is an empirical reduction to get the NMC-method
!             variances to agree with typical 6-hour forecast errors.
!             The f-plane approximation is ok for z except near the ground.

        NFCEMVO=1
        NFCEMD =2
        NFCEMU =3
        NFCEMZ =4
        NFCEMT =5
        NFCEMTU=6
        NFCEMQ =7
        NFCEMO3=8
        DO JJ=1,NFLEVG
          FCEMN(JJ,NFCEMVO)=REDNMC*SQRT(ZVARVO(JJ))
          FCEMN(JJ,NFCEMD )=REDNMC*SQRT(ZVARD(JJ))
          FCEMN(JJ,NFCEMU )=REDNMC*SQRT(ZVARU(JJ))
          FCEMN(JJ,NFCEMZ )=REDNMC*SQRT(ZVARP(JJ))
          FCEMN(JJ,NFCEMT )=REDNMC*SQRT(ZVART(JJ))
          FCEMN(JJ,NFCEMTU)=REDNMC*SQRT(ZVARTU(JJ))
          FCEMN(JJ,NFCEMQ )=REDNMC*SQRT(ZVARQ(JJ))
        ENDDO
        IF(LSPO3)THEN
          DO JJ=1,NFLEVG
            FCEMN(JJ,NFCEMO3)=REDNMC*SQRT(ZVARO3(JJ))
          ENDDO
        ENDIF
        FCEMNPU= REDNMC*SQRT(ZVARSPU)
        FCEMNP = REDNMC*SQRT(ZVARSP)
        IF (NLOSP==1) FCEMNPU = FCEMNPU*VP00
        IF (NLOSP==1) FCEMNP  = FCEMNP *VP00

        IF(KPRT>=1)THEN
          WRITE(NULOUT,*) ' Reducing NMC stdev by factor ',REDNMC
          WRITE(NULOUT,*) 'Jb preliminary vertical stdev profiles:'
          IF (NLOSP==0) WRITE(NULOUT,*) ' unbal ps : ',FCEMNPU*VP00
          IF (NLOSP==1) WRITE(NULOUT,*) ' unbal ps : ',FCEMNPU
          IF (NLOSP==0) WRITE(NULOUT,*) ' total ps : ',FCEMNP*VP00
          IF (NLOSP==1) WRITE(NULOUT,*) ' total ps : ',FCEMNP
          IF(LSPO3)THEN
            WRITE(NULOUT,*) '       Vor      unbal Div  '//
     &                         '    Wind        mass    '//
     &                         '     T       unbal T    '//
     &                         '     Q       unbal O3'
            DO JJ=1,NFLEVG
              WRITE(NULOUT,'(I3,8(1X,G11.4))') JJ,FCEMN(JJ,NFCEMVO),
     &          FCEMN(JJ,NFCEMD),FCEMN(JJ,NFCEMU) ,FCEMN(JJ,NFCEMZ),
     &          FCEMN(JJ,NFCEMT),FCEMN(JJ,NFCEMTU),FCEMN(JJ,NFCEMQ),
     &          FCEMN(JJ,NFCEMO3)
            ENDDO
          ELSE
            WRITE(NULOUT,*) '       Vor      unbal Div  '//
     &                         '    Wind        mass    '//
     &                         '     T       unbal T    '//
     &                         '     Q'
            DO JJ=1,NFLEVG
              WRITE(NULOUT,'(I3,8(1X,G11.4))') JJ,FCEMN(JJ,NFCEMVO),
     &          FCEMN(JJ,NFCEMD),FCEMN(JJ,NFCEMU) ,FCEMN(JJ,NFCEMZ),
     &          FCEMN(JJ,NFCEMT),FCEMN(JJ,NFCEMTU),FCEMN(JJ,NFCEMQ)
            ENDDO
          ENDIF
        ENDIF
      ENDIF

!-----------------------------------------------------------------------

!        9. Initialize gridpoint sigma-b's from external file


      WRITE(NULOUT,*) '2.Read sigma-b fields from GRIB gdpt file'
      CALL FLUSH(NULOUT)
      IF (LMESSP.AND.(NPROC>1)) THEN
        CALL MPE_BARRIER(IERR)
        IF (IERR/=0) CALL ABOR1(' SUJBSTD: ERROR IN MPE_BARRIER')
      ENDIF
      CALL SUECGES


      RETURN
      END SUBROUTINE SUJBSTD
