      SUBROUTINE SUJBSTD(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,
     &                   KLEV,KNUMB)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMJG    , ONLY : NFCEMVO  ,NFCEMU   ,NFCEMZ   ,NFCEMQ   ,
     &            NFCEMT   ,NFCEMTU  ,NFCEMD   ,REDNMC   ,FCEMN    ,
     &            FCEMNP   ,FCEMNPU
      USE YOMLAP   , ONLY : RLAPDI   ,RLAPIN
      USE YOMGEM   , ONLY : VP00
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
!     97-11-13 JN.Thepaut : Initialization of total variances up to NSMAX
!     97-11-15 F.Veerse   : array conformance bug correction
!     97-12-19 J.N Thepaut: NMC coefficient to 1 for humidity
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL, INTENT(IN) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1),
     &    PCOVP(KLEV,KLEV,0:KNUMB-1), PCOVU(KLEV,KLEV,0:KNUMB-1),
     &    PCOVD(KLEV,KLEV,0:KNUMB-1), PCOVQ(KLEV,KLEV,0:KNUMB-1)
!        Local
      REAL ZVARP(NFLEVG),ZVARD(NFLEVG),ZVARQ(NFLEVG),
     &     ZVART(NFLEVG),ZVARTU(NFLEVG),ZVARSP,ZVARSPU
      REAL ZVARVO(NFLEVG),ZVARU(NFLEVG)
      REAL ZLENP(NFLEVG),ZLENVO(NFLEVG)
!     -----------------------------------------------------------------

!        0. Preliminary checks

      WRITE(NULOUT,*) 'SUJBSTD: Jb std errors, config=',CDJBTYPE
      IF ((CDJBTYPE=='NONSEP93').OR.(CDJBTYPE=='STABAL96')) THEN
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


      IF ((CDJBTYPE=='STABAL96')) THEN
        WRITE(NULOUT,*) '1.Setup vertical profiles from covariances'
        WRITE(NULOUT,*) '  using f-plane balance with vorticity'

!         2.1 Total variances

!        Note that total T,ps,P and D are NOT Jb variables.
!        However, total D can be safely identified to with  D.
!        Total mass is estimated from streamfunction with f-plane approximation.
        DO J1=1,NFLEVG
          ZVARVO(J1) = SUM(PCOVP(J1,J1,:))
          ZVARD(J1)  = SUM(PCOVD(J1,J1,:))
          ZVARTU(J1) = SUM(PCOVTPS(J1,J1,:))
          ZVARQ(J1)  = SUM(PCOVQ(J1,J1,:))
          ZVARU(J1)  = SUM(-0.5*RLAPIN(0:NSMAX)*PCOVP(J1,J1,0:NSMAX))
          ZVARP(J1)  = SUM((RLAPIN(0:NSMAX)**2)*PCOVP(J1,J1,0:NSMAX))
!         Here ZVARP is streamfunction, not mass !
        ENDDO
        ZVARSPU=SUM(PCOVTPS(NFLEVG+1,NFLEVG+1,:))

        WRITE(NULOUT,*) ' WARNING - Total Tps profiles ',
     &     ' are not implemented yet - approx by scaled unbal profile'
        ZVART(:)=ZVARTU(:)*4.
        ZVARSP=ZVARSPU*4.

!         2.2 Length-scale = sqrt(-2 f(0)/f''(0) )
!             Streamfunction is the inverse laplacian of vorticity
!             and its length scale is close to that of mass

        DO JJ=1,NFLEVG
          ZLENP(JJ)=SUM( -RLAPIN(0:NSMAX)*PCOVP(JJ,JJ,0:NSMAX) )
     &                                        /ZVARP(JJ)
          ZLENP(JJ)=SQRT(2./ZLENP(JJ))
        ENDDO
        IF (KPRT>=1) THEN
          WRITE(NULOUT,*) ' Balanced Mass Length-Scale: '
          WRITE(NULOUT,'(7(1X,F10.1))') (ZLENP(JJ),JJ=1,NFLEVG)
        ENDIF

!         2.2 Load vertical profile arrays:
!             0.0001 is an approximation for f (!)
!             REDNMC is an empirical reduction to get the NMC-method
!             variances to agree with typical 6-hour forecast errors.

        ZEDNMCQ=1.
        NFCEMVO=1
        NFCEMD =2
        NFCEMU =3
        NFCEMZ =4
        NFCEMT =5
        NFCEMTU=6
        NFCEMQ =7
        WRITE(NULOUT,*) 'Mass stdev : 0.00005 is an approximation for f'
        DO JJ=1,NFLEVG
          FCEMN(JJ,NFCEMVO)=REDNMC*SQRT(ZVARVO(JJ))
          FCEMN(JJ,NFCEMD )=REDNMC*SQRT(ZVARD(JJ))
          FCEMN(JJ,NFCEMU )=REDNMC*SQRT(ZVARU(JJ))
          FCEMN(JJ,NFCEMZ )=REDNMC*SQRT(MAX(ZVARP(JJ),ZVARP(NFLEVG-3)))
     &                            *0.00005
          FCEMN(JJ,NFCEMT )=REDNMC*SQRT(ZVART(JJ))
          FCEMN(JJ,NFCEMTU)=REDNMC*SQRT(ZVARTU(JJ))
          FCEMN(JJ,NFCEMQ )=ZEDNMCQ*SQRT(ZVARQ(JJ))
        ENDDO
        FCEMNPU= REDNMC*SQRT(ZVARSPU)
        FCEMNP = REDNMC*SQRT(ZVARSP)
        IF (NLOSP==1) FCEMNPU = FCEMNPU*VP00
        IF (NLOSP==1) FCEMNP  = FCEMNP *VP00

        IF(KPRT>=1)THEN
          WRITE(NULOUT,*) 'Reducing NMC stdev by factor ',REDNMC
          WRITE(NULOUT,*) 'Jb preliminary vertical stdev profiles:'
          IF (NLOSP==0) WRITE(NULOUT,*) ' unbal ps : ',FCEMNPU*VP00
          IF (NLOSP==1) WRITE(NULOUT,*) ' unbal ps : ',FCEMNPU
          IF (NLOSP==0) WRITE(NULOUT,*) ' total ps : ',FCEMNP*VP00
          IF (NLOSP==1) WRITE(NULOUT,*) ' total ps : ',FCEMNP
          WRITE(NULOUT,*) '       Vor      unbal Div  '//
     &                       '    Wind        mass    '//
     &                       '     T       unbal T         Q'
          DO JJ=1,NFLEVG
            WRITE(NULOUT,'(I3,7(1X,G11.4))') JJ,FCEMN(JJ,NFCEMVO),
     &        FCEMN(JJ,NFCEMD),FCEMN(JJ,NFCEMU) ,FCEMN(JJ,NFCEMZ),
     &        FCEMN(JJ,NFCEMT),FCEMN(JJ,NFCEMTU),FCEMN(JJ,NFCEMQ)
          ENDDO
        ENDIF
      ENDIF

!-----------------------------------------------------------------------

!        9. Initialize gridpoint sigma-b's from external file


      WRITE(NULOUT,*) '2.Read sigma-b fields from GRIB gdpt file'
      CALL SUECGES


      RETURN
      END SUBROUTINE SUJBSTD
