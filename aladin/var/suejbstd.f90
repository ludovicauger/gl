      SUBROUTINE SUEJBSTD(CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVU,PCOVD,PCOVQ,
     &                   KLEV,KNUMB)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
      USE YOMJG    , ONLY : NFCEMVO  ,NFCEMU   ,NFCEMZ   ,NFCEMQ   ,
     &            NFCEMT   ,NFCEMTU  ,NFCEMD   ,REDNMC   ,FCEMN    ,
     &            FCEMNP   ,FCEMNPU
      USE YEMLAP   , ONLY : NCPLM    ,NPME     ,RLEPDIN  ,RLEPINN
      USE YOMGEM   , ONLY : VP00
      USE YOMDYN   , ONLY : NLOSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : ROMEGA
      USE YEMGEO   , ONLY : ERPK

#ifdef DOC
!**** *SUEJBSTD* - Prepare gdpt standard errors for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBSTD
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

!     Author : Andras Horanyi *CNRM/GMAP/EXT*  (based on SUJBSTD of ARPEGE)
!     --------

!     Modifications :
!     ---------------
!     97-11-20 ORIGINAL
!     98-04-21 : M. Siroka : new Jb implementation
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
      INTEGER INUMKSTAR (0:NSMAX)
!     -----------------------------------------------------------------
!
#include "fkstar.h"
!
!        0. Preliminary checks

      WRITE(NULOUT,*) 'SUEJBSTD: Jb std errors, config=',CDJBTYPE
      IF ((CDJBTYPE=='NONSEP93').OR.(CDJBTYPE=='STABAL96')) THEN
        IF((KLEV.NE.NFLEVG).OR.(KNUMB-1.NE.NSMAX))
     &      CALL ABOR1('BAD INTERFACE TO SUEJBSTD')
      ELSE
        CALL ABOR1('SUEJBSTD: Unknown Jb std errors config')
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
!
        DO JK=0,NSMAX
          INUMKSTAR(JK)=0.
        ENDDO
!
        DO JM=0,NMSMAX
          DO JN=0,NCPLM(JM)-1
            IK=FKSTAR(JN,JM,NSMAX,NMSMAX)
            INUMKSTAR(IK)=INUMKSTAR(IK)+1
          ENDDO
        ENDDO
!
!
        DO J1=1,NFLEVG
          ZVARP(J1) = SUM(INUMKSTAR(:)*PCOVP(J1,J1,:))
          ZVARD(J1) = SUM(INUMKSTAR(:)*PCOVD(J1,J1,:))
          ZVARQ(J1) = SUM(INUMKSTAR(:)*PCOVQ(J1,J1,:))
          ZVART(J1) = SUM(INUMKSTAR(:)*PCOVTPS(J1,J1,:))
        ENDDO
        ZVARSP=SUM(INUMKSTAR(:)*PCOVTPS(NFLEVG+1,NFLEVG+1,:))

!         1.2 Length-scales = sqrt(-2 f(0)/f''(0) )
!             Laplacian of mass is used as vorticity

        DO JJ=1,NFLEVG
        ZLENP(JJ)=0.
        ZLENVO(JJ)=0.
          DO JN=0,NSMAX
            ZLENP(JJ)=ZLENP(JJ)+(-RLEPDIN(NPME(1)+JN)*PCOVP(JJ,JJ,JN))
     &                                     /ZVARP(JJ)
            ZLENP(JJ)=SQRT(2./ZLENP(JJ))
            ZLENVO(JJ)=ZLENVO(JJ)+((RLEPDIN(NPME(1)+JN)**2)*
     &                   PCOVP(JJ,JJ,JN))/ZVARP(JJ)
            ZLENVO(JJ)=SQRT(2./ZLENVO(JJ))
          ENDDO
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
        RCCOR=2.0*ROMEGA*ERPK
        ZS=0.1
!!
!!      IN ALADIN WE ASSUME THAT THE ERROR IN PHI IS 10 PERCENT
!!      LESS THAN IN ARPEGE
!!      (AND THE EXACT CORIOLIS IS TAKEN INTO ACCOUNT)
!!
        WRITE(NULOUT,*) 'Wind stdev : 0.0001 is an approximation for f'
        DO JJ=1,NFLEVG
          FCEMN(JJ,NFCEMVO)=REDNMC*SQRT(ZVARP(JJ))/(ZLENVO(JJ)*RCCOR)
     &                      *ZS
          FCEMN(JJ,NFCEMU )=REDNMC*SQRT(ZVARP(JJ))/(ZLENP(JJ)*RCCOR)
     &                      *ZS
          FCEMN(JJ,NFCEMZ )=REDNMC*SQRT(ZVARP(JJ))*ZS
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
        
!ms
!  we do not need to sum up through INUMKSTAR because in statfiles we have
!  covariances for whole subellipse
!ms
        
        DO J1=1,NFLEVG
           ZVARVO(J1)=0.
           ZVARD (J1)=0.
           ZVARTU(J1)=0.
           ZVARQ (J1)=0.
           ZVARU (J1)=0.
           ZVARP (J1)=0.
          DO JN=0,NSMAX
!!            ZVARVO(J1)= ZVARVO(J1)+(INUMKSTAR(JN)*PCOVP(J1,J1,JN))
            ZVARVO(J1)= ZVARVO(J1)+PCOVP(J1,J1,JN)
!!            ZVARD(J1) = ZVARD (J1)+(INUMKSTAR(JN)*PCOVD(J1,J1,JN))
            ZVARD(J1) = ZVARD (J1)+PCOVD(J1,J1,JN)
!!            ZVARTU(J1)= ZVARTU(J1)+(INUMKSTAR(JN)*PCOVTPS(J1,J1,JN))
            ZVARTU(J1)= ZVARTU(J1)+PCOVTPS(J1,J1,JN)
!!            ZVARQ(J1) = ZVARQ (J1)+(INUMKSTAR(JN)*PCOVQ(J1,J1,JN))
            ZVARQ(J1) = ZVARQ (J1)+PCOVQ(J1,J1,JN)
!!            ZVARU(J1) = ZVARU (J1)+(-0.5*RLEPINN(NPME(1)+JN)*
!!     &                   INUMKSTAR(JN)*PCOVP(J1,J1,JN))
            ZVARU(J1) = ZVARU (J1)+(-0.5*RLEPINN(NPME(1)+JN)*
     &                  PCOVP(J1,J1,JN))
!!            ZVARP(J1) = ZVARP (J1)+(RLEPINN(NPME(1)+JN)**2)*
!!     &                   INUMKSTAR(JN)*PCOVP(J1,J1,JN)
            ZVARP(J1) = ZVARP (J1)+(RLEPINN(NPME(1)+JN)**2)*
     &                  PCOVP(J1,J1,JN)
!           Here ZVARP is streamfunction, not mass !
          ENDDO
        ENDDO
!!        ZVARSPU=SUM(INUMKSTAR(:)*PCOVTPS(NFLEVG+1,NFLEVG+1,:))
        ZVARSPU=SUM(PCOVTPS(NFLEVG+1,NFLEVG+1,:))

        WRITE(NULOUT,*) ' WARNING - Total Tps profiles ',
     &     ' are not implemented yet - approx by scaled unbal profile'
        ZVART(:)=ZVARTU(:)*4.
        ZVARSP=ZVARSPU*4.

!         2.2 Length-scale = sqrt(-2 f(0)/f''(0) )
!             Streamfunction is the inverse laplacian of vorticity
!             and its length scale is close to that of mass

! I had some strange Pb/abort here... and this is just diagnostics...

!ms        DO JJ=1,NFLEVG
!ms          ZLENP(JJ)=0.
!ms          DO JN=0,NSMAX
!ms!!            ZLENP(JJ)=ZLENP(JJ)+( -RLEPINN(NPME(1)+JN)*INUMKSTAR(JN)*
!ms            ZLENP(JJ)=ZLENP(JJ)+( -RLEPINN(NPME(1)+JN)*
!ms     &          PCOVP(JJ,JJ,JN) )/ZVARP(JJ)
!ms            ZLENP(JJ)=SQRT(2./ZLENP(JJ))
!ms          ENDDO
!ms        ENDDO
!ms        IF (KPRT>=1) THEN
!ms          WRITE(NULOUT,*) ' Balanced Mass Length-Scale: '
!ms          WRITE(NULOUT,'(7(1X,F10.1))') (ZLENP(JJ),JJ=1,NFLEVG)
!ms        ENDIF

!         2.2 Load vertical profile arrays:
!             0.0001 is an approximation for f (!)
!             REDNMC is an empirical reduction to get the NMC-method
!             variances to agree with typical 6-hour forecast errors.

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
          FCEMN(JJ,NFCEMQ )=REDNMC*SQRT(ZVARQ(JJ))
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
      END SUBROUTINE SUEJBSTD
