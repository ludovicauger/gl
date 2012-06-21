      SUBROUTINE RADAER ( KIDIA , KFDIA , KPROMA, KTDIA , KLEV
     &                  , PAPRS , PAPRSF, PT    , PTS
     &                  , PAESEA, PAELAN, PAEURB, PAEDES
     &                  , PAER                                  )

! ======================================================================

!**** *RADAER  - COMPUTES DISTRIBUTION OF AEROSOLS

!     PURPOSE.
!     --------

!     - USE THE ECMWF CLIMATOLOGICAL AEROSOLS DISTRIBUTION
!                   SEE TANRE ET AL., 1984
!     - AVOID THE USE OF RADACT WHICH DOES NOT WORK ON A
!                   NON-ROTATED, UNSTRETCHED GRID.

!     WARNING.
!     --------

!     RADAER HAS BEEN TESTED FOR ARPEGE-CLIMAT ONLY. IN PARTICULAR
!     ONE SHOULD BE CAREFUL WHEN USING IT WITH SPACE INTERPOLATION
!     OR MEMORY PARTITION (SEE RADINT).

!**   INTERFACE.
!     ----------

!     CALL *RADAER* FROM *APLPAR*

!        EXPLICIT ARGUMENTS :
!        --------------------

!        ==== INPUTS ===

! KIDIA  : LATITUDE INDEX OF 1-ST LATITUDE BAND IN VECTOR
! KFDIA  : LATITUDE INDEX OF LAST LATITUDE BAND IN VECTOR
! KPROMA : VECTOR LENGTH
! KTDIA  : INDEX OF TOP LEVEL FROM WHICH COMPUTATIONS ARE ACTIVE
! KLEV   : NUMBER OF LEVELS
! PAPRS  : (KPROMA,KLEV+1)      ; HALF LEVEL PRESSURE
! PAPRSF : (KPROMA,KLEV )       ; FULL LEVEL PRESSURE
! PT     : (KPROMA,KLEV)        ; FULL LEVEL TEMPERATURE
! PTS    : (KPROMA)             ; SURFACE TEMPERATURE
! PAEURB : (KPROMA)             ; URBAN AEROSOLS
! PAELAN : (KPROMA)             ; LAND AEROSOLS
! PAESEA : (KPROMA)             ; SEA AEROSOLS
! PAEDES : (KPROMA)             ; DESERT AEROSOLS

!        ==== OUTPUT ===

! PAER   : (KPROMA,KLEV,5)      ; OPTICAL THICKNESS OF THE AEROSOLS

!        IMPLICIT ARGUMENTS 
!        --------------------

!        NONE

!     METHOD.
!     -------

!     LAND, SEA, URBAN AND DESERT AEROSOLS DISTRIBUTIONS ARE RED
!     FROM A FILE CONTAINING VARIOUS CLIMATOLOGIES AND COMBINED
!     HERE WITH VERTICAL PROFILES TO GET THE 3D DISTRIBUTION.

!     EXTERNALS.
!     ----------

!     NONE

!     REFERENCE.
!     ----------

!     SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!     ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"
!     FOR RADACT
!     J.-J. MORCRETTE E.C.M.W.F.   91/03/15 ORIGINAL RADACT SUBROUTINE

!     AUTHOR.
!     -------

!     Ph. DANDIN      METEO-FRANCE 94/11/14 AEROSOLS OUT OF RADINT

!     MODIFICATIONS.
!     --------------

!     95/12 : Ph. DANDIN - USE OF KPROMA LONG VECTORS

!-----------------------------------------------------------------------

      USE YOEAERD  , ONLY : CVDAES   ,CVDAEL   ,CVDAEU   ,CVDAED   ,
     &            RCAEOPS  ,RCAEOPL  ,RCAEOPU  ,RCAEOPD  ,RCTRBGA  ,
     &            RCVOBGA  ,RCSTBGA  ,RCTRPT

      IMPLICIT LOGICAL (L)

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      REAL PAPRS(KPROMA,KLEV+1),PAPRSF(KPROMA,KLEV)
      REAL PT(KPROMA,KLEV),PTS(KPROMA)

      REAL PAESEA(KPROMA),PAELAN(KPROMA),PAEURB(KPROMA),PAEDES(KPROMA)

      REAL PAER(KPROMA,KLEV,5)
!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZTH(KPROMA,KLEV+1)

      REAL ZDPN  (KPROMA),ZDPO  (KPROMA)
      REAL ZAEQSN(KPROMA),ZAEQSO(KPROMA)
      REAL ZAEQLN(KPROMA),ZAEQLO(KPROMA)
      REAL ZAEQUN(KPROMA),ZAEQUO(KPROMA)
      REAL ZAEQDN(KPROMA),ZAEQDO(KPROMA)
      REAL ZAETRN(KPROMA),ZAETRO(KPROMA)

!     ------------------------------------------------------------------

!*         1.     AEROSOL PARAMETERS COMPUTATIONS
!                 -------------------------------

! Aerosols come from files containing the climatologies.



!*         2.      VERTICAL DISTRIBUTION
!*                 ---------------------


!*         2.1    HALF-LEVEL TEMPERATURE
!*          =     TEMPERATURES AT LAYERS' BOUNDARIES.

! Half-level temperature interpolation weighted by pressure 
! just as in RADINT (loop 1222) but shortened...



      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          ZTH(JL,JK)=(PT(JL,JK-1)*PAPRSF(JL,JK-1)
     &     *(PAPRSF(JL,JK)-PAPRS(JL,JK))
     &     +PT(JL,JK)*PAPRSF(JL,JK)*(PAPRS(JL,JK)-PAPRSF(JL,JK-1)))
     &     *(1./(PAPRS(JL,JK)*(PAPRSF(JL,JK)-PAPRSF(JL,JK-1))))
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZTH(JL,KLEV+1)=PTS(JL)
        ZTH(JL,1)=PT(JL,1)-PAPRSF(JL,1)*(PT(JL,1)-ZTH(JL,2))
     &   /(PAPRSF(JL,1)-PAPRS(JL,2))
      ENDDO

!*         2.2    VERTICAL DISTRIBUTIONS

      DO JL=KIDIA,KFDIA
        ZDPO(JL)=PAPRS (JL,1)
        ZAEQSO(JL)=RCAEOPS*PAESEA(JL)*CVDAES(1)
        ZAEQLO(JL)=RCAEOPL*PAELAN(JL)*CVDAEL(1)
        ZAEQUO(JL)=RCAEOPU*PAEURB(JL)*CVDAEU(1)
        ZAEQDO(JL)=RCAEOPD*PAEDES(JL)*CVDAED(1)
        ZAETRO(JL)=1.
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZGRTH= ZTH(JL,JK)/ZTH(JL,JK+1)
          ZDPN(JL)=PAPRS (JL,JK+1)

          ZAEQSN(JL)=RCAEOPS*PAESEA(JL)*CVDAES(JK+1)
          ZAEQLN(JL)=RCAEOPL*PAELAN(JL)*CVDAEL(JK+1)
          ZAEQUN(JL)=RCAEOPU*PAEURB(JL)*CVDAEU(JK+1)
          ZAEQDN(JL)=RCAEOPD*PAEDES(JL)*CVDAED(JK+1)
!     ZAETRN(JL)=ZAETRO(JL)*(MIN(1.,ZTH(JL,JK)/ZTH(JL,JK+1)))**RCTRPT
          ZAETRN(JL)=ZAETRO(JL)*(MIN(1.,     ZGRTH       ))**RCTRPT
          ZAETR=SQRT  (ZAETRN(JL)*ZAETRO(JL))
          ZDPNMO    =ZDPN(JL)-ZDPO(JL)
          PAER(JL,JK,1)=(1.-ZAETR)*(RCTRBGA*ZDPNMO
     &     + ZAEQLN(JL)-ZAEQLO(JL) + ZAEQDN(JL)-ZAEQDO(JL))
          PAER(JL,JK,2)=(1.-ZAETR)*(ZAEQSN(JL)-ZAEQSO(JL))
          PAER(JL,JK,3)=(1.-ZAETR)*(ZAEQUN(JL)-ZAEQUO(JL))
          PAER(JL,JK,4)= ZAETR * RCVOBGA*ZDPNMO
          PAER(JL,JK,5)= ZAETR * RCSTBGA*ZDPNMO
!           AADS(JL,JK)=MAX(RCAEADM, (RCAEADK(1)*PAER(JL,JK,1)
!          + RCAEADK(2)*PAER(JL,JK,2)+RCAEADK(3)*PAER(JL,JK,3))/ZDPNMO)
!**** **************************************************
!**** **************************************************
        ENDDO
        DO JL=KIDIA,KFDIA
          ZDPO(JL)=ZDPN(JL)
          ZAEQSO(JL)=ZAEQSN(JL)
          ZAEQLO(JL)=ZAEQLN(JL)
          ZAEQUO(JL)=ZAEQUN(JL)
          ZAEQDO(JL)=ZAEQDN(JL)
          ZAETRO(JL)=ZAETRN(JL)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADAER
