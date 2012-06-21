      SUBROUTINE RADAER15 ( KIDIA , KFDIA , KPROMA, KTDIA , KLEV
     &                  , PAPRS , PAPRSF, PT    , PTS
     &                  , PAESEA, PAELAN, PAEURB, PAEDES
     &                  , PAER                                  )

! ======================================================================

!**** *RADAER15  - COMPUTES DISTRIBUTION OF AEROSOLS
!****              FROZEN VERSION (CYCLE 15) OF RADAER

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

!     CALL *RADAER15* FROM *APLPAR*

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

!        96-11: Ph. Dandin. Meteo-France
!     ORIGINAL : Ph. DANDIN      METEO-FRANCE 94/11/14

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

      USE YOMAERD15, ONLY : CVDAES15 ,CVDAEL15 ,CVDAEU15 ,CVDAED15 ,
     &            RCAEOPS15,RCAEOPL15,RCAEOPU15,RCAEOPD15,RCTRBGA15,
     &            RCVOBGA15,RCSTBGA15,RCTRPT15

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
        ZAEQSO(JL)=RCAEOPS15*PAESEA(JL)*CVDAES15(1)
        ZAEQLO(JL)=RCAEOPL15*PAELAN(JL)*CVDAEL15(1)
        ZAEQUO(JL)=RCAEOPU15*PAEURB(JL)*CVDAEU15(1)
        ZAEQDO(JL)=RCAEOPD15*PAEDES(JL)*CVDAED15(1)
        ZAETRO(JL)=1.
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZGRTH= ZTH(JL,JK)/ZTH(JL,JK+1)
          ZDPN(JL)=PAPRS (JL,JK+1)

          ZAEQSN(JL)=RCAEOPS15*PAESEA(JL)*CVDAES15(JK+1)
          ZAEQLN(JL)=RCAEOPL15*PAELAN(JL)*CVDAEL15(JK+1)
          ZAEQUN(JL)=RCAEOPU15*PAEURB(JL)*CVDAEU15(JK+1)
          ZAEQDN(JL)=RCAEOPD15*PAEDES(JL)*CVDAED15(JK+1)
!     ZAETRN(JL)=ZAETRO(JL)*(MIN(1.,ZTH(JL,JK)/ZTH(JL,JK+1)))**RCTRPT15
          ZAETRN(JL)=ZAETRO(JL)*(MIN(1.,     ZGRTH       ))**RCTRPT15
          ZAETR=SQRT  (ZAETRN(JL)*ZAETRO(JL))
          ZDPNMO    =ZDPN(JL)-ZDPO(JL)
          PAER(JL,JK,1)=(1.-ZAETR)*(RCTRBGA15*ZDPNMO
     &     + ZAEQLN(JL)-ZAEQLO(JL) + ZAEQDN(JL)-ZAEQDO(JL))
          PAER(JL,JK,2)=(1.-ZAETR)*(ZAEQSN(JL)-ZAEQSO(JL))
          PAER(JL,JK,3)=(1.-ZAETR)*(ZAEQUN(JL)-ZAEQUO(JL))
          PAER(JL,JK,4)= ZAETR * RCVOBGA15*ZDPNMO
          PAER(JL,JK,5)= ZAETR * RCSTBGA15*ZDPNMO
!           AADS(JL,JK)=MAX(RCAEADM15, (RCAEADK15(1)*PAER(JL,JK,1)
!          + RCAEADK15(2)*PAER(JL,JK,2)+RCAEADK15(3)*PAER(JL,JK,3))/ZDPNMO)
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
      END SUBROUTINE RADAER15
