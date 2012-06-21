      SUBROUTINE SRFWDIF(
     &  KIDIA,KFDIA,KLON,KLEVS,
     &  PWSAM1M,PCFW,PRHSW,PDHDIF,
     &  PWSADIF,
     &  LDLAND)

!**** *SRFWDIF* -  DOES THE IMPLICIT CALCULATION FOR SOIL MOISTURE

!     P.VITERBO      E.C.M.W.F.      9/02/93

!     PURPOSE.
!     --------

!          SOLVE TRIDIAGONAL SYSTEM OF EQUATIONS FOR SOIL MOISTURE.
!     IT SHOULD BE PRECEDED BY A CALL TO *SRFWEXC* AND FOLLLOWED BY
!     A CALL TO *SRFWINC*.

!**   INTERFACE.
!     ----------

!          *SRFWDIF* IS CALLED FROM *SRFMAIN*


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SURFACE LAYERS


!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 (REAL):

!    *PWSAM1M*    SCALED MULTI-LAYER SOIL MOISTURE               M
!    *PCFW*       MODIFIED DIFFUSIVITIES                         M
!    *PRHSW*      RIGHT-HAND SIDE OF SOIL MOISTURE EQUATIONS     M
!    *PDHDIF*     EXTRA RCOEF IN SURFACE EQUATION DUE TO SPECIAL  M
!                 TREATMENT OF EVAPORATION FLUX


!     OUTPUT PARAMETERS (REAL):

!    *PWSADIF*    (W *)                      DIVIDED BY ALFA     M



!     METHOD.
!     -------

!     *LU*-DECOMPOSITION AND BACK SUBSTITUTION IN ONE DOWNWARD SCAN
!     AND ONE UPWARD SCAN.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------


      USE YOESOIL  , ONLY : RSIMP    ,RDAW


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


      REAL PWSAM1M(KLON,KLEVS),PCFW(KLON,KLEVS), PRHSW(KLON,KLEVS)
      REAL PDHDIF(KLON)
      REAL PWSADIF(KLON,KLEVS)
      LOGICAL LDLAND(KLON)

!*         0.2    DECLARATION OF LOCAL VARIABLES.
!                 ----------- -- ----- ----------

      REAL ZTCOE(KLON), ZEBSW(KLON,KLEVS)

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


      ZTPFAC2=1./RSIMP
      ILEVM1=KLEVS-1

!*         1.1     SETTING OF RIGHT HAND SIDES.

      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          IF (LDLAND(JL)) THEN
            PWSADIF(JL,JK)=ZTPFAC2*PWSAM1M(JL,JK)+PRHSW(JL,JK)
          ENDIF
        ENDDO
      ENDDO

!*         1.2     TOP LAYER ELIMINATION.


      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          ZTCOE(JL)=PCFW(JL,1)
          ZQDP=1./RDAW(1)
          ZDISC=1./(1.+PCFW(JL,1)*ZQDP+PDHDIF(JL))
          ZEBSW(JL,1)=ZDISC*(PCFW(JL,1)*ZQDP)
          PWSADIF(JL,1)=ZDISC*PWSADIF(JL,1)
        ENDIF
      ENDDO

!*         1.3     ELIMINATION FOR MIDDLE LAYERS.


      DO JK=2,ILEVM1
        DO JL=KIDIA,KFDIA
          IF (LDLAND(JL)) THEN
            ZQDP=1./RDAW(JK)
            ZFAC=ZTCOE(JL)*ZQDP
            ZTCOE(JL)=PCFW(JL,JK)
            ZDISC=1./(1.+ZFAC*(1.-ZEBSW(JL,JK-1))+PCFW(JL,JK)*ZQDP)
            ZEBSW(JL,JK)=ZDISC*(PCFW(JL,JK)*ZQDP)
            PWSADIF(JL,JK)=ZDISC*(PWSADIF(JL,JK)+ZFAC*PWSADIF(JL,JK-1))
          ENDIF
        ENDDO
      ENDDO

!*         1.4     BOTTOM LAYER ELIMINATION.


      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          ZQDP=1./RDAW(KLEVS)
          ZFAC=ZTCOE(JL)*ZQDP
          ZDISC=1./(1.+ZFAC*(1.-ZEBSW(JL,KLEVS-1))+PCFW(JL,KLEVS)*ZQDP)
          PWSADIF(JL,KLEVS)=ZDISC*
     &     (PWSADIF(JL,KLEVS)+ZFAC*PWSADIF(JL,KLEVS-1))
        ENDIF
      ENDDO

!*         1.5     BACK-SUBSTITUTION.


      DO JK=ILEVM1,1,-1
        DO JL=KIDIA,KFDIA
          IF (LDLAND(JL)) THEN
            PWSADIF(JL,JK)=PWSADIF(JL,JK)+ZEBSW(JL,JK)*PWSADIF(JL,JK+1)
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE SRFWDIF
