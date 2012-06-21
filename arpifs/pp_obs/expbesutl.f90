      SUBROUTINE EXPBESUTL (KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &                      PZO,LDBELS,LDBLES,POROG,
     &                      PRESH,PT,
     &                      PPPP,
     &                      PRESH5,PT5)

!**** *EXPBESU* - EXTRAPOLATE P BELOW SURFACE, TANGENT LINEAR VERSION

!     PURPOSE.
!     --------

!        COMPUTES SURFACE PRESSURE BELOW MODEL'S SURFACE

!**   INTERFACE.
!     ----------

!        *CALL* *EXPBESU(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
!                        PZO,LDBELS,LDBLES,POROG,
!                        PRESH,PT,
!                        PPPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.
!        KSTART                    - START OF WORK.
!        KPROF                     - DEPTH OF WORK.
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION
!        PZO                       - POST-PROCESSING LEVEL HEIGHTS
!        LDBELS                    - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.
!        POROG                     - MODEL OROGRAPHY.
!        PRESH                     - HALF LEVEL PRESSURE
!        PT                        - TEMPERATURE
!        PPPP                      - POST-PROCESSED PRESSURE

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,YOMGEM,YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS
!     ---------

!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC   *ECMWF*
!        TANGENT LINEAR VERSION BY MIKE FISHER *ECMWF*

!     MODIFICATIONS.
!     --------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1

      IMPLICIT LOGICAL (L)
      REAL
     & PZO   (KPROMA,  KLEVP     )
     & ,PRESH (KPROMA,0:KFLEV     )
     & ,PT    (KPROMA             )
     & ,ZT    (KPROMA             )
     & ,ZALPHA(KPROMA             )
     & ,POROG (KPROMA             )
     & ,PPPP  (KPROMA,  KLEVP     )
      REAL
     & PRESH5 (KPROMA,0:KFLEV     )
     & ,PT5    (KPROMA             )
     & ,ZT5    (KPROMA             )
     & ,ZALPHA5(KPROMA             )
      LOGICAL
     & LDBELS(KPROMA,  KLEVP     )
     & ,LDBLES(         KLEVP     )

!     ------------------------------------------------------------------

!*       1.    EXTRAPOLATE PRESSURE BELOW MODEL'S SURFACE
!              ------------------------------------------


!*       1.1   PRE-CALCULATION

      ZTX=290.5
      ZTY=255.0
      ZDTDZSG=-RDTDZ1/RG
      DO JL=KSTART,KPROF
        IF(PT5(JL).LT.ZTY) THEN
          ZT5(JL)=0.5*(ZTY+PT5(JL))
          ZT (JL)=0.5*(    PT (JL))
        ELSEIF(PT5(JL).LT.ZTX) THEN
          ZT5(JL)=PT5    (JL)
          ZT (JL)=PT     (JL)
        ELSE
          ZT5(JL)=0.5*(ZTX+PT5(JL))
          ZT (JL)=0.5*(    PT (JL))
        ENDIF

        ZT05=ZT5(JL)+ZDTDZSG*POROG(JL)
        ZT0 =ZT (JL)
        IF(ZTX.GT.ZT5(JL) .AND. ZT05.GT.ZTX) THEN
          ZT05=ZTX
          ZT0 =0.
        ELSEIF(ZTX.LE.ZT5(JL) .AND. ZT05.GT.ZT5(JL)) THEN
          ZT05=ZT5(JL)+0.0001
          ZT0 =ZT (JL)
        ENDIF

        ZOROG=SIGN(MAX(1.,ABS(POROG(JL))),POROG(JL))
        ZALPHA5(JL)=RD*(ZT05-ZT5(JL))/ZOROG
        ZALPHA (JL)=RD*(ZT0 -ZT (JL))/ZOROG
      ENDDO

!*       1.2   EXTRAPOLATION

      DO JLEVP=KLOLEV,KLEVP
        IF(LDBLES(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF(LDBELS(JL,JLEVP)) THEN
              Z15           = (POROG(JL)-PZO(JL,JLEVP))*ZALPHA5(JL)
              Z1            = (POROG(JL)-PZO(JL,JLEVP))*ZALPHA(JL)

              Z25           = Z15/(RD*ZT5    (JL))
              Z2            =  Z1/(RD*ZT5    (JL))
     &         - ZT(JL)*(Z15/(RD*ZT5(JL)*ZT5(JL)))

              Z35           = Z25 + 1.
              Z3            = Z2

              Z45           = LOG(Z35)/ZALPHA5(JL) +
     &         LOG(PRESH5(JL,NFLEVG))
              Z4            =  Z3/(Z35*ZALPHA5(JL))
     &         - ZALPHA(JL)*LOG(Z35)
     &         /(ZALPHA5(JL)*ZALPHA5(JL))
     &         + PRESH(JL,NFLEVG)/PRESH5(JL,NFLEVG)
     
              PPPP(JL,JLEVP)= EXP(Z45)*Z4
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXPBESUTL
